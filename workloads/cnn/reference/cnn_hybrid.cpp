#include "cnn_common.hpp"

#include <mpi.h>
#include <pthread.h>

namespace {
struct Worker {
    cnn::Gradients gradient;
    double loss_sum;
    double compute_seconds;
    std::size_t begin;
    std::size_t end;
    const cnn::Dataset* data;
    const cnn::Parameters* parameters;
    Worker() : loss_sum(0.0), compute_seconds(0.0), begin(0), end(0), data(NULL), parameters(NULL) {}
};

void* run_worker(void* argument) {
    Worker* worker = static_cast<Worker*>(argument);
    cnn::train_range(*worker->data, *worker->parameters, worker->begin, worker->end,
                     worker->gradient, worker->loss_sum, worker->compute_seconds);
    return NULL;
}
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0;
    int world_size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    int exit_code = 0;
    try {
        if (argc != 6)
            throw std::runtime_error("Usage: cnn_hybrid INPUT_DIR EPOCHS LEARNING_RATE OUTPUT_DIR THREADS");
        const std::size_t epochs = static_cast<std::size_t>(std::stoull(argv[2]));
        const double learning_rate = std::stod(argv[3]);
        const std::size_t requested_threads = static_cast<std::size_t>(std::stoull(argv[5]));
        if (epochs == 0 || learning_rate <= 0.0 || requested_threads == 0)
            throw std::runtime_error("epochs, learning rate, and thread count must be positive");

        cnn::Parameters parameters;
        cnn::Dataset data;
        double input_seconds = 0.0;
        if (rank == 0) {
            const cnn::Clock::time_point input_start = cnn::Clock::now();
            data = cnn::load_dataset(argv[1], parameters);
            input_seconds = cnn::seconds_since(input_start);
        }
        unsigned long long batch_size = rank == 0 ? static_cast<unsigned long long>(data.batch) : 0ULL;
        const cnn::Clock::time_point input_comm_start = cnn::Clock::now();
        MPI_Bcast(&batch_size, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
        if (rank != 0) {
            data.batch = static_cast<std::size_t>(batch_size);
            data.images.resize(data.batch * cnn::kImageSize);
            data.labels.resize(data.batch);
        }
        MPI_Bcast(data.images.data(), static_cast<int>(data.images.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(data.labels.data(), static_cast<int>(data.labels.size()), MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.conv_weights.data(), static_cast<int>(parameters.conv_weights.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.conv_bias.data(), static_cast<int>(parameters.conv_bias.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.dense_weights.data(), static_cast<int>(parameters.dense_weights.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.dense_bias.data(), static_cast<int>(parameters.dense_bias.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        double communication_seconds = cnn::seconds_since(input_comm_start);
        const std::size_t rank_begin = data.batch * static_cast<std::size_t>(rank) /
                                       static_cast<std::size_t>(world_size);
        const std::size_t rank_end = data.batch * static_cast<std::size_t>(rank + 1) /
                                     static_cast<std::size_t>(world_size);
        const std::size_t local_count = rank_end - rank_begin;
        const std::size_t thread_count = local_count == 0 ? 0 : std::min(requested_threads, local_count);
        std::vector<double> losses(epochs, 0.0);
        double compute_seconds = 0.0;

        for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
            const cnn::Clock::time_point parallel_start = cnn::Clock::now();
            std::vector<Worker> workers(thread_count);
            std::vector<pthread_t> threads(thread_count);
            std::size_t created_threads = 0;
            for (std::size_t t = 0; t < thread_count; ++t) {
                workers[t].begin = rank_begin + local_count * t / thread_count;
                workers[t].end = rank_begin + local_count * (t + 1) / thread_count;
                workers[t].data = &data;
                workers[t].parameters = &parameters;
                if (pthread_create(&threads[t], NULL, run_worker, &workers[t]) != 0) {
                    for (std::size_t joined = 0; joined < created_threads; ++joined)
                        pthread_join(threads[joined], NULL);
                    throw std::runtime_error("pthread_create failed");
                }
                ++created_threads;
            }
            int join_error = 0;
            for (std::size_t t = 0; t < thread_count; ++t)
                if (pthread_join(threads[t], NULL) != 0) join_error = 1;
            if (join_error) throw std::runtime_error("pthread_join failed");
            const double parallel_wall = cnn::seconds_since(parallel_start);

            double max_worker_compute = 0.0;
            cnn::Gradients local_gradient;
            double local_loss = 0.0;
            const cnn::Clock::time_point merge_start = cnn::Clock::now();
            for (std::size_t t = 0; t < thread_count; ++t) {
                max_worker_compute = std::max(max_worker_compute, workers[t].compute_seconds);
                local_gradient.add(workers[t].gradient);
                local_loss += workers[t].loss_sum;
            }
            compute_seconds += max_worker_compute;
            communication_seconds += std::max(0.0, parallel_wall - max_worker_compute);
            communication_seconds += cnn::seconds_since(merge_start);

            const cnn::Clock::time_point mpi_start = cnn::Clock::now();
            const std::vector<double> packed_local = local_gradient.pack();
            std::vector<double> packed_global(cnn::kParameterCount, 0.0);
            MPI_Allreduce(packed_local.data(), packed_global.data(),
                          static_cast<int>(packed_global.size()), MPI_DOUBLE, MPI_SUM,
                          MPI_COMM_WORLD);
            double global_loss = 0.0;
            MPI_Allreduce(&local_loss, &global_loss, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            communication_seconds += cnn::seconds_since(mpi_start);

            cnn::Gradients global_gradient;
            global_gradient.unpack(packed_global);
            const cnn::Clock::time_point update_start = cnn::Clock::now();
            cnn::apply_gradient(parameters, global_gradient, global_loss, data.batch, learning_rate);
            compute_seconds += cnn::seconds_since(update_start);
            losses[epoch] = global_loss / static_cast<double>(data.batch);
            if (rank == 0)
                std::cout << "epoch " << (epoch + 1) << " mean_cross_entropy " << losses[epoch] << '\n';
        }

        double output_seconds = 0.0;
        if (rank == 0) {
            const cnn::Clock::time_point output_start = cnn::Clock::now();
            cnn::write_outputs(data, parameters, losses, argv[4]);
            output_seconds = cnn::seconds_since(output_start);
        }
        const cnn::Clock::time_point barrier_start = cnn::Clock::now();
        MPI_Barrier(MPI_COMM_WORLD);
        communication_seconds += cnn::seconds_since(barrier_start);

        double local_times[4] = {input_seconds, compute_seconds, communication_seconds, output_seconds};
        double max_times[4] = {0.0, 0.0, 0.0, 0.0};
        MPI_Reduce(local_times, max_times, 4, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
        if (rank == 0) cnn::print_timing(max_times[0], max_times[1], max_times[2], max_times[3]);
    } catch (const std::exception& error) {
        std::cerr << "CNN hybrid reference error on rank " << rank << ": " << error.what() << '\n';
        exit_code = 1;
        MPI_Abort(MPI_COMM_WORLD, exit_code);
    }
    MPI_Finalize();
    return exit_code;
}
