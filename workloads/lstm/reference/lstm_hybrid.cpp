#include "lstm_common.hpp"

#include <mpi.h>
#include <pthread.h>

namespace {
struct Worker {
    lstm::Gradients gradient;
    double loss_sum, compute_seconds;
    std::size_t begin, end;
    const lstm::Dataset* data;
    const lstm::Parameters* parameters;
    Worker() : loss_sum(0.0), compute_seconds(0.0), begin(0), end(0), data(NULL), parameters(NULL) {}
};
void* run_worker(void* value) {
    Worker* worker = static_cast<Worker*>(value);
    lstm::train_range(*worker->data, *worker->parameters, worker->begin, worker->end,
                     worker->gradient, worker->loss_sum, worker->compute_seconds);
    return NULL;
}
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0, world = 1, exit_code = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world);
    try {
        if (argc != 6) throw std::runtime_error("Usage: lstm_hybrid INPUT_DIR EPOCHS LEARNING_RATE OUTPUT_DIR THREADS");
        const std::size_t epochs = static_cast<std::size_t>(std::stoull(argv[2]));
        const double learning_rate = std::stod(argv[3]);
        const std::size_t requested_threads = static_cast<std::size_t>(std::stoull(argv[5]));
        if (!epochs || learning_rate <= 0.0 || !requested_threads)
            throw std::runtime_error("epochs, learning rate, and thread count must be positive");
        lstm::Parameters parameters;
        lstm::Dataset data;
        double input_seconds = 0.0;
        if (rank == 0) {
            const lstm::Clock::time_point start = lstm::Clock::now();
            data = lstm::load_dataset(argv[1], parameters);
            input_seconds = lstm::seconds_since(start);
        }
        unsigned long long batch = rank == 0 ? static_cast<unsigned long long>(data.batch) : 0ULL;
        const lstm::Clock::time_point input_comm = lstm::Clock::now();
        MPI_Bcast(&batch, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
        if (rank != 0) {
            data.batch = static_cast<std::size_t>(batch);
            data.sequences.resize(data.batch * lstm::kSteps * lstm::kInput);
            data.labels.resize(data.batch);
        }
        MPI_Bcast(data.sequences.data(), static_cast<int>(data.sequences.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(data.labels.data(), static_cast<int>(data.labels.size()), MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.input_weights.data(), static_cast<int>(parameters.input_weights.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.recurrent_weights.data(), static_cast<int>(parameters.recurrent_weights.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.gate_bias.data(), static_cast<int>(parameters.gate_bias.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.output_weights.data(), static_cast<int>(parameters.output_weights.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.output_bias.data(), static_cast<int>(parameters.output_bias.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        double communication_seconds = lstm::seconds_since(input_comm);
        const std::size_t rank_begin = data.batch * static_cast<std::size_t>(rank) / static_cast<std::size_t>(world);
        const std::size_t rank_end = data.batch * static_cast<std::size_t>(rank + 1) / static_cast<std::size_t>(world);
        const std::size_t local_count = rank_end - rank_begin;
        const std::size_t thread_count = std::min(requested_threads, std::max<std::size_t>(local_count, 1));
        std::vector<double> losses(epochs, 0.0);
        double compute_seconds = 0.0, synchronization_seconds = 0.0;

        for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
            const lstm::Clock::time_point parallel_start = lstm::Clock::now();
            std::vector<Worker> workers(thread_count);
            std::vector<pthread_t> threads(thread_count);
            std::size_t created = 0;
            for (std::size_t t = 0; t < thread_count; ++t) {
                workers[t].begin = rank_begin + local_count * t / thread_count;
                workers[t].end = rank_begin + local_count * (t + 1) / thread_count;
                workers[t].data = &data;
                workers[t].parameters = &parameters;
                if (pthread_create(&threads[t], NULL, run_worker, &workers[t]) != 0) {
                    for (std::size_t j = 0; j < created; ++j) pthread_join(threads[j], NULL);
                    throw std::runtime_error("pthread_create failed");
                }
                ++created;
            }
            for (std::size_t t = 0; t < thread_count; ++t)
                if (pthread_join(threads[t], NULL) != 0) throw std::runtime_error("pthread_join failed");
            const double wall = lstm::seconds_since(parallel_start);
            double max_worker = 0.0, local_loss = 0.0;
            lstm::Gradients local_gradient;
            const lstm::Clock::time_point merge_start = lstm::Clock::now();
            for (std::size_t t = 0; t < thread_count; ++t) {
                local_gradient.add(workers[t].gradient);
                local_loss += workers[t].loss_sum;
                max_worker = std::max(max_worker, workers[t].compute_seconds);
            }
            synchronization_seconds += std::max(0.0, wall - max_worker) + lstm::seconds_since(merge_start);
            compute_seconds += max_worker;
            const std::vector<double> packed_local = local_gradient.pack();
            std::vector<double> packed_global(lstm::kParameterCount, 0.0);
            const lstm::Clock::time_point comm_start = lstm::Clock::now();
            MPI_Allreduce(packed_local.data(), packed_global.data(), static_cast<int>(packed_global.size()), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            double global_loss = 0.0;
            MPI_Allreduce(&local_loss, &global_loss, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            communication_seconds += lstm::seconds_since(comm_start);
            lstm::Gradients global_gradient;
            global_gradient.unpack(packed_global);
            const lstm::Clock::time_point update_start = lstm::Clock::now();
            lstm::apply_gradient(parameters, global_gradient, data.batch, learning_rate);
            compute_seconds += lstm::seconds_since(update_start);
            losses[epoch] = global_loss / static_cast<double>(data.batch);
            if (rank == 0) std::cout << "epoch " << (epoch + 1) << " mean_cross_entropy " << losses[epoch] << '\n';
        }
        double output_seconds = 0.0;
        if (rank == 0) {
            const lstm::Clock::time_point start = lstm::Clock::now();
            lstm::write_outputs(data, parameters, losses, argv[4]);
            output_seconds = lstm::seconds_since(start);
        }
        const lstm::Clock::time_point barrier = lstm::Clock::now();
        MPI_Barrier(MPI_COMM_WORLD);
        communication_seconds += lstm::seconds_since(barrier);
        double local_times[4] = {input_seconds, compute_seconds, communication_seconds + synchronization_seconds, output_seconds};
        double max_times[4] = {0.0, 0.0, 0.0, 0.0};
        MPI_Reduce(local_times, max_times, 4, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
        if (rank == 0) lstm::print_timing(max_times[0], max_times[1], max_times[2], max_times[3]);
    } catch (const std::exception& error) {
        std::cerr << "LSTM hybrid reference error on rank " << rank << ": " << error.what() << '\n';
        exit_code = 1;
        MPI_Abort(MPI_COMM_WORLD, exit_code);
    }
    MPI_Finalize();
    return exit_code;
}
