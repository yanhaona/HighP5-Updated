#include "cnn_common.hpp"

#include <mpi.h>

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0;
    int world_size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    int exit_code = 0;
    try {
        if (argc != 5) throw std::runtime_error("Usage: cnn_mpi INPUT_DIR EPOCHS LEARNING_RATE OUTPUT_DIR");
        const std::size_t epochs = static_cast<std::size_t>(std::stoull(argv[2]));
        const double learning_rate = std::stod(argv[3]);
        if (epochs == 0 || learning_rate <= 0.0)
            throw std::runtime_error("epochs and learning rate must be positive");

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
        const std::size_t begin = data.batch * static_cast<std::size_t>(rank) /
                                  static_cast<std::size_t>(world_size);
        const std::size_t end = data.batch * static_cast<std::size_t>(rank + 1) /
                                static_cast<std::size_t>(world_size);
        std::vector<double> losses(epochs, 0.0);
        double compute_seconds = 0.0;

        for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
            cnn::Gradients local_gradient;
            double local_loss = 0.0;
            double local_compute = 0.0;
            cnn::train_range(data, parameters, begin, end, local_gradient,
                            local_loss, local_compute);
            compute_seconds += local_compute;

            const std::vector<double> packed_local = local_gradient.pack();
            std::vector<double> packed_global(cnn::kParameterCount, 0.0);
            const cnn::Clock::time_point communication_start = cnn::Clock::now();
            MPI_Allreduce(packed_local.data(), packed_global.data(),
                          static_cast<int>(packed_global.size()), MPI_DOUBLE, MPI_SUM,
                          MPI_COMM_WORLD);
            double global_loss = 0.0;
            MPI_Allreduce(&local_loss, &global_loss, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            communication_seconds += cnn::seconds_since(communication_start);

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
        std::cerr << "CNN MPI reference error on rank " << rank << ": " << error.what() << '\n';
        exit_code = 1;
        MPI_Abort(MPI_COMM_WORLD, exit_code);
    }
    MPI_Finalize();
    return exit_code;
}
