#include "rnn_common.hpp"

#include <mpi.h>

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0, world = 1, exit_code = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world);
    try {
        if (argc != 5) throw std::runtime_error("Usage: rnn_mpi INPUT_DIR EPOCHS LEARNING_RATE OUTPUT_DIR");
        const std::size_t epochs = static_cast<std::size_t>(std::stoull(argv[2]));
        const double learning_rate = std::stod(argv[3]);
        if (!epochs || learning_rate <= 0.0) throw std::runtime_error("epochs and learning rate must be positive");
        rnn::Parameters parameters;
        rnn::Dataset data;
        double input_seconds = 0.0;
        if (rank == 0) {
            const rnn::Clock::time_point start = rnn::Clock::now();
            data = rnn::load_dataset(argv[1], parameters);
            input_seconds = rnn::seconds_since(start);
        }
        unsigned long long batch = rank == 0 ? static_cast<unsigned long long>(data.batch) : 0ULL;
        const rnn::Clock::time_point input_comm = rnn::Clock::now();
        MPI_Bcast(&batch, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
        if (rank != 0) {
            data.batch = static_cast<std::size_t>(batch);
            data.sequences.resize(data.batch * rnn::kSteps * rnn::kInput);
            data.labels.resize(data.batch);
        }
        MPI_Bcast(data.sequences.data(), static_cast<int>(data.sequences.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(data.labels.data(), static_cast<int>(data.labels.size()), MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.input_weights.data(), static_cast<int>(parameters.input_weights.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.recurrent_weights.data(), static_cast<int>(parameters.recurrent_weights.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.hidden_bias.data(), static_cast<int>(parameters.hidden_bias.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.output_weights.data(), static_cast<int>(parameters.output_weights.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(parameters.output_bias.data(), static_cast<int>(parameters.output_bias.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        double communication_seconds = rnn::seconds_since(input_comm);
        const std::size_t begin = data.batch * static_cast<std::size_t>(rank) / static_cast<std::size_t>(world);
        const std::size_t end = data.batch * static_cast<std::size_t>(rank + 1) / static_cast<std::size_t>(world);
        std::vector<double> losses(epochs, 0.0);
        double compute_seconds = 0.0;
        for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
            rnn::Gradients local;
            double local_loss = 0.0, local_compute = 0.0;
            rnn::train_range(data, parameters, begin, end, local, local_loss, local_compute);
            compute_seconds += local_compute;
            const std::vector<double> packed = local.pack();
            std::vector<double> global_values(rnn::kParameterCount, 0.0);
            const rnn::Clock::time_point comm_start = rnn::Clock::now();
            MPI_Allreduce(packed.data(), global_values.data(), static_cast<int>(global_values.size()), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            double global_loss = 0.0;
            MPI_Allreduce(&local_loss, &global_loss, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            communication_seconds += rnn::seconds_since(comm_start);
            rnn::Gradients global;
            global.unpack(global_values);
            const rnn::Clock::time_point update_start = rnn::Clock::now();
            rnn::apply_gradient(parameters, global, data.batch, learning_rate);
            compute_seconds += rnn::seconds_since(update_start);
            losses[epoch] = global_loss / static_cast<double>(data.batch);
            if (rank == 0) std::cout << "epoch " << (epoch + 1) << " mean_cross_entropy " << losses[epoch] << '\n';
        }
        double output_seconds = 0.0;
        if (rank == 0) {
            const rnn::Clock::time_point start = rnn::Clock::now();
            rnn::write_outputs(data, parameters, losses, argv[4]);
            output_seconds = rnn::seconds_since(start);
        }
        const rnn::Clock::time_point barrier = rnn::Clock::now();
        MPI_Barrier(MPI_COMM_WORLD);
        communication_seconds += rnn::seconds_since(barrier);
        double local_times[4] = {input_seconds, compute_seconds, communication_seconds, output_seconds};
        double max_times[4] = {0.0, 0.0, 0.0, 0.0};
        MPI_Reduce(local_times, max_times, 4, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
        if (rank == 0) rnn::print_timing(max_times[0], max_times[1], max_times[2], max_times[3]);
    } catch (const std::exception& error) {
        std::cerr << "RNN MPI reference error on rank " << rank << ": " << error.what() << '\n';
        exit_code = 1;
        MPI_Abort(MPI_COMM_WORLD, exit_code);
    }
    MPI_Finalize();
    return exit_code;
}
