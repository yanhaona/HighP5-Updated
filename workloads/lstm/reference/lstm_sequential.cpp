#include "lstm_common.hpp"

int main(int argc, char** argv) {
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " INPUT_DIR EPOCHS LEARNING_RATE OUTPUT_DIR\n";
        return 2;
    }
    try {
        const std::size_t epochs = static_cast<std::size_t>(std::stoull(argv[2]));
        const double learning_rate = std::stod(argv[3]);
        if (!epochs || learning_rate <= 0.0) throw std::runtime_error("epochs and learning rate must be positive");

        lstm::Parameters parameters;
        const lstm::Clock::time_point input_start = lstm::Clock::now();
        const lstm::Dataset data = lstm::load_dataset(argv[1], parameters);
        const double input_seconds = lstm::seconds_since(input_start);
        std::vector<double> losses(epochs, 0.0);

        const lstm::Clock::time_point compute_start = lstm::Clock::now();
        for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
            lstm::Gradients gradient;
            double loss_sum = 0.0;
            double epoch_compute_seconds = 0.0;
            lstm::train_range(data, parameters, 0, data.batch, gradient, loss_sum, epoch_compute_seconds);
            losses[epoch] = loss_sum / static_cast<double>(data.batch);
            lstm::apply_gradient(parameters, gradient, data.batch, learning_rate);
            std::cout << "epoch " << (epoch + 1) << " mean_cross_entropy " << losses[epoch] << '\n';
        }
        const double compute_seconds = lstm::seconds_since(compute_start);

        const lstm::Clock::time_point output_start = lstm::Clock::now();
        lstm::write_outputs(data, parameters, losses, argv[4]);
        const double output_seconds = lstm::seconds_since(output_start);
        lstm::print_timing(input_seconds, compute_seconds, 0.0, output_seconds);
    } catch (const std::exception& error) {
        std::cerr << "LSTM sequential reference error: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
