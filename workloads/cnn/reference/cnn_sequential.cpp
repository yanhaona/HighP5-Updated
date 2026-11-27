#include "cnn_common.hpp"

int main(int argc, char** argv) {
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " INPUT_DIR EPOCHS LEARNING_RATE OUTPUT_DIR\n";
        return 2;
    }
    try {
        const std::size_t epochs = static_cast<std::size_t>(std::stoull(argv[2]));
        const double learning_rate = std::stod(argv[3]);
        if (epochs == 0 || learning_rate <= 0.0) throw std::runtime_error("epochs and learning rate must be positive");

        const cnn::Clock::time_point input_start = cnn::Clock::now();
        cnn::Parameters parameters;
        const cnn::Dataset data = cnn::load_dataset(argv[1], parameters);
        const double input_seconds = cnn::seconds_since(input_start);

        std::vector<double> losses(epochs, 0.0);
        const cnn::Clock::time_point compute_start = cnn::Clock::now();
        for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
            cnn::Gradients gradient;
            double loss_sum = 0.0;
            for (std::size_t sample = 0; sample < data.batch; ++sample) {
                loss_sum += cnn::accumulate_sample_gradient(data, sample, parameters, gradient);
            }
            losses[epoch] = loss_sum / static_cast<double>(data.batch);
            cnn::apply_gradient(parameters, gradient, loss_sum, data.batch, learning_rate);
            std::cout << "epoch " << (epoch + 1) << " mean_cross_entropy " << losses[epoch] << '\n';
        }
        const double compute_seconds = cnn::seconds_since(compute_start);

        const cnn::Clock::time_point output_start = cnn::Clock::now();
        cnn::write_outputs(data, parameters, losses, argv[4]);
        const double output_seconds = cnn::seconds_since(output_start);
        cnn::print_timing(input_seconds, compute_seconds, 0.0, output_seconds);
    } catch (const std::exception& error) {
        std::cerr << "CNN sequential reference error: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
