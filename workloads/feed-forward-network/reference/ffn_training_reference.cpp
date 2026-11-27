#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "ffn_timing.hpp"

template <typename T>
struct Array {
    std::vector<std::size_t> dimensions;
    std::vector<T> values;
};

template <typename T>
static Array<T> read_array(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot open input file: " + path);

    std::string header;
    std::getline(input, header);
    if (!input && header.empty()) throw std::runtime_error("missing dimensions: " + path);

    Array<T> array;
    std::size_t start = 0;
    while (start < header.size()) {
        const std::size_t end = header.find('*', start);
        const std::string token = header.substr(
            start, end == std::string::npos ? std::string::npos : end - start);
        const std::size_t dimension = static_cast<std::size_t>(std::stoull(token));
        if (dimension == 0) throw std::runtime_error("zero dimension in: " + path);
        array.dimensions.push_back(dimension);
        if (end == std::string::npos) break;
        start = end + 1;
    }
    if (array.dimensions.empty()) throw std::runtime_error("invalid dimensions: " + path);

    const std::size_t count = std::accumulate(
        array.dimensions.begin(), array.dimensions.end(), std::size_t{1},
        std::multiplies<std::size_t>());
    array.values.resize(count);
    input.read(reinterpret_cast<char*>(array.values.data()),
               static_cast<std::streamsize>(count * sizeof(T)));
    if (input.gcount() != static_cast<std::streamsize>(count * sizeof(T))) {
        throw std::runtime_error("not enough binary values in: " + path);
    }
    return array;
}

template <typename T>
static void write_array(const std::string& path,
                        const std::vector<std::size_t>& dimensions,
                        const std::vector<T>& values) {
    std::ofstream output(path, std::ios::binary);
    if (!output) throw std::runtime_error("cannot open output file: " + path);
    for (std::size_t i = 0; i < dimensions.size(); ++i) {
        if (i) output << '*';
        output << dimensions[i];
    }
    output << '\n';
    output.write(reinterpret_cast<const char*>(values.data()),
                 static_cast<std::streamsize>(values.size() * sizeof(T)));
    if (!output) throw std::runtime_error("failed writing output file: " + path);
}

template <typename T>
static void require_dimensions(const Array<T>& array,
                               const std::vector<std::size_t>& expected,
                               const std::string& name) {
    if (array.dimensions != expected) {
        throw std::runtime_error("unexpected dimensions for " + name);
    }
}

struct Network {
    std::size_t batch;
    std::size_t input_size;
    std::size_t hidden_size;
    std::size_t class_count;
    std::vector<double> w1;
    std::vector<double> b1;
    std::vector<double> w2;
    std::vector<double> b2;
};

static std::vector<double> forward_one(const Network& network,
                                       const std::vector<double>& x,
                                       std::size_t sample) {
    std::vector<double> hidden(network.hidden_size, 0.0);
    for (std::size_t h = 0; h < network.hidden_size; ++h) {
        double sum = network.b1[h];
        for (std::size_t d = 0; d < network.input_size; ++d) {
            sum += x[sample * network.input_size + d] *
                   network.w1[d * network.hidden_size + h];
        }
        hidden[h] = std::max(0.0, sum);
    }

    std::vector<double> logits(network.class_count, 0.0);
    for (std::size_t c = 0; c < network.class_count; ++c) {
        double sum = network.b2[c];
        for (std::size_t h = 0; h < network.hidden_size; ++h) {
            sum += hidden[h] * network.w2[h * network.class_count + c];
        }
        logits[c] = sum;
    }

    const double maximum = *std::max_element(logits.begin(), logits.end());
    double denominator = 0.0;
    for (double value : logits) denominator += std::exp(value - maximum);
    std::vector<double> probabilities(network.class_count);
    for (std::size_t c = 0; c < network.class_count; ++c) {
        probabilities[c] = std::exp(logits[c] - maximum) / denominator;
    }
    return probabilities;
}

int main(int argc, char** argv) {
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0]
                  << " INPUT_DIRECTORY EPOCHS LEARNING_RATE OUTPUT_DIRECTORY\n";
        return 2;
    }

    try {
        const ffn_timing::Clock::time_point input_start = ffn_timing::Clock::now();
        const std::string input_dir = argv[1];
        const std::size_t epochs = static_cast<std::size_t>(std::stoull(argv[2]));
        const double learning_rate = std::stod(argv[3]);
        const std::string output_dir = argv[4];
        if (epochs == 0 || learning_rate <= 0.0) {
            throw std::runtime_error("epochs and learning rate must be positive");
        }

        const auto x = read_array<double>(input_dir + "/x.bin");
        const auto labels = read_array<std::int32_t>(input_dir + "/labels.bin");
        const auto w1_input = read_array<double>(input_dir + "/w1.bin");
        const auto b1_input = read_array<double>(input_dir + "/b1.bin");
        const auto w2_input = read_array<double>(input_dir + "/w2.bin");
        const auto b2_input = read_array<double>(input_dir + "/b2.bin");

        if (x.dimensions.size() != 2 || labels.dimensions.size() != 1 ||
            w1_input.dimensions.size() != 2 || b1_input.dimensions.size() != 1 ||
            w2_input.dimensions.size() != 2 || b2_input.dimensions.size() != 1) {
            throw std::runtime_error("input ranks must be 2, 1, 2, 1, 2, and 1");
        }

        Network network;
        network.batch = x.dimensions[0];
        network.input_size = x.dimensions[1];
        network.hidden_size = w1_input.dimensions[1];
        network.class_count = w2_input.dimensions[1];
        require_dimensions(labels, {network.batch}, "labels");
        require_dimensions(w1_input, {network.input_size, network.hidden_size}, "w1");
        require_dimensions(b1_input, {network.hidden_size}, "b1");
        require_dimensions(w2_input, {network.hidden_size, network.class_count}, "w2");
        require_dimensions(b2_input, {network.class_count}, "b2");
        network.w1 = w1_input.values;
        network.b1 = b1_input.values;
        network.w2 = w2_input.values;
        network.b2 = b2_input.values;
        for (std::int32_t label : labels.values) {
            if (label < 0 || static_cast<std::size_t>(label) >= network.class_count) {
                throw std::runtime_error("label is outside the class range");
            }
        }

        std::vector<double> loss_history(epochs, 0.0);
        std::vector<double> hidden(network.hidden_size, 0.0);
        std::vector<double> hidden_pre(network.hidden_size, 0.0);
        std::vector<double> logits(network.class_count, 0.0);
        std::vector<double> probabilities(network.class_count, 0.0);
        std::vector<double> output_delta(network.class_count, 0.0);
        std::vector<double> hidden_gradient(network.hidden_size, 0.0);
        std::vector<double> hidden_delta(network.hidden_size, 0.0);

        const double input_processing_seconds = ffn_timing::seconds_since(input_start);
        const ffn_timing::Clock::time_point computation_start = ffn_timing::Clock::now();
        for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
            double loss_sum = 0.0;
            for (std::size_t sample = 0; sample < network.batch; ++sample) {
                for (std::size_t h = 0; h < network.hidden_size; ++h) {
                    double sum = network.b1[h];
                    for (std::size_t d = 0; d < network.input_size; ++d) {
                        sum += x.values[sample * network.input_size + d] *
                               network.w1[d * network.hidden_size + h];
                    }
                    hidden_pre[h] = sum;
                    hidden[h] = std::max(0.0, sum);
                }

                for (std::size_t c = 0; c < network.class_count; ++c) {
                    double sum = network.b2[c];
                    for (std::size_t h = 0; h < network.hidden_size; ++h) {
                        sum += hidden[h] * network.w2[h * network.class_count + c];
                    }
                    logits[c] = sum;
                }

                const double maximum = *std::max_element(logits.begin(), logits.end());
                double exp_sum = 0.0;
                for (double logit : logits) exp_sum += std::exp(logit - maximum);
                for (std::size_t c = 0; c < network.class_count; ++c) {
                    probabilities[c] = std::exp(logits[c] - maximum) / exp_sum;
                }

                const std::size_t label = static_cast<std::size_t>(labels.values[sample]);
                loss_sum += std::log(exp_sum) + maximum - logits[label];

                for (std::size_t c = 0; c < network.class_count; ++c) {
                    output_delta[c] = probabilities[c] - (c == label ? 1.0 : 0.0);
                }
                for (std::size_t h = 0; h < network.hidden_size; ++h) {
                    double gradient = 0.0;
                    for (std::size_t c = 0; c < network.class_count; ++c) {
                        gradient += network.w2[h * network.class_count + c] * output_delta[c];
                    }
                    hidden_gradient[h] = gradient;
                    hidden_delta[h] = hidden_pre[h] > 0.0 ? gradient : 0.0;
                }

                // Update output parameters after computing hidden gradients,
                // so both layers use the same pre-update parameter state.
                for (std::size_t h = 0; h < network.hidden_size; ++h) {
                    for (std::size_t c = 0; c < network.class_count; ++c) {
                        network.w2[h * network.class_count + c] -=
                            learning_rate * hidden[h] * output_delta[c];
                    }
                }
                for (std::size_t c = 0; c < network.class_count; ++c) {
                    network.b2[c] -= learning_rate * output_delta[c];
                }
                for (std::size_t d = 0; d < network.input_size; ++d) {
                    for (std::size_t h = 0; h < network.hidden_size; ++h) {
                        network.w1[d * network.hidden_size + h] -=
                            learning_rate * x.values[sample * network.input_size + d] *
                            hidden_delta[h];
                    }
                }
                for (std::size_t h = 0; h < network.hidden_size; ++h) {
                    network.b1[h] -= learning_rate * hidden_delta[h];
                }
            }
            loss_history[epoch] = loss_sum / static_cast<double>(network.batch);
            std::cout << "epoch " << (epoch + 1) << " mean_cross_entropy "
                      << loss_history[epoch] << '\n';
        }

        std::vector<double> final_probabilities(network.batch * network.class_count);
        for (std::size_t sample = 0; sample < network.batch; ++sample) {
            const auto sample_probabilities = forward_one(network, x.values, sample);
            std::copy(sample_probabilities.begin(), sample_probabilities.end(),
                      final_probabilities.begin() + sample * network.class_count);
        }

        const double computation_seconds = ffn_timing::seconds_since(computation_start);
        const ffn_timing::Clock::time_point output_start = ffn_timing::Clock::now();
        write_array(output_dir + "/w1-final.bin",
                    {network.input_size, network.hidden_size}, network.w1);
        write_array(output_dir + "/b1-final.bin", {network.hidden_size}, network.b1);
        write_array(output_dir + "/w2-final.bin",
                    {network.hidden_size, network.class_count}, network.w2);
        write_array(output_dir + "/b2-final.bin", {network.class_count}, network.b2);
        write_array(output_dir + "/loss.bin", {epochs}, loss_history);
        write_array(output_dir + "/probabilities-final.bin",
                    {network.batch, network.class_count}, final_probabilities);
        const double output_processing_seconds = ffn_timing::seconds_since(output_start);
        ffn_timing::log_phases(input_processing_seconds, computation_seconds, 0.0,
                               output_processing_seconds);
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
