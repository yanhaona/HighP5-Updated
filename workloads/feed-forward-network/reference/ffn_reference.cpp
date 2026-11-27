#include <algorithm>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "ffn_timing.hpp"

struct Array {
    std::vector<std::size_t> dimensions;
    std::vector<double> values;
};

static Array read_array(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot open input file: " + path);

    std::string header;
    std::getline(input, header);
    if (!input && header.empty()) throw std::runtime_error("missing dimensions: " + path);

    Array array;
    std::size_t start = 0;
    while (start < header.size()) {
        const std::size_t end = header.find('*', start);
        const std::string token = header.substr(
            start, end == std::string::npos ? std::string::npos : end - start);
        const auto dim = static_cast<std::size_t>(std::stoull(token));
        if (dim == 0) throw std::runtime_error("zero dimension in: " + path);
        array.dimensions.push_back(dim);
        if (end == std::string::npos) break;
        start = end + 1;
    }
    if (array.dimensions.empty()) throw std::runtime_error("invalid dimensions: " + path);

    const std::size_t count = std::accumulate(
        array.dimensions.begin(), array.dimensions.end(), std::size_t{1},
        std::multiplies<std::size_t>());
    array.values.resize(count);
    input.read(reinterpret_cast<char*>(array.values.data()),
               static_cast<std::streamsize>(count * sizeof(double)));
    if (input.gcount() != static_cast<std::streamsize>(count * sizeof(double))) {
        throw std::runtime_error("not enough binary values in: " + path);
    }
    return array;
}

static void write_array(const std::string& path,
                        const std::vector<std::size_t>& dimensions,
                        const std::vector<double>& values) {
    std::ofstream output(path, std::ios::binary);
    if (!output) throw std::runtime_error("cannot open output file: " + path);
    for (std::size_t i = 0; i < dimensions.size(); ++i) {
        if (i) output << '*';
        output << dimensions[i];
    }
    output << '\n';
    output.write(reinterpret_cast<const char*>(values.data()),
                 static_cast<std::streamsize>(values.size() * sizeof(double)));
    if (!output) throw std::runtime_error("failed writing output file: " + path);
}

static void require_dimensions(const Array& array,
                               const std::vector<std::size_t>& expected,
                               const std::string& name) {
    if (array.dimensions != expected) {
        throw std::runtime_error("unexpected dimensions for " + name);
    }
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " INPUT_DIRECTORY OUTPUT_FILE\n";
        return 2;
    }

    try {
        const ffn_timing::Clock::time_point input_start = ffn_timing::Clock::now();
        const std::string directory = argv[1];
        const auto x = read_array(directory + "/x.bin");
        const auto w1 = read_array(directory + "/w1.bin");
        const auto b1 = read_array(directory + "/b1.bin");
        const auto w2 = read_array(directory + "/w2.bin");
        const auto b2 = read_array(directory + "/b2.bin");

        if (x.dimensions.size() != 2 || w1.dimensions.size() != 2 ||
            b1.dimensions.size() != 1 || w2.dimensions.size() != 2 ||
            b2.dimensions.size() != 1) {
            throw std::runtime_error("inputs must have ranks 2, 2, 1, 2, and 1");
        }
        const std::size_t batch = x.dimensions[0];
        const std::size_t input_size = x.dimensions[1];
        const std::size_t hidden_size = w1.dimensions[1];
        const std::size_t output_size = w2.dimensions[1];
        require_dimensions(w1, {input_size, hidden_size}, "w1");
        require_dimensions(b1, {hidden_size}, "b1");
        require_dimensions(w2, {hidden_size, output_size}, "w2");
        require_dimensions(b2, {output_size}, "b2");

        std::vector<double> hidden(batch * hidden_size, 0.0);
        std::vector<double> scores(batch * output_size, 0.0);
        const double input_processing_seconds = ffn_timing::seconds_since(input_start);

        const ffn_timing::Clock::time_point computation_start = ffn_timing::Clock::now();
        for (std::size_t n = 0; n < batch; ++n) {
            for (std::size_t h = 0; h < hidden_size; ++h) {
                double sum = b1.values[h];
                for (std::size_t d = 0; d < input_size; ++d) {
                    sum += x.values[n * input_size + d] *
                           w1.values[d * hidden_size + h];
                }
                hidden[n * hidden_size + h] = std::max(0.0, sum);
            }
            for (std::size_t c = 0; c < output_size; ++c) {
                double sum = b2.values[c];
                for (std::size_t h = 0; h < hidden_size; ++h) {
                    sum += hidden[n * hidden_size + h] *
                           w2.values[h * output_size + c];
                }
                scores[n * output_size + c] = sum;
            }
        }
        const double computation_seconds = ffn_timing::seconds_since(computation_start);

        const ffn_timing::Clock::time_point output_start = ffn_timing::Clock::now();
        write_array(argv[2], {batch, output_size}, scores);
        const double output_processing_seconds = ffn_timing::seconds_since(output_start);
        ffn_timing::log_phases(input_processing_seconds, computation_seconds, 0.0,
                               output_processing_seconds);
        std::cout << "Wrote " << batch << " x " << output_size
                  << " inference scores to " << argv[2] << '\n';
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
