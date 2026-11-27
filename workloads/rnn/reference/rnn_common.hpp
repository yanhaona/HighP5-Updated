#ifndef WORKLOADS_RNN_REFERENCE_RNN_COMMON_HPP
#define WORKLOADS_RNN_REFERENCE_RNN_COMMON_HPP

#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <sys/stat.h>
#include <vector>

namespace rnn {
constexpr std::size_t kSteps = 6;
constexpr std::size_t kInput = 4;
constexpr std::size_t kHidden = 5;
constexpr std::size_t kClasses = 3;
constexpr std::size_t kWxhCount = kInput * kHidden;
constexpr std::size_t kWhhCount = kHidden * kHidden;
constexpr std::size_t kWhyCount = kHidden * kClasses;
constexpr std::size_t kParameterCount = kWxhCount + kWhhCount + kHidden + kWhyCount + kClasses;
typedef std::chrono::steady_clock Clock;

struct Dataset {
    std::size_t batch;
    std::vector<double> sequences;
    std::vector<std::int32_t> labels;
};

struct Parameters {
    std::array<double, kWxhCount> input_weights;
    std::array<double, kWhhCount> recurrent_weights;
    std::array<double, kHidden> hidden_bias;
    std::array<double, kWhyCount> output_weights;
    std::array<double, kClasses> output_bias;
};

struct Gradients {
    std::array<double, kWxhCount> input_weights;
    std::array<double, kWhhCount> recurrent_weights;
    std::array<double, kHidden> hidden_bias;
    std::array<double, kWhyCount> output_weights;
    std::array<double, kClasses> output_bias;
    Gradients() { zero(); }
    void zero() {
        input_weights.fill(0.0); recurrent_weights.fill(0.0); hidden_bias.fill(0.0);
        output_weights.fill(0.0); output_bias.fill(0.0);
    }
    void add(const Gradients& other) {
        for (std::size_t i = 0; i < input_weights.size(); ++i) input_weights[i] += other.input_weights[i];
        for (std::size_t i = 0; i < recurrent_weights.size(); ++i) recurrent_weights[i] += other.recurrent_weights[i];
        for (std::size_t i = 0; i < hidden_bias.size(); ++i) hidden_bias[i] += other.hidden_bias[i];
        for (std::size_t i = 0; i < output_weights.size(); ++i) output_weights[i] += other.output_weights[i];
        for (std::size_t i = 0; i < output_bias.size(); ++i) output_bias[i] += other.output_bias[i];
    }
    void scale(double value) {
        for (std::size_t i = 0; i < input_weights.size(); ++i) input_weights[i] *= value;
        for (std::size_t i = 0; i < recurrent_weights.size(); ++i) recurrent_weights[i] *= value;
        for (std::size_t i = 0; i < hidden_bias.size(); ++i) hidden_bias[i] *= value;
        for (std::size_t i = 0; i < output_weights.size(); ++i) output_weights[i] *= value;
        for (std::size_t i = 0; i < output_bias.size(); ++i) output_bias[i] *= value;
    }
    std::vector<double> pack() const {
        std::vector<double> result;
        result.reserve(kParameterCount);
        result.insert(result.end(), input_weights.begin(), input_weights.end());
        result.insert(result.end(), recurrent_weights.begin(), recurrent_weights.end());
        result.insert(result.end(), hidden_bias.begin(), hidden_bias.end());
        result.insert(result.end(), output_weights.begin(), output_weights.end());
        result.insert(result.end(), output_bias.begin(), output_bias.end());
        return result;
    }
    void unpack(const std::vector<double>& values) {
        if (values.size() != kParameterCount) throw std::runtime_error("bad packed gradient size");
        std::size_t offset = 0;
        std::copy(values.begin() + offset, values.begin() + offset + input_weights.size(), input_weights.begin());
        offset += input_weights.size();
        std::copy(values.begin() + offset, values.begin() + offset + recurrent_weights.size(), recurrent_weights.begin());
        offset += recurrent_weights.size();
        std::copy(values.begin() + offset, values.begin() + offset + hidden_bias.size(), hidden_bias.begin());
        offset += hidden_bias.size();
        std::copy(values.begin() + offset, values.begin() + offset + output_weights.size(), output_weights.begin());
        offset += output_weights.size();
        std::copy(values.begin() + offset, values.begin() + offset + output_bias.size(), output_bias.begin());
    }
};

struct ForwardResult {
    std::array<double, (kSteps + 1) * kHidden> states;
    std::array<double, kSteps * kHidden> preactivations;
    std::array<double, kClasses> logits;
    std::array<double, kClasses> probabilities;
};

inline std::vector<std::size_t> parse_dimensions(const std::string& header) {
    std::vector<std::size_t> dims;
    std::size_t begin = 0;
    while (begin < header.size()) {
        const std::size_t end = header.find('*', begin);
        const std::string token = header.substr(begin, end == std::string::npos ? std::string::npos : end - begin);
        const std::size_t dim = static_cast<std::size_t>(std::stoull(token));
        if (!dim) throw std::runtime_error("array dimensions must be positive");
        dims.push_back(dim);
        if (end == std::string::npos) break;
        begin = end + 1;
    }
    if (dims.empty()) throw std::runtime_error("empty dimension header");
    return dims;
}

template <typename T>
inline std::vector<T> read_values(const std::string& path, std::vector<std::size_t>& dims) {
    std::ifstream input(path.c_str(), std::ios::binary);
    if (!input) throw std::runtime_error("cannot open input file: " + path);
    std::string header;
    std::getline(input, header);
    dims = parse_dimensions(header);
    const std::size_t count = std::accumulate(dims.begin(), dims.end(), std::size_t(1), std::multiplies<std::size_t>());
    std::vector<T> values(count);
    const std::streamsize bytes = static_cast<std::streamsize>(count * sizeof(T));
    input.read(reinterpret_cast<char*>(values.data()), bytes);
    if (input.gcount() != bytes) throw std::runtime_error("incomplete binary array: " + path);
    return values;
}

template <typename T>
inline void write_values(const std::string& path, const std::vector<std::size_t>& dims,
                         const std::vector<T>& values) {
    std::ofstream output(path.c_str(), std::ios::binary);
    if (!output) throw std::runtime_error("cannot create output file: " + path);
    for (std::size_t i = 0; i < dims.size(); ++i) { if (i) output << '*'; output << dims[i]; }
    output << '\n';
    output.write(reinterpret_cast<const char*>(values.data()), static_cast<std::streamsize>(values.size() * sizeof(T)));
    if (!output) throw std::runtime_error("failed writing output file: " + path);
}

inline void require_dims(const std::vector<std::size_t>& actual,
                         const std::vector<std::size_t>& expected, const std::string& name) {
    if (actual != expected) throw std::runtime_error("unexpected dimensions for " + name);
}

inline Dataset load_dataset(const std::string& directory, Parameters& parameters) {
    Dataset data;
    std::vector<std::size_t> dims;
    data.sequences = read_values<double>(directory + "/sequences.bin", dims);
    if (dims.size() != 3 || dims[1] != kSteps || dims[2] != kInput)
        throw std::runtime_error("sequences.bin dimensions must be batch*6*4");
    data.batch = dims[0];
    data.labels = read_values<std::int32_t>(directory + "/labels.bin", dims);
    require_dims(dims, {data.batch}, "labels.bin");
    std::vector<double> values = read_values<double>(directory + "/input_weights.bin", dims);
    require_dims(dims, {kInput, kHidden}, "input_weights.bin");
    std::copy(values.begin(), values.end(), parameters.input_weights.begin());
    values = read_values<double>(directory + "/recurrent_weights.bin", dims);
    require_dims(dims, {kHidden, kHidden}, "recurrent_weights.bin");
    std::copy(values.begin(), values.end(), parameters.recurrent_weights.begin());
    values = read_values<double>(directory + "/hidden_bias.bin", dims);
    require_dims(dims, {kHidden}, "hidden_bias.bin");
    std::copy(values.begin(), values.end(), parameters.hidden_bias.begin());
    values = read_values<double>(directory + "/output_weights.bin", dims);
    require_dims(dims, {kHidden, kClasses}, "output_weights.bin");
    std::copy(values.begin(), values.end(), parameters.output_weights.begin());
    values = read_values<double>(directory + "/output_bias.bin", dims);
    require_dims(dims, {kClasses}, "output_bias.bin");
    std::copy(values.begin(), values.end(), parameters.output_bias.begin());
    for (std::int32_t label : data.labels)
        if (label < 0 || static_cast<std::size_t>(label) >= kClasses) throw std::runtime_error("invalid class label");
    return data;
}

inline ForwardResult forward(const Dataset& data, std::size_t sample, const Parameters& parameters) {
    ForwardResult result;
    for (std::size_t h = 0; h < kHidden; ++h) result.states[h] = 0.0;
    for (std::size_t t = 0; t < kSteps; ++t) {
        for (std::size_t h = 0; h < kHidden; ++h) {
            double value = parameters.hidden_bias[h];
            for (std::size_t i = 0; i < kInput; ++i)
                value += data.sequences[(sample * kSteps + t) * kInput + i] * parameters.input_weights[i * kHidden + h];
            for (std::size_t k = 0; k < kHidden; ++k)
                value += result.states[t * kHidden + k] * parameters.recurrent_weights[k * kHidden + h];
            result.preactivations[t * kHidden + h] = value;
            result.states[(t + 1) * kHidden + h] = std::tanh(value);
        }
    }
    for (std::size_t c = 0; c < kClasses; ++c) {
        double value = parameters.output_bias[c];
        for (std::size_t h = 0; h < kHidden; ++h)
            value += result.states[kSteps * kHidden + h] * parameters.output_weights[h * kClasses + c];
        result.logits[c] = value;
    }
    const double maximum = *std::max_element(result.logits.begin(), result.logits.end());
    double exp_sum = 0.0;
    for (double value : result.logits) exp_sum += std::exp(value - maximum);
    for (std::size_t c = 0; c < kClasses; ++c)
        result.probabilities[c] = std::exp(result.logits[c] - maximum) / exp_sum;
    return result;
}

inline double accumulate_sample_gradient(const Dataset& data, std::size_t sample,
                                         const Parameters& parameters, Gradients& gradient) {
    const ForwardResult pass = forward(data, sample, parameters);
    const std::size_t label = static_cast<std::size_t>(data.labels[sample]);
    const double maximum = *std::max_element(pass.logits.begin(), pass.logits.end());
    double exp_sum = 0.0;
    for (double value : pass.logits) exp_sum += std::exp(value - maximum);
    const double loss = std::log(exp_sum) + maximum - pass.logits[label];
    std::array<double, kClasses> output_delta;
    for (std::size_t c = 0; c < kClasses; ++c) {
        output_delta[c] = pass.probabilities[c] - (c == label ? 1.0 : 0.0);
        gradient.output_bias[c] += output_delta[c];
    }
    std::array<double, kHidden> dh;
    dh.fill(0.0);
    for (std::size_t h = 0; h < kHidden; ++h) {
        for (std::size_t c = 0; c < kClasses; ++c) {
            gradient.output_weights[h * kClasses + c] += pass.states[kSteps * kHidden + h] * output_delta[c];
            dh[h] += parameters.output_weights[h * kClasses + c] * output_delta[c];
        }
    }
    std::array<double, kHidden> dh_previous;
    for (std::size_t reverse = 0; reverse < kSteps; ++reverse) {
        const std::size_t t = kSteps - 1 - reverse;
        std::array<double, kHidden> dz;
        for (std::size_t h = 0; h < kHidden; ++h) {
            const double state = pass.states[(t + 1) * kHidden + h];
            dz[h] = dh[h] * (1.0 - state * state);
            gradient.hidden_bias[h] += dz[h];
            for (std::size_t i = 0; i < kInput; ++i)
                gradient.input_weights[i * kHidden + h] +=
                    data.sequences[(sample * kSteps + t) * kInput + i] * dz[h];
            for (std::size_t k = 0; k < kHidden; ++k)
                gradient.recurrent_weights[k * kHidden + h] += pass.states[t * kHidden + k] * dz[h];
        }
        dh_previous.fill(0.0);
        for (std::size_t k = 0; k < kHidden; ++k)
            for (std::size_t h = 0; h < kHidden; ++h)
                dh_previous[k] += parameters.recurrent_weights[k * kHidden + h] * dz[h];
        dh = dh_previous;
    }
    return loss;
}

inline void apply_gradient(Parameters& parameters, const Gradients& sum_gradient,
                           std::size_t count, double learning_rate) {
    Gradients mean = sum_gradient;
    mean.scale(1.0 / static_cast<double>(count));
    for (std::size_t i = 0; i < parameters.input_weights.size(); ++i) parameters.input_weights[i] -= learning_rate * mean.input_weights[i];
    for (std::size_t i = 0; i < parameters.recurrent_weights.size(); ++i) parameters.recurrent_weights[i] -= learning_rate * mean.recurrent_weights[i];
    for (std::size_t i = 0; i < parameters.hidden_bias.size(); ++i) parameters.hidden_bias[i] -= learning_rate * mean.hidden_bias[i];
    for (std::size_t i = 0; i < parameters.output_weights.size(); ++i) parameters.output_weights[i] -= learning_rate * mean.output_weights[i];
    for (std::size_t i = 0; i < parameters.output_bias.size(); ++i) parameters.output_bias[i] -= learning_rate * mean.output_bias[i];
}

inline void train_range(const Dataset& data, const Parameters& parameters,
                        std::size_t begin, std::size_t end, Gradients& gradient,
                        double& loss_sum, double& compute_seconds) {
    const Clock::time_point start = Clock::now();
    for (std::size_t n = begin; n < end; ++n) loss_sum += accumulate_sample_gradient(data, n, parameters, gradient);
    compute_seconds = std::chrono::duration<double>(Clock::now() - start).count();
}

inline void ensure_directory(const std::string& path) {
    if (mkdir(path.c_str(), 0775) != 0 && errno != EEXIST) throw std::runtime_error("cannot create output directory: " + path);
}

inline void write_outputs(const Dataset& data, const Parameters& parameters,
                          const std::vector<double>& losses, const std::string& output_dir) {
    ensure_directory(output_dir);
    write_values(output_dir + "/input_weights-final.bin", {kInput, kHidden},
                 std::vector<double>(parameters.input_weights.begin(), parameters.input_weights.end()));
    write_values(output_dir + "/recurrent_weights-final.bin", {kHidden, kHidden},
                 std::vector<double>(parameters.recurrent_weights.begin(), parameters.recurrent_weights.end()));
    write_values(output_dir + "/hidden_bias-final.bin", {kHidden},
                 std::vector<double>(parameters.hidden_bias.begin(), parameters.hidden_bias.end()));
    write_values(output_dir + "/output_weights-final.bin", {kHidden, kClasses},
                 std::vector<double>(parameters.output_weights.begin(), parameters.output_weights.end()));
    write_values(output_dir + "/output_bias-final.bin", {kClasses},
                 std::vector<double>(parameters.output_bias.begin(), parameters.output_bias.end()));
    write_values(output_dir + "/loss.bin", {losses.size()}, losses);
    std::vector<double> probabilities(data.batch * kClasses);
    for (std::size_t n = 0; n < data.batch; ++n) {
        const ForwardResult result = forward(data, n, parameters);
        std::copy(result.probabilities.begin(), result.probabilities.end(), probabilities.begin() + n * kClasses);
    }
    write_values(output_dir + "/probabilities-final.bin", {data.batch, kClasses}, probabilities);
}

inline double seconds_since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

inline void print_timing(double input, double computation, double communication_sync, double output) {
    std::cout << "timing input_processing_seconds " << input << '\n'
              << "timing computation_seconds " << computation << '\n'
              << "timing communication_sync_seconds " << communication_sync << '\n'
              << "timing output_processing_seconds " << output << '\n';
}
}  // namespace rnn

#endif
