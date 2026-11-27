#ifndef WORKLOADS_LSTM_REFERENCE_LSTM_COMMON_HPP
#define WORKLOADS_LSTM_REFERENCE_LSTM_COMMON_HPP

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

namespace lstm {
constexpr std::size_t kSteps = 6;
constexpr std::size_t kInput = 4;
constexpr std::size_t kHidden = 5;
constexpr std::size_t kGates = 4; // input, forget, output, candidate
constexpr std::size_t kClasses = 3;
constexpr std::size_t kGateWidth = kGates * kHidden;
constexpr std::size_t kWxhCount = kInput * kGateWidth;
constexpr std::size_t kWhhCount = kHidden * kGateWidth;
constexpr std::size_t kWhyCount = kHidden * kClasses;
constexpr std::size_t kParameterCount = kWxhCount + kWhhCount + kGateWidth + kWhyCount + kClasses;
typedef std::chrono::steady_clock Clock;

struct Dataset { std::size_t batch; std::vector<double> sequences; std::vector<std::int32_t> labels; };
struct Parameters {
    std::array<double, kWxhCount> input_weights;
    std::array<double, kWhhCount> recurrent_weights;
    std::array<double, kGateWidth> gate_bias;
    std::array<double, kWhyCount> output_weights;
    std::array<double, kClasses> output_bias;
};

struct Gradients {
    std::array<double, kWxhCount> input_weights;
    std::array<double, kWhhCount> recurrent_weights;
    std::array<double, kGateWidth> gate_bias;
    std::array<double, kWhyCount> output_weights;
    std::array<double, kClasses> output_bias;
    Gradients() { zero(); }
    void zero() {
        input_weights.fill(0.0); recurrent_weights.fill(0.0); gate_bias.fill(0.0);
        output_weights.fill(0.0); output_bias.fill(0.0);
    }
    template <typename A> static void add_array(A& a, const A& b) {
        for (std::size_t i = 0; i < a.size(); ++i) a[i] += b[i];
    }
    template <typename A> static void scale_array(A& a, double x) {
        for (std::size_t i = 0; i < a.size(); ++i) a[i] *= x;
    }
    void add(const Gradients& other) {
        add_array(input_weights, other.input_weights); add_array(recurrent_weights, other.recurrent_weights);
        add_array(gate_bias, other.gate_bias); add_array(output_weights, other.output_weights);
        add_array(output_bias, other.output_bias);
    }
    void scale(double x) {
        scale_array(input_weights, x); scale_array(recurrent_weights, x); scale_array(gate_bias, x);
        scale_array(output_weights, x); scale_array(output_bias, x);
    }
    std::vector<double> pack() const {
        std::vector<double> result;
        result.reserve(kParameterCount);
        result.insert(result.end(), input_weights.begin(), input_weights.end());
        result.insert(result.end(), recurrent_weights.begin(), recurrent_weights.end());
        result.insert(result.end(), gate_bias.begin(), gate_bias.end());
        result.insert(result.end(), output_weights.begin(), output_weights.end());
        result.insert(result.end(), output_bias.begin(), output_bias.end());
        return result;
    }
    void unpack(const std::vector<double>& values) {
        if (values.size() != kParameterCount) throw std::runtime_error("bad packed gradient size");
        std::size_t offset = 0;
        std::copy(values.begin() + offset, values.begin() + offset + input_weights.size(), input_weights.begin()); offset += input_weights.size();
        std::copy(values.begin() + offset, values.begin() + offset + recurrent_weights.size(), recurrent_weights.begin()); offset += recurrent_weights.size();
        std::copy(values.begin() + offset, values.begin() + offset + gate_bias.size(), gate_bias.begin()); offset += gate_bias.size();
        std::copy(values.begin() + offset, values.begin() + offset + output_weights.size(), output_weights.begin()); offset += output_weights.size();
        std::copy(values.begin() + offset, values.begin() + offset + output_bias.size(), output_bias.begin());
    }
};

struct ForwardResult {
    std::array<double, (kSteps + 1) * kHidden> hidden;
    std::array<double, (kSteps + 1) * kHidden> cell;
    std::array<double, kSteps * kGateWidth> gate_values;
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
    std::string header; std::getline(input, header); dims = parse_dimensions(header);
    const std::size_t count = std::accumulate(dims.begin(), dims.end(), std::size_t(1), std::multiplies<std::size_t>());
    std::vector<T> values(count);
    const std::streamsize bytes = static_cast<std::streamsize>(count * sizeof(T));
    input.read(reinterpret_cast<char*>(values.data()), bytes);
    if (input.gcount() != bytes) throw std::runtime_error("incomplete binary array: " + path);
    return values;
}

template <typename T>
inline void write_values(const std::string& path, const std::vector<std::size_t>& dims, const std::vector<T>& values) {
    std::ofstream output(path.c_str(), std::ios::binary);
    if (!output) throw std::runtime_error("cannot create output file: " + path);
    for (std::size_t i = 0; i < dims.size(); ++i) { if (i) output << '*'; output << dims[i]; }
    output << '\n';
    output.write(reinterpret_cast<const char*>(values.data()), static_cast<std::streamsize>(values.size() * sizeof(T)));
    if (!output) throw std::runtime_error("failed writing output file: " + path);
}

inline void require_dims(const std::vector<std::size_t>& actual, const std::vector<std::size_t>& expected, const std::string& name) {
    if (actual != expected) throw std::runtime_error("unexpected dimensions for " + name);
}

inline Dataset load_dataset(const std::string& directory, Parameters& parameters) {
    Dataset data; std::vector<std::size_t> dims;
    data.sequences = read_values<double>(directory + "/sequences.bin", dims);
    if (dims.size() != 3 || dims[1] != kSteps || dims[2] != kInput)
        throw std::runtime_error("sequences.bin dimensions must be batch*6*4");
    data.batch = dims[0];
    data.labels = read_values<std::int32_t>(directory + "/labels.bin", dims);
    require_dims(dims, {data.batch}, "labels.bin");
    std::vector<double> values = read_values<double>(directory + "/input_weights.bin", dims);
    require_dims(dims, {kInput, kGateWidth}, "input_weights.bin");
    std::copy(values.begin(), values.end(), parameters.input_weights.begin());
    values = read_values<double>(directory + "/recurrent_weights.bin", dims);
    require_dims(dims, {kHidden, kGateWidth}, "recurrent_weights.bin");
    std::copy(values.begin(), values.end(), parameters.recurrent_weights.begin());
    values = read_values<double>(directory + "/gate_bias.bin", dims);
    require_dims(dims, {kGateWidth}, "gate_bias.bin");
    std::copy(values.begin(), values.end(), parameters.gate_bias.begin());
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

inline double sigmoid(double value) {
    if (value >= 0.0) { const double e = std::exp(-value); return 1.0 / (1.0 + e); }
    const double e = std::exp(value); return e / (1.0 + e);
}

inline ForwardResult forward(const Dataset& data, std::size_t sample, const Parameters& p) {
    ForwardResult r;
    for (std::size_t h = 0; h < kHidden; ++h) { r.hidden[h] = 0.0; r.cell[h] = 0.0; }
    for (std::size_t t = 0; t < kSteps; ++t) {
        for (std::size_t h = 0; h < kHidden; ++h) {
            double z[kGates];
            for (std::size_t g = 0; g < kGates; ++g) {
                const std::size_t q = g * kHidden + h;
                double value = p.gate_bias[q];
                for (std::size_t i = 0; i < kInput; ++i)
                    value += data.sequences[(sample * kSteps + t) * kInput + i] * p.input_weights[i * kGateWidth + q];
                for (std::size_t k = 0; k < kHidden; ++k)
                    value += r.hidden[t * kHidden + k] * p.recurrent_weights[k * kGateWidth + q];
                z[g] = value;
            }
            const double ig = sigmoid(z[0]), fg = sigmoid(z[1]), og = sigmoid(z[2]), gg = std::tanh(z[3]);
            r.gate_values[t * kGateWidth + h] = ig;
            r.gate_values[t * kGateWidth + kHidden + h] = fg;
            r.gate_values[t * kGateWidth + 2 * kHidden + h] = og;
            r.gate_values[t * kGateWidth + 3 * kHidden + h] = gg;
            const double c = fg * r.cell[t * kHidden + h] + ig * gg;
            r.cell[(t + 1) * kHidden + h] = c;
            r.hidden[(t + 1) * kHidden + h] = og * std::tanh(c);
        }
    }
    for (std::size_t c = 0; c < kClasses; ++c) {
        double value = p.output_bias[c];
        for (std::size_t h = 0; h < kHidden; ++h)
            value += r.hidden[kSteps * kHidden + h] * p.output_weights[h * kClasses + c];
        r.logits[c] = value;
    }
    const double maximum = *std::max_element(r.logits.begin(), r.logits.end());
    double exp_sum = 0.0;
    for (double value : r.logits) exp_sum += std::exp(value - maximum);
    for (std::size_t c = 0; c < kClasses; ++c) r.probabilities[c] = std::exp(r.logits[c] - maximum) / exp_sum;
    return r;
}

inline double accumulate_sample_gradient(const Dataset& data, std::size_t sample, const Parameters& p, Gradients& grad) {
    const ForwardResult pass = forward(data, sample, p);
    const std::size_t label = static_cast<std::size_t>(data.labels[sample]);
    const double maximum = *std::max_element(pass.logits.begin(), pass.logits.end());
    double exp_sum = 0.0;
    for (double value : pass.logits) exp_sum += std::exp(value - maximum);
    const double loss = std::log(exp_sum) + maximum - pass.logits[label];
    double dh[kHidden] = {0.0};
    double dc[kHidden] = {0.0};
    for (std::size_t c = 0; c < kClasses; ++c) {
        const double dy = pass.probabilities[c] - (c == label ? 1.0 : 0.0);
        grad.output_bias[c] += dy;
        for (std::size_t h = 0; h < kHidden; ++h) {
            grad.output_weights[h * kClasses + c] += pass.hidden[kSteps * kHidden + h] * dy;
            dh[h] += p.output_weights[h * kClasses + c] * dy;
        }
    }
    for (std::size_t reverse = 0; reverse < kSteps; ++reverse) {
        const std::size_t t = kSteps - 1 - reverse;
        double da[kGateWidth] = {0.0};
        double dh_previous[kHidden] = {0.0};
        double dc_previous[kHidden] = {0.0};
        for (std::size_t h = 0; h < kHidden; ++h) {
            const double ig = pass.gate_values[t * kGateWidth + h];
            const double fg = pass.gate_values[t * kGateWidth + kHidden + h];
            const double og = pass.gate_values[t * kGateWidth + 2 * kHidden + h];
            const double gg = pass.gate_values[t * kGateWidth + 3 * kHidden + h];
            const double c = pass.cell[(t + 1) * kHidden + h];
            const double tanh_c = std::tanh(c);
            const double dc_total = dc[h] + dh[h] * og * (1.0 - tanh_c * tanh_c);
            const double di = dc_total * gg;
            const double df = dc_total * pass.cell[t * kHidden + h];
            const double dout = dh[h] * tanh_c;
            const double dg = dc_total * ig;
            da[h] = di * ig * (1.0 - ig);
            da[kHidden + h] = df * fg * (1.0 - fg);
            da[2 * kHidden + h] = dout * og * (1.0 - og);
            da[3 * kHidden + h] = dg * (1.0 - gg * gg);
            dc_previous[h] = dc_total * fg;
        }
        for (std::size_t g = 0; g < kGates; ++g) {
            for (std::size_t h = 0; h < kHidden; ++h) {
                const std::size_t q = g * kHidden + h;
                grad.gate_bias[q] += da[q];
                for (std::size_t i = 0; i < kInput; ++i)
                    grad.input_weights[i * kGateWidth + q] += data.sequences[(sample * kSteps + t) * kInput + i] * da[q];
                for (std::size_t k = 0; k < kHidden; ++k) {
                    grad.recurrent_weights[k * kGateWidth + q] += pass.hidden[t * kHidden + k] * da[q];
                    dh_previous[k] += p.recurrent_weights[k * kGateWidth + q] * da[q];
                }
            }
        }
        for (std::size_t h = 0; h < kHidden; ++h) { dh[h] = dh_previous[h]; dc[h] = dc_previous[h]; }
    }
    return loss;
}

inline void apply_gradient(Parameters& p, const Gradients& sum, std::size_t count, double learning_rate) {
    Gradients mean = sum; mean.scale(1.0 / static_cast<double>(count));
    for (std::size_t i = 0; i < p.input_weights.size(); ++i) p.input_weights[i] -= learning_rate * mean.input_weights[i];
    for (std::size_t i = 0; i < p.recurrent_weights.size(); ++i) p.recurrent_weights[i] -= learning_rate * mean.recurrent_weights[i];
    for (std::size_t i = 0; i < p.gate_bias.size(); ++i) p.gate_bias[i] -= learning_rate * mean.gate_bias[i];
    for (std::size_t i = 0; i < p.output_weights.size(); ++i) p.output_weights[i] -= learning_rate * mean.output_weights[i];
    for (std::size_t i = 0; i < p.output_bias.size(); ++i) p.output_bias[i] -= learning_rate * mean.output_bias[i];
}

inline void train_range(const Dataset& data, const Parameters& p, std::size_t begin, std::size_t end,
                        Gradients& grad, double& loss_sum, double& compute_seconds) {
    const Clock::time_point start = Clock::now();
    for (std::size_t n = begin; n < end; ++n) loss_sum += accumulate_sample_gradient(data, n, p, grad);
    compute_seconds = std::chrono::duration<double>(Clock::now() - start).count();
}

inline void ensure_directory(const std::string& path) {
    if (mkdir(path.c_str(), 0775) != 0 && errno != EEXIST) throw std::runtime_error("cannot create output directory: " + path);
}
inline void write_outputs(const Dataset& data, const Parameters& p, const std::vector<double>& losses, const std::string& out) {
    ensure_directory(out);
    write_values(out + "/input_weights-final.bin", {kInput, kGateWidth}, std::vector<double>(p.input_weights.begin(), p.input_weights.end()));
    write_values(out + "/recurrent_weights-final.bin", {kHidden, kGateWidth}, std::vector<double>(p.recurrent_weights.begin(), p.recurrent_weights.end()));
    write_values(out + "/gate_bias-final.bin", {kGateWidth}, std::vector<double>(p.gate_bias.begin(), p.gate_bias.end()));
    write_values(out + "/output_weights-final.bin", {kHidden, kClasses}, std::vector<double>(p.output_weights.begin(), p.output_weights.end()));
    write_values(out + "/output_bias-final.bin", {kClasses}, std::vector<double>(p.output_bias.begin(), p.output_bias.end()));
    write_values(out + "/loss.bin", {losses.size()}, losses);
    std::vector<double> probabilities(data.batch * kClasses);
    for (std::size_t n = 0; n < data.batch; ++n) {
        const ForwardResult result = forward(data, n, p);
        std::copy(result.probabilities.begin(), result.probabilities.end(), probabilities.begin() + n * kClasses);
    }
    write_values(out + "/probabilities-final.bin", {data.batch, kClasses}, probabilities);
}
inline double seconds_since(Clock::time_point start) { return std::chrono::duration<double>(Clock::now() - start).count(); }
inline void print_timing(double input, double computation, double communication_sync, double output) {
    std::cout << "timing input_processing_seconds " << input << '\n'
              << "timing computation_seconds " << computation << '\n'
              << "timing communication_sync_seconds " << communication_sync << '\n'
              << "timing output_processing_seconds " << output << '\n';
}
} // namespace lstm

#endif
