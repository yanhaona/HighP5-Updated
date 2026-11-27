#ifndef WORKLOADS_CNN_REFERENCE_CNN_COMMON_HPP
#define WORKLOADS_CNN_REFERENCE_CNN_COMMON_HPP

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

namespace cnn {

constexpr std::size_t kImageHeight = 8;
constexpr std::size_t kImageWidth = 8;
constexpr std::size_t kImageSize = kImageHeight * kImageWidth;
constexpr std::size_t kFilters = 2;
constexpr std::size_t kKernel = 3;
constexpr std::size_t kConvHeight = kImageHeight - kKernel + 1;
constexpr std::size_t kConvWidth = kImageWidth - kKernel + 1;
constexpr std::size_t kPool = 2;
constexpr std::size_t kPoolHeight = kConvHeight / kPool;
constexpr std::size_t kPoolWidth = kConvWidth / kPool;
constexpr std::size_t kPooledPerFilter = kPoolHeight * kPoolWidth;
constexpr std::size_t kFlat = kFilters * kPooledPerFilter;
constexpr std::size_t kClasses = 3;
constexpr std::size_t kConvWeightCount = kFilters * kKernel * kKernel;
constexpr std::size_t kDenseWeightCount = kFlat * kClasses;
constexpr std::size_t kParameterCount = kConvWeightCount + kFilters +
                                       kDenseWeightCount + kClasses;

typedef std::chrono::steady_clock Clock;

struct ArrayData {
    std::vector<std::size_t> dimensions;
    std::vector<double> values;
};

struct IntArrayData {
    std::vector<std::size_t> dimensions;
    std::vector<std::int32_t> values;
};

struct Dataset {
    std::size_t batch;
    std::vector<double> images;
    std::vector<std::int32_t> labels;
};

struct Parameters {
    std::array<double, kConvWeightCount> conv_weights;
    std::array<double, kFilters> conv_bias;
    std::array<double, kDenseWeightCount> dense_weights;
    std::array<double, kClasses> dense_bias;
};

struct Gradients {
    std::array<double, kConvWeightCount> conv_weights;
    std::array<double, kFilters> conv_bias;
    std::array<double, kDenseWeightCount> dense_weights;
    std::array<double, kClasses> dense_bias;

    Gradients() { zero(); }
    void zero() {
        conv_weights.fill(0.0);
        conv_bias.fill(0.0);
        dense_weights.fill(0.0);
        dense_bias.fill(0.0);
    }
    void add(const Gradients& other) {
        for (std::size_t i = 0; i < conv_weights.size(); ++i) conv_weights[i] += other.conv_weights[i];
        for (std::size_t i = 0; i < conv_bias.size(); ++i) conv_bias[i] += other.conv_bias[i];
        for (std::size_t i = 0; i < dense_weights.size(); ++i) dense_weights[i] += other.dense_weights[i];
        for (std::size_t i = 0; i < dense_bias.size(); ++i) dense_bias[i] += other.dense_bias[i];
    }
    std::vector<double> pack() const {
        std::vector<double> packed;
        packed.reserve(kParameterCount);
        packed.insert(packed.end(), conv_weights.begin(), conv_weights.end());
        packed.insert(packed.end(), conv_bias.begin(), conv_bias.end());
        packed.insert(packed.end(), dense_weights.begin(), dense_weights.end());
        packed.insert(packed.end(), dense_bias.begin(), dense_bias.end());
        return packed;
    }
    void unpack(const std::vector<double>& packed) {
        if (packed.size() != kParameterCount) throw std::runtime_error("bad packed gradient size");
        std::size_t offset = 0;
        std::copy(packed.begin() + offset, packed.begin() + offset + conv_weights.size(), conv_weights.begin());
        offset += conv_weights.size();
        std::copy(packed.begin() + offset, packed.begin() + offset + conv_bias.size(), conv_bias.begin());
        offset += conv_bias.size();
        std::copy(packed.begin() + offset, packed.begin() + offset + dense_weights.size(), dense_weights.begin());
        offset += dense_weights.size();
        std::copy(packed.begin() + offset, packed.begin() + offset + dense_bias.size(), dense_bias.begin());
    }
    void scale(double factor) {
        for (std::size_t i = 0; i < conv_weights.size(); ++i) conv_weights[i] *= factor;
        for (std::size_t i = 0; i < conv_bias.size(); ++i) conv_bias[i] *= factor;
        for (std::size_t i = 0; i < dense_weights.size(); ++i) dense_weights[i] *= factor;
        for (std::size_t i = 0; i < dense_bias.size(); ++i) dense_bias[i] *= factor;
    }
};

struct ForwardResult {
    std::array<double, kFilters * kConvHeight * kConvWidth> conv_pre;
    std::array<double, kFilters * kConvHeight * kConvWidth> conv_act;
    std::array<double, kFlat> pooled;
    std::array<std::size_t, kFlat> pool_argmax;
    std::array<double, kClasses> logits;
    std::array<double, kClasses> probabilities;
};

inline std::size_t conv_index(std::size_t filter, std::size_t y, std::size_t x) {
    return (filter * kConvHeight + y) * kConvWidth + x;
}
inline std::size_t kernel_index(std::size_t filter, std::size_t y, std::size_t x) {
    return (filter * kKernel + y) * kKernel + x;
}
inline std::size_t pooled_index(std::size_t filter, std::size_t y, std::size_t x) {
    return (filter * kPoolHeight + y) * kPoolWidth + x;
}

inline std::vector<std::size_t> parse_dimensions(const std::string& header) {
    std::vector<std::size_t> dims;
    std::size_t begin = 0;
    while (begin < header.size()) {
        const std::size_t end = header.find('*', begin);
        const std::string token = header.substr(
            begin, end == std::string::npos ? std::string::npos : end - begin);
        const std::size_t dim = static_cast<std::size_t>(std::stoull(token));
        if (dim == 0) throw std::runtime_error("array dimensions must be positive");
        dims.push_back(dim);
        if (end == std::string::npos) break;
        begin = end + 1;
    }
    if (dims.empty()) throw std::runtime_error("empty array dimensions");
    return dims;
}

template <typename T>
inline std::vector<T> read_values(const std::string& path,
                                  std::vector<std::size_t>& dimensions) {
    std::ifstream file(path.c_str(), std::ios::binary);
    if (!file) throw std::runtime_error("cannot open input file: " + path);
    std::string header;
    std::getline(file, header);
    dimensions = parse_dimensions(header);
    const std::size_t count = std::accumulate(
        dimensions.begin(), dimensions.end(), std::size_t(1), std::multiplies<std::size_t>());
    std::vector<T> values(count);
    const std::streamsize bytes = static_cast<std::streamsize>(count * sizeof(T));
    file.read(reinterpret_cast<char*>(values.data()), bytes);
    if (file.gcount() != bytes) throw std::runtime_error("incomplete binary array: " + path);
    return values;
}

template <typename T>
inline void write_values(const std::string& path,
                         const std::vector<std::size_t>& dimensions,
                         const std::vector<T>& values) {
    std::ofstream file(path.c_str(), std::ios::binary);
    if (!file) throw std::runtime_error("cannot create output file: " + path);
    for (std::size_t i = 0; i < dimensions.size(); ++i) {
        if (i) file << '*';
        file << dimensions[i];
    }
    file << '\n';
    file.write(reinterpret_cast<const char*>(values.data()),
                static_cast<std::streamsize>(values.size() * sizeof(T)));
    if (!file) throw std::runtime_error("failed writing output file: " + path);
}

inline void require_dims(const std::vector<std::size_t>& actual,
                         const std::vector<std::size_t>& expected,
                         const std::string& name) {
    if (actual != expected) throw std::runtime_error("unexpected dimensions for " + name);
}

inline void ensure_directory(const std::string& path) {
    if (mkdir(path.c_str(), 0775) != 0 && errno != EEXIST) {
        throw std::runtime_error("cannot create output directory: " + path);
    }
}

inline Dataset load_dataset(const std::string& directory, Parameters& parameters) {
    Dataset data;
    std::vector<std::size_t> dims;
    data.images = read_values<double>(directory + "/images.bin", dims);
    if (dims.size() != 3 || dims[1] != kImageHeight || dims[2] != kImageWidth) {
        throw std::runtime_error("images.bin dimensions must be batch*8*8");
    }
    data.batch = dims[0];
    data.labels = read_values<std::int32_t>(directory + "/labels.bin", dims);
    require_dims(dims, std::vector<std::size_t>(1, data.batch), "labels.bin");

    std::vector<double> values = read_values<double>(directory + "/conv_weights.bin", dims);
    require_dims(dims, {kFilters, kKernel, kKernel}, "conv_weights.bin");
    std::copy(values.begin(), values.end(), parameters.conv_weights.begin());
    values = read_values<double>(directory + "/conv_bias.bin", dims);
    require_dims(dims, {kFilters}, "conv_bias.bin");
    std::copy(values.begin(), values.end(), parameters.conv_bias.begin());
    values = read_values<double>(directory + "/dense_weights.bin", dims);
    require_dims(dims, {kFlat, kClasses}, "dense_weights.bin");
    std::copy(values.begin(), values.end(), parameters.dense_weights.begin());
    values = read_values<double>(directory + "/dense_bias.bin", dims);
    require_dims(dims, {kClasses}, "dense_bias.bin");
    std::copy(values.begin(), values.end(), parameters.dense_bias.begin());

    for (std::int32_t label : data.labels) {
        if (label < 0 || static_cast<std::size_t>(label) >= kClasses) {
            throw std::runtime_error("label outside [0, classes)");
        }
    }
    return data;
}

inline ForwardResult forward(const Dataset& data, std::size_t sample,
                             const Parameters& parameters) {
    ForwardResult result;
    const double* image = &data.images[sample * kImageSize];
    for (std::size_t f = 0; f < kFilters; ++f) {
        for (std::size_t y = 0; y < kConvHeight; ++y) {
            for (std::size_t x = 0; x < kConvWidth; ++x) {
                double value = parameters.conv_bias[f];
                for (std::size_t ky = 0; ky < kKernel; ++ky) {
                    for (std::size_t kx = 0; kx < kKernel; ++kx) {
                        value += image[(y + ky) * kImageWidth + x + kx] *
                                 parameters.conv_weights[kernel_index(f, ky, kx)];
                    }
                }
                const std::size_t at = conv_index(f, y, x);
                result.conv_pre[at] = value;
                result.conv_act[at] = std::max(0.0, value);
            }
        }
        for (std::size_t py = 0; py < kPoolHeight; ++py) {
            for (std::size_t px = 0; px < kPoolWidth; ++px) {
                const std::size_t y0 = py * kPool;
                const std::size_t x0 = px * kPool;
                std::size_t best = conv_index(f, y0, x0);
                for (std::size_t dy = 0; dy < kPool; ++dy) {
                    for (std::size_t dx = 0; dx < kPool; ++dx) {
                        const std::size_t candidate = conv_index(f, y0 + dy, x0 + dx);
                        if (result.conv_act[candidate] > result.conv_act[best]) best = candidate;
                    }
                }
                const std::size_t p = pooled_index(f, py, px);
                result.pooled[p] = result.conv_act[best];
                result.pool_argmax[p] = best;
            }
        }
    }

    for (std::size_t c = 0; c < kClasses; ++c) {
        double value = parameters.dense_bias[c];
        for (std::size_t p = 0; p < kFlat; ++p) {
            value += result.pooled[p] * parameters.dense_weights[p * kClasses + c];
        }
        result.logits[c] = value;
    }
    const double maximum = *std::max_element(result.logits.begin(), result.logits.end());
    double denominator = 0.0;
    for (double logit : result.logits) denominator += std::exp(logit - maximum);
    for (std::size_t c = 0; c < kClasses; ++c) {
        result.probabilities[c] = std::exp(result.logits[c] - maximum) / denominator;
    }
    return result;
}

inline double accumulate_sample_gradient(const Dataset& data, std::size_t sample,
                                         const Parameters& parameters,
                                         Gradients& gradient) {
    const ForwardResult pass = forward(data, sample, parameters);
    const std::size_t label = static_cast<std::size_t>(data.labels[sample]);
    const double maximum = *std::max_element(pass.logits.begin(), pass.logits.end());
    double exp_sum = 0.0;
    for (double value : pass.logits) exp_sum += std::exp(value - maximum);
    const double loss = std::log(exp_sum) + maximum - pass.logits[label];

    std::array<double, kClasses> output_delta;
    for (std::size_t c = 0; c < kClasses; ++c) {
        output_delta[c] = pass.probabilities[c] - (c == label ? 1.0 : 0.0);
        gradient.dense_bias[c] += output_delta[c];
    }
    std::array<double, kFlat> pooled_delta;
    pooled_delta.fill(0.0);
    for (std::size_t p = 0; p < kFlat; ++p) {
        for (std::size_t c = 0; c < kClasses; ++c) {
            gradient.dense_weights[p * kClasses + c] += pass.pooled[p] * output_delta[c];
            pooled_delta[p] += parameters.dense_weights[p * kClasses + c] * output_delta[c];
        }
    }

    const double* image = &data.images[sample * kImageSize];
    for (std::size_t p = 0; p < kFlat; ++p) {
        const std::size_t conv_at = pass.pool_argmax[p];
        if (pass.conv_pre[conv_at] <= 0.0) continue;
        const std::size_t filter = p / kPooledPerFilter;
        const std::size_t conv_y = (conv_at / kConvWidth) % kConvHeight;
        const std::size_t conv_x = conv_at % kConvWidth;
        const double delta = pooled_delta[p];
        gradient.conv_bias[filter] += delta;
        for (std::size_t ky = 0; ky < kKernel; ++ky) {
            for (std::size_t kx = 0; kx < kKernel; ++kx) {
                gradient.conv_weights[kernel_index(filter, ky, kx)] +=
                    image[(conv_y + ky) * kImageWidth + conv_x + kx] * delta;
            }
        }
    }
    return loss;
}

inline void apply_gradient(Parameters& parameters, const Gradients& sum_gradient,
                           double loss_sum, std::size_t sample_count,
                           double learning_rate) {
    (void)loss_sum;
    Gradients mean_gradient = sum_gradient;
    mean_gradient.scale(1.0 / static_cast<double>(sample_count));
    for (std::size_t i = 0; i < parameters.conv_weights.size(); ++i)
        parameters.conv_weights[i] -= learning_rate * mean_gradient.conv_weights[i];
    for (std::size_t i = 0; i < parameters.conv_bias.size(); ++i)
        parameters.conv_bias[i] -= learning_rate * mean_gradient.conv_bias[i];
    for (std::size_t i = 0; i < parameters.dense_weights.size(); ++i)
        parameters.dense_weights[i] -= learning_rate * mean_gradient.dense_weights[i];
    for (std::size_t i = 0; i < parameters.dense_bias.size(); ++i)
        parameters.dense_bias[i] -= learning_rate * mean_gradient.dense_bias[i];
}

inline void write_outputs(const Dataset& data, const Parameters& parameters,
                          const std::vector<double>& losses,
                          const std::string& output_directory) {
    ensure_directory(output_directory);
    write_values(output_directory + "/conv_weights-final.bin", {kFilters, kKernel, kKernel},
                 std::vector<double>(parameters.conv_weights.begin(), parameters.conv_weights.end()));
    write_values(output_directory + "/conv_bias-final.bin", {kFilters},
                 std::vector<double>(parameters.conv_bias.begin(), parameters.conv_bias.end()));
    write_values(output_directory + "/dense_weights-final.bin", {kFlat, kClasses},
                 std::vector<double>(parameters.dense_weights.begin(), parameters.dense_weights.end()));
    write_values(output_directory + "/dense_bias-final.bin", {kClasses},
                 std::vector<double>(parameters.dense_bias.begin(), parameters.dense_bias.end()));
    write_values(output_directory + "/loss.bin", {losses.size()}, losses);
    std::vector<double> probabilities(data.batch * kClasses);
    for (std::size_t sample = 0; sample < data.batch; ++sample) {
        const ForwardResult result = forward(data, sample, parameters);
        std::copy(result.probabilities.begin(), result.probabilities.end(),
                  probabilities.begin() + sample * kClasses);
    }
    write_values(output_directory + "/probabilities-final.bin", {data.batch, kClasses}, probabilities);
}

inline double seconds_since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

inline void print_timing(double input_seconds, double compute_seconds,
                         double communication_seconds, double output_seconds) {
    std::cout << "timing input_processing_seconds " << input_seconds << '\n'
              << "timing computation_seconds " << compute_seconds << '\n'
              << "timing communication_sync_seconds " << communication_seconds << '\n'
              << "timing output_processing_seconds " << output_seconds << '\n';
}

inline void train_range(const Dataset& data, const Parameters& parameters,
                        std::size_t begin, std::size_t end,
                        Gradients& gradient, double& loss_sum,
                        double& compute_seconds) {
    const Clock::time_point compute_start = Clock::now();
    for (std::size_t sample = begin; sample < end; ++sample) {
        loss_sum += accumulate_sample_gradient(data, sample, parameters, gradient);
    }
    compute_seconds = seconds_since(compute_start);
}

}  // namespace cnn

#endif
