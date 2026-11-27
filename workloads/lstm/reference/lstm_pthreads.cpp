#include "lstm_common.hpp"

#include <pthread.h>

namespace {
struct Worker {
    lstm::Gradients gradient;
    double loss_sum;
    double compute_seconds;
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
    if (argc != 6) {
        std::cerr << "Usage: " << argv[0] << " INPUT_DIR EPOCHS LEARNING_RATE OUTPUT_DIR THREADS\n";
        return 2;
    }
    try {
        const std::size_t epochs = static_cast<std::size_t>(std::stoull(argv[2]));
        const double learning_rate = std::stod(argv[3]);
        const std::size_t requested_threads = static_cast<std::size_t>(std::stoull(argv[5]));
        if (!epochs || learning_rate <= 0.0 || !requested_threads)
            throw std::runtime_error("epochs, learning rate, and thread count must be positive");
        lstm::Parameters parameters;
        const lstm::Clock::time_point input_start = lstm::Clock::now();
        const lstm::Dataset data = lstm::load_dataset(argv[1], parameters);
        const double input_seconds = lstm::seconds_since(input_start);
        const std::size_t thread_count = std::min(requested_threads, data.batch);
        std::vector<double> losses(epochs, 0.0);
        double compute_seconds = 0.0, synchronization_seconds = 0.0;

        for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
            const lstm::Clock::time_point parallel_start = lstm::Clock::now();
            std::vector<Worker> workers(thread_count);
            std::vector<pthread_t> threads(thread_count);
            std::size_t created = 0;
            for (std::size_t t = 0; t < thread_count; ++t) {
                workers[t].begin = data.batch * t / thread_count;
                workers[t].end = data.batch * (t + 1) / thread_count;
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
            double max_worker = 0.0, loss_sum = 0.0;
            lstm::Gradients total;
            const lstm::Clock::time_point merge_start = lstm::Clock::now();
            for (std::size_t t = 0; t < thread_count; ++t) {
                total.add(workers[t].gradient);
                loss_sum += workers[t].loss_sum;
                max_worker = std::max(max_worker, workers[t].compute_seconds);
            }
            synchronization_seconds += std::max(0.0, wall - max_worker) + lstm::seconds_since(merge_start);
            compute_seconds += max_worker;
            losses[epoch] = loss_sum / static_cast<double>(data.batch);
            const lstm::Clock::time_point update_start = lstm::Clock::now();
            lstm::apply_gradient(parameters, total, data.batch, learning_rate);
            compute_seconds += lstm::seconds_since(update_start);
            std::cout << "epoch " << (epoch + 1) << " mean_cross_entropy " << losses[epoch] << '\n';
        }
        const lstm::Clock::time_point output_start = lstm::Clock::now();
        lstm::write_outputs(data, parameters, losses, argv[4]);
        const double output_seconds = lstm::seconds_since(output_start);
        lstm::print_timing(input_seconds, compute_seconds, synchronization_seconds, output_seconds);
    } catch (const std::exception& error) {
        std::cerr << "LSTM pthread reference error: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
