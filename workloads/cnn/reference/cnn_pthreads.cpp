#include "cnn_common.hpp"

#include <pthread.h>

namespace {
struct Worker {
    cnn::Gradients gradient;
    double loss_sum;
    double compute_seconds;
    std::size_t begin;
    std::size_t end;
    const cnn::Dataset* data;
    const cnn::Parameters* parameters;
    Worker() : loss_sum(0.0), compute_seconds(0.0), begin(0), end(0), data(NULL), parameters(NULL) {}
};

void* run_worker(void* argument) {
    Worker* worker = static_cast<Worker*>(argument);
    cnn::train_range(*worker->data, *worker->parameters, worker->begin, worker->end,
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
        if (epochs == 0 || learning_rate <= 0.0 || requested_threads == 0)
            throw std::runtime_error("epochs, learning rate, and thread count must be positive");

        const cnn::Clock::time_point input_start = cnn::Clock::now();
        cnn::Parameters parameters;
        const cnn::Dataset data = cnn::load_dataset(argv[1], parameters);
        const double input_seconds = cnn::seconds_since(input_start);
        const std::size_t thread_count = std::min(requested_threads, data.batch);
        std::vector<double> losses(epochs, 0.0);
        double compute_seconds = 0.0;
        double synchronization_seconds = 0.0;

        for (std::size_t epoch = 0; epoch < epochs; ++epoch) {
            const cnn::Clock::time_point parallel_start = cnn::Clock::now();
            std::vector<Worker> workers(thread_count);
            std::vector<pthread_t> threads(thread_count);
            std::size_t created_threads = 0;
            for (std::size_t t = 0; t < thread_count; ++t) {
                workers[t].begin = data.batch * t / thread_count;
                workers[t].end = data.batch * (t + 1) / thread_count;
                workers[t].data = &data;
                workers[t].parameters = &parameters;
                if (pthread_create(&threads[t], NULL, run_worker, &workers[t]) != 0) {
                    for (std::size_t joined = 0; joined < created_threads; ++joined)
                        pthread_join(threads[joined], NULL);
                    throw std::runtime_error("pthread_create failed");
                }
                ++created_threads;
            }
            int join_error = 0;
            for (std::size_t t = 0; t < thread_count; ++t)
                if (pthread_join(threads[t], NULL) != 0) join_error = 1;
            if (join_error) throw std::runtime_error("pthread_join failed");
            const double parallel_wall = cnn::seconds_since(parallel_start);

            double max_worker_compute = 0.0;
            for (std::size_t t = 0; t < thread_count; ++t)
                max_worker_compute = std::max(max_worker_compute, workers[t].compute_seconds);
            compute_seconds += max_worker_compute;
            synchronization_seconds += std::max(0.0, parallel_wall - max_worker_compute);

            const cnn::Clock::time_point merge_start = cnn::Clock::now();
            cnn::Gradients total_gradient;
            double loss_sum = 0.0;
            for (std::size_t t = 0; t < thread_count; ++t) {
                total_gradient.add(workers[t].gradient);
                loss_sum += workers[t].loss_sum;
            }
            synchronization_seconds += cnn::seconds_since(merge_start);
            losses[epoch] = loss_sum / static_cast<double>(data.batch);

            const cnn::Clock::time_point update_start = cnn::Clock::now();
            cnn::apply_gradient(parameters, total_gradient, loss_sum, data.batch, learning_rate);
            compute_seconds += cnn::seconds_since(update_start);
            std::cout << "epoch " << (epoch + 1) << " mean_cross_entropy " << losses[epoch] << '\n';
        }

        const cnn::Clock::time_point output_start = cnn::Clock::now();
        cnn::write_outputs(data, parameters, losses, argv[4]);
        const double output_seconds = cnn::seconds_since(output_start);
        cnn::print_timing(input_seconds, compute_seconds, synchronization_seconds, output_seconds);
    } catch (const std::exception& error) {
        std::cerr << "CNN pthread reference error: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
