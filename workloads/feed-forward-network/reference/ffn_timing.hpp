#ifndef WORKLOADS_FEED_FORWARD_NETWORK_REFERENCE_FFN_TIMING_HPP
#define WORKLOADS_FEED_FORWARD_NETWORK_REFERENCE_FFN_TIMING_HPP

#include <chrono>
#include <iostream>

namespace ffn_timing {
typedef std::chrono::steady_clock Clock;

inline double seconds_since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

inline void log_phases(double input_processing_seconds,
                       double computation_seconds,
                       double communication_sync_seconds,
                       double output_processing_seconds) {
    std::cout << "timing input_processing_seconds " << input_processing_seconds << '\n'
              << "timing computation_seconds " << computation_seconds << '\n'
              << "timing communication_sync_seconds " << communication_sync_seconds << '\n'
              << "timing output_processing_seconds " << output_processing_seconds << '\n';
}
}

#endif
