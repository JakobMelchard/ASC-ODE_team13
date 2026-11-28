#pragma once

#include <cmath>
#include <stdexcept>
#include <vector>

namespace asc_ode {

// Basic checks before solving an ODE forward in time.
inline void validate_inputs(double start_time,
                            double end_time,
                            double step_size,
                            const std::vector<double>& initial_values)
{
    if (!std::isfinite(start_time) || !std::isfinite(end_time)) {
        throw std::invalid_argument("Start and end times must be finite");
    }
    if (end_time <= start_time) {
        throw std::invalid_argument("End time must be after start time");
    }
    if (!std::isfinite(step_size) || step_size <= 0.0) {
        throw std::invalid_argument("Step size must be finite and positive");
    }
    if (initial_values.empty()) {
        throw std::invalid_argument("Initial values must not be empty");
    }
    for (double value : initial_values) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Initial values must be finite");
        }
    }
}

} // namespace asc_ode
