// Small tests for common ODE input mistakes.
// Run from the repository root:
// g++ -std=c++17 -Wall -Wextra tests/test_input_validation.cpp -o test_inputs
// ./test_inputs

#include "../src/input_validation.hpp"

#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

void expect_valid(double t0, double t1, double dt,
                  const std::vector<double>& y0)
{
    asc_ode::validate_inputs(t0, t1, dt, y0);
}

void expect_invalid(double t0, double t1, double dt,
                    const std::vector<double>& y0)
{
    try {
        asc_ode::validate_inputs(t0, t1, dt, y0);
    } catch (const std::invalid_argument&) {
        return; // expected
    }
    throw std::runtime_error("Invalid input was accepted");
}

int main()
{
    try {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const double inf = std::numeric_limits<double>::infinity();

        // Normal inputs and zero initial values should work.
        expect_valid(0.0, 1.0, 0.1, {1.0});
        expect_valid(2.0, 3.0, 0.2, {0.0, -1.0, 3.0});

        // Step size should be positive and finite.
        expect_invalid(0.0, 1.0, 0.0, {1.0});
        expect_invalid(0.0, 1.0, -0.1, {1.0});
        expect_invalid(0.0, 1.0, nan, {1.0});
        expect_invalid(0.0, 1.0, inf, {1.0});

        // End time should be later than start time.
        expect_invalid(1.0, 1.0, 0.1, {1.0});
        expect_invalid(2.0, 1.0, 0.1, {1.0});
        expect_invalid(nan, 1.0, 0.1, {1.0});
        expect_invalid(0.0, inf, 0.1, {1.0});

        // State vector should contain finite values.
        expect_invalid(0.0, 1.0, 0.1, {});
        expect_invalid(0.0, 1.0, 0.1, {1.0, nan});
        expect_invalid(0.0, 1.0, 0.1, {inf});
        expect_invalid(0.0, 1.0, 0.1, {-inf});

        std::cout << "All input validation tests passed.\n";
    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
