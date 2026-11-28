# Notes on numerical accuracy and stability

I wrote these short notes to explain why the time step matters when we solve an ordinary differential equation (ODE) numerically.

## Step size and error

When solving an ODE, we calculate the solution at discrete time points. The distance between two points is the **step size** `h`.

- A smaller `h` usually gives a more accurate result, but we need more steps.
- A larger `h` needs fewer steps, but can give a larger error or even an unstable result.
- The **absolute error** at a given time is `|numerical solution - exact solution|`.

Making `h` smaller does not always help forever because floating-point rounding errors can also become important.

## Simple example with Euler's method

Consider

\[
y'(t)=-2y(t), \qquad y(0)=1.
\]

The exact solution is

\[
y(t)=e^{-2t}.
\]

At `t = 1`, the exact value is approximately `0.135335`.

For **forward Euler**, the update is

\[
y_{n+1}=y_n+h(-2y_n)=(1-2h)y_n.
\]

The following Python code calculates the value at `t = 1` for different step sizes:

```python
import math

exact = math.exp(-2)

for N in [2, 4, 10, 20]:
    h = 1 / N
    y = 1.0

    for _ in range(N):
        y = (1 - 2*h) * y

    error = abs(y - exact)
    print(f"N={N:2d}, h={h:.2f}, y={y:.6f}, error={error:.6f}")
```

Example results:

| Steps `N` | Step size `h` | Approximation at `t = 1` | Absolute error |
| ---: | ---: | ---: | ---: |
| 2 | 0.50 | 0.000000 | 0.135335 |
| 4 | 0.25 | 0.062500 | 0.072835 |
| 10 | 0.10 | 0.107374 | 0.027961 |
| 20 | 0.05 | 0.121577 | 0.013759 |

The error gets smaller as we use more steps. Forward Euler is a first-order method, so for small enough `h`, halving the step size approximately halves the error.

## What about stability?

Accuracy and stability are not exactly the same thing. A method can give reasonable results for a small step size but behave badly for a large one.

In this example, Euler's multiplier is `1 - 2h`. To make the numerical values decay instead of growing, we need

\[
|1-2h|<1 \quad \Longrightarrow \quad 0<h<1.
\]

For `h > 1`, the magnitude of the multiplier is greater than 1, so errors grow instead of dying out. This is a stability problem.

## Summary

For an ODE solver, it is useful to check both **accuracy** (difference from a known solution) and **stability** (whether the numerical solution behaves reasonably). Testing several step sizes is a simple way to understand the solver better.

This is a standalone Euler example to explain the ideas; it does not change or test the team's existing solver code.
