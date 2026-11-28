# Crank-Nicolson - simple accuracy example

I added this small example to show how the accuracy of the Crank-Nicolson method changes when we use smaller time steps.

## Example

We solve the following ODE:

\[
y'(t)=-y(t), \qquad y(0)=1
\]

for \(0 \leq t \leq 1\). The exact solution is:

\[
y(t)=e^{-t}
\]

So at \(t=1\), the exact value is \(e^{-1}\approx 0.367879\).

For this example, the Crank-Nicolson update becomes:

\[
y_{n+1}=y_n\frac{1-h/2}{1+h/2}
\]

where \(h=1/N\) and \(N\) is the number of steps.

## Python example

This is a simple standalone calculation, not a test of the project's solver yet.

```python
import math

for N in [10, 20, 40, 80]:
    h = 1 / N
    y = 1.0

    for i in range(N):
        y = y * (1 - h / 2) / (1 + h / 2)

    error = abs(y - math.exp(-1))
    print(f"N = {N:2d}, error = {error:.6e}")
```

## Results

| Steps (N) | Absolute error at t = 1 |
| ---: | ---: |
| 10 | 3.068988e-4 |
| 20 | 7.666231e-5 |
| 40 | 1.916168e-5 |
| 80 | 4.790178e-6 |

When we double the number of steps, the error is roughly divided by 4. This is what we expect because Crank-Nicolson is a second-order method.

We can use the same ODE in the team solver later and compare the results with this example.
