# 03: Runge-Kutta Methods

[Back to the report](https://github.com/JakobMelchard/ASC-ODE_team13/blob/main/REPORT.md) · Section 19

## Summary

- The `RungeKutta` branch from upstream is merged. It provides `ImplicitRungeKutta`, `computeABfromC`, `GaussLegendre` and `GaussRadau`.
- `ExplicitRungeKutta` takes any strictly lower triangular Butcher tableau and has the same constructor as `ImplicitRungeKutta`.
- Measured orders: RK2 2, RK4 4, Gauss-Legendre $2s$ and Radau IIA $2s-1$ for $s = 1, 2, 3$.
- `computeABfromC` reproduces the tabulated tableaus, and Newton's method with `AutoDiff` reproduces the Gauss points.

All checks are in `demos/test_rk.cpp`, which is part of CTest.

## Explicit Runge-Kutta

`ExplicitRungeKutta` in [`src/timestepper.hpp`](https://github.com/JakobMelchard/ASC-ODE_team13/blob/main/src/timestepper.hpp) computes the stages one after the other,

$$
k_j = f\Big(y_n + \tau \sum_{l<j} a_{jl} k_l\Big), \qquad y_{n+1} = y_n + \tau \sum_j b_j k_j,
$$

so it needs no Newton solver. Its constructor `(rhs, a, b, c)` matches `ImplicitRungeKutta`, so the two can be exchanged.

## Butcher tableaus from the nodes

`computeABfromC` applied to the nodes of Gauss-Legendre 2 and 3 and Radau IIA 2 and 3 returns the tabulated $A$ and $b$. The largest difference is $2.2 \cdot 10^{-16}$.

## Gauss points with AutoDiff

The Gauss points are the roots of $P_s$. Newton's method starts from $x_j = \cos\big(\pi (j + 3/4)/(s + 1/2)\big)$, and `LegendrePolynomials` from task 02, called with `AutoDiff<1>`, gives $P_s$ and $P_s'$ together. Mapped to $[0, 1]$, the points agree with `GaussLegendre` for $s \le 8$ up to a difference of at most $10^{-16}$.

## Convergence

Test problem: $y'' = -y$ with $y(0) = 1$, $y'(0) = 0$, solved as a first-order system on $[0, 10]$ with 10 to 40960 steps. The error is the largest deviation from $(\cos 10, -\sin 10)$. The order comes from the first refinement with error below $10^{-3}$.

| Method | Stages | Expected order | Measured order |
|---|---|---|---|
| RK2 (explicit) | 2 | 2 | 2.01 |
| RK4 (explicit) | 4 | 4 | 4.08 |
| Gauss-Legendre | 1 | 2 | 2.00 |
| Gauss-Legendre | 2 | 4 | 3.94 |
| Gauss-Legendre | 3 | 6 | 5.96 |
| Radau IIA | 1 | 1 | 1.00 |
| Radau IIA | 2 | 3 | 2.96 |
| Radau IIA | 3 | 5 | 4.84 |

![Runge-Kutta convergence](../pictures/rk_order.png)

For a given order, Gauss-Legendre needs fewer stages than an explicit method, and it gives a smaller error. RK4 and Gauss-Legendre 2 both have order 4, but the 2-stage Gauss method has a smaller error. Radau IIA damps the oscillation: with $s = 1$ (implicit Euler) the error stays near 1 for large steps, while Gauss-Legendre preserves the energy of this problem exactly.

For very small time-steps the error stops decreasing at about $10^{-15}$, the rounding error of double precision. Beyond that point it grows slowly with the number of steps, because every step adds a rounding error. Gauss-Legendre 3 reaches this limit already at $\tau \approx 10^{-2}$.

## Reproduce

After the build described in [CONTRIBUTING.md](https://github.com/JakobMelchard/ASC-ODE_team13/blob/main/CONTRIBUTING.md):

```sh
./build/local/test_rk
python3 scripts/plot_rk.py
```
