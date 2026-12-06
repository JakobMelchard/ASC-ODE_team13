# 04: Adaptive Step-Size Control

[Back to the report](https://github.com/JakobMelchard/ASC-ODE_team13/blob/main/REPORT.md) · Section 20

## Summary

- `src/adaptive.hpp` provides `EmbeddedTimeStepper`, `TwoMethodStepper` and `SolveODE_Adaptive`.
- `EmbeddedExplicitRungeKutta` shares the stages of the Bogacki-Shampine 3(2) pair for the error estimate.
- Measured orders: `b` 3.03, `bhat` 2.07.
- The end-time error follows the tolerance with exponent 1.03.
- Arenstorf: 8234 adaptive steps give a position error of 0.096 km at the final time; constant-step RK4 needs 128000 steps for 0.514 km.
- Oregonator on $[0, 300]$: 12.6 million explicit steps against 65648 implicit steps, with the scaled error norm.

All checks are in `demos/test_adaptive.cpp`, which is part of CTest.

## Adaptive loop

`SolveODE_Adaptive` advances $y' = f(y)$ and controls the step size by the scaled error

$$
\text{errest} = \left( \frac{1}{d} \sum_{k=1}^{d}
\left( \frac{y_{2,k} - y_{1,k}}{\text{atol} + \text{rtol}\, |y_k|} \right)^2 \right)^{1/2}.
$$

A step is accepted when `errest <= 1`. The next step is

$$
\tau_{\text{new}} = \tau \, \min\left(5, \max\left(0.2,\; 0.9 \, \text{errest}^{-1/(p+1)}\right)\right),
$$

with $p$ the order of the lower-order solution. Rejected steps restore `y`, and a Newton failure in an implicit method also halves the step. The loop does not step beyond `tend` and counts accepted and rejected steps.

The interface returns one `double`, so the scaled norm and the tolerances live in `EmbeddedTimeStepper`. `SolveODE_Adaptive` has an overload with one tolerance for both `atol` and `rtol`, and one with separate values.

## Embedded pairs

`EmbeddedExplicitRungeKutta` computes the stages once and forms both solutions:

$$
y_{n+1} = y_n + \tau \sum_j b_j k^j, \qquad
\hat y_{n+1} = y_n + \tau \sum_j \hat b_j k^j.
$$

The Bogacki-Shampine pair has orders 3 and 2, so $p = 2$ and the error is $O(\tau^3)$:

| Method | Stages | Expected order | Measured order |
|---|---|---|---|
| Bogacki-Shampine, `b` | 4 | 3 | 3.03 |
| Bogacki-Shampine, `bhat` | 4 | 2 | 2.07 |

`TwoMethodStepper` combines two independent time-steppers. The stiff Oregonator uses implicit Euler for the error estimate and the two-stage Radau IIA method for the accepted solution. The pair is order 1, because the estimate is the implicit Euler error.

## Tolerance test

For $y' = -y$ on $[0, 1]$ the end-time error decreases with the tolerance:

| `tol` | Error | Accepted | Rejected |
|---|---|---|---|
| $10^{-3}$ | $1.80 \cdot 10^{-3}$ | 4 | 0 |
| $10^{-4}$ | $1.39 \cdot 10^{-4}$ | 6 | 0 |
| $10^{-5}$ | $1.54 \cdot 10^{-5}$ | 11 | 0 |
| $10^{-6}$ | $1.48 \cdot 10^{-6}$ | 23 | 1 |

The fitted exponent is 1.03, so the error is proportional to the tolerance.

## Arenstorf orbit

The orbit is integrated over one period $T = 17.0652166$ with `atol = rtol = 1e-9`. The adaptive method needs 8234 accepted and 5 rejected steps. The position error at $T$ is $2.49 \cdot 10^{-7}$, or 0.096 km, below the required 1 km.

The state error is $4.09 \cdot 10^{-5}$ because the tabulated period is rounded; at $T$ the position is close to the initial point but the velocity is not. The 1 km requirement refers to the position.

Constant-step RK4 reaches 0.514 km at the final time with 128000 steps. The adaptive method reaches a smaller position error with about 16 times fewer steps.

![Arenstorf orbit](../pictures/arenstorf_orbit.png)

![Arenstorf time step](../pictures/arenstorf_tau.png)

## Oregonator

The stiff reaction model is integrated on $[0, 300]$ with `atol = 1e-12` and `rtol = 1e-6`, so the concentrations down to $10^{-10}$ are resolved. The explicit Bogacki-Shampine pair needs 12640439 accepted and 244 rejected steps. The implicit pair needs 65648 accepted and 503 rejected steps, about 190 times fewer.

![Oregonator concentrations](../pictures/oregonator.png)

![Oregonator time step](../pictures/oregonator_tau.png)

The explicit step grows to about $10^{-2}$ in the smooth phases and drops to $10^{-5}$ at the spikes, where the fast reaction sets the stability limit. The implicit pair keeps steps near $10^{-2}$ and also drops at the spikes, where Newton's method needs smaller steps.

## Reproduce

After the build described in [CONTRIBUTING.md](https://github.com/JakobMelchard/ASC-ODE_team13/blob/main/CONTRIBUTING.md):

```sh
./build/local/test_adaptive
python3 scripts/plot_adaptive.py
```

The test writes `output_arenstorf.csv`, `output_oregonator_explicit.csv` and `output_oregonator_implicit.csv` to the repository root. The plot script writes the four figures above to `docs/pictures/`.
