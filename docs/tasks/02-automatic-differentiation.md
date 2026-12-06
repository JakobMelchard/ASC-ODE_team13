# 02: Automatic Differentiation

[Back to the report](https://github.com/JakobMelchard/ASC-ODE_team13/blob/main/REPORT.md) · Section 18

## Summary

- `AutoDiff` now supports unary and binary `-`, `/`, mixed operations with plain numbers, and `cos`, `exp`, `log`.
- Legendre polynomials up to order 5 are evaluated with `AutoDiff`, which gives their derivatives too.
- The pendulum right-hand side is written once as a template. Its `AutoDiff` Jacobian is exact, and Crank-Nicolson uses it.

## Operators and functions

[`src/autodiff.hpp`](https://github.com/JakobMelchard/ASC-ODE_team13/blob/main/src/autodiff.hpp) adds the quotient rule

$$
\left(\frac{u}{v}\right)' = \frac{u' v - u v'}{v^2}
$$

and the chain rule for `cos`, `exp` and `log`. A plain number in a mixed operation is converted to an `AutoDiff` with derivative zero. `demo_autodiff` compares the derivatives of `exp(-x)/y + log(x) cos(y) - 2x` with central differences, and they agree to all printed digits. Because `cos` now exists for `AutoDiff`, the nested type `AutoDiff<1, AutoDiff<1>>` also gives `sin''(2) = -sin(2)`.

## Legendre polynomials

The recurrence

$$
P_0 = 1, \quad P_1 = x, \quad P_n = \frac{2n-1}{n} x P_{n-1} - \frac{n-1}{n} P_{n-2}
$$

is a template in `demos/legendre.cpp`. Calling it with `AutoDiff<1>` returns $P_n$ and $P_n'$ together. The derivatives at $x = \pm 1$ agree with the exact values $P_n'(\pm 1) = (\pm 1)^{n+1} n(n+1)/2$.

![Legendre polynomials and derivatives](../pictures/legendre.png)

## Pendulum

$\alpha'' = -\frac{g}{l}\sin\alpha$ becomes the first-order system $x = (\alpha, \alpha')$ with

$$
f(x) = \begin{pmatrix} x_1 \\ -\frac{g}{l}\sin x_0 \end{pmatrix}.
$$

`PendulumAD` in `demos/test_pendulum.cpp` implements $f$ once in `T_evaluate`. `evaluate` calls it with `double`, and `evaluateDeriv` calls it with `AutoDiff<2>`. The test is part of CTest. It checks the Jacobian against the exact one, with zero difference at $x = (1, 0.5)$. It then takes 1000 Crank-Nicolson steps of size $10^{-3}$. The relative energy change is $5 \cdot 10^{-9}$.

## Reproduce

After the build described in [CONTRIBUTING.md](https://github.com/JakobMelchard/ASC-ODE_team13/blob/main/CONTRIBUTING.md):

```sh
./build/local/demo_autodiff
./build/local/test_pendulum
./build/local/legendre
python3 scripts/plot_legendre.py
```
