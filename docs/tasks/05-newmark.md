# Mechanical systems and Newmark

## Distance constraints and the Jacobian

Each link between endpoints with displacement $d=q_i-q_j$ enforces
$c(q)=(d^Td-ell^2)/2=0$. The unknown is $(q,\lambda)$, with one multiplier per
link. Physical rows include the acceleration $M^{-1}G^T\lambda$, where
$G=\partial c/\partial q$. Algebraic rows contain $c(q)$. The mass projector
keeps the physical rows. The initial positions satisfy $c=0$ and the initial
velocities satisfy $Gv=0$. The multipliers are initialized from $\ddot c=0$,
which yields a linear system with matrix $GM^{-1}G^T$ for independent constraints.

For a spring of stiffness $k$ at distance $r=\lVert d\rVert$, the derivative
of $k(1-\ell/r)d$ with respect to $d$ is
$k[(1-\ell/r)I+(\ell/r^3)dd^T]$. Endpoint signs determine the four blocks.
Fixed endpoints contribute no rows or columns, and each dynamic force row is divided by
its own mass. The constraint derivative includes the force derivative with
respect to $\lambda$ and the derivative of $G^T\lambda$ with respect to $q$.

The maximum entrywise difference from central differences at step $10^{-5}$
was $1.45\times10^{-10}$. The check used unequal masses, stretched and
compressed springs, and nonzero multipliers on both a fixed-to-moving and a
moving-to-moving link. A second check integrated a circular orbit with known
multiplier and verified both generalized-$\alpha$ settings.

## Pendulum energy over 1,000 periods

For $g=9.81\,\mathrm{m/s^2}$ and a unit-length pendulum released at $0.8$ radians,
the initial nonlinear period is $2.089381132\,\mathrm{s}$. All four methods
use 200 steps per period. Energy is normalized by its initial value.

| Method | Final $E/E_0$ | Largest sampled $\lvert E/E_0-1\rvert$ |
| --- | ---: | ---: |
| Explicit Euler | 350.323 | 350.121 |
| Implicit Euler | $1.50\times10^{-17}$ | 1.000 |
| Crank–Nicolson | 0.999999 | $2.71\times10^{-5}$ |
| Störmer–Verlet | 0.999989 | $2.53\times10^{-4}$ |

Explicit Euler injects enough energy for the bob to rotate, and implicit Euler
damps it to equilibrium. Crank–Nicolson and Störmer–Verlet both show small
oscillatory energy errors on this nonlinear problem. The figure zooms in
on the first 40 periods for implicit Euler to show the decay. For
Crank–Nicolson and Störmer–Verlet, it shows the peak sampled absolute error
in each 10-period window and the signed error over the first two periods.

![Pendulum energy growth and decay for Euler, with long-time peak errors and an early-time view of Crank–Nicolson and Störmer–Verlet](../pictures/mechanics_energy.png)

## Cartesian pendulum as a DAE

Using the same initial conditions with a one-meter rigid link, the plotted
runs use 100 steps per period over three periods. With $\rho^\infty=1$, the
maximum $\lvert c\rvert$ was $3.21\times10^{-13}\,\mathrm{m^2}$, while
$\lambda$ ranged from $-207.22$ to $187.30\,\mathrm{N/m}$ and alternated rapidly
between steps. An attempted 20-period run at the same step size eventually
failed the Newton convergence check. With $\rho^\infty=0.8$, the maximum
$\lvert c\rvert$ was $4.34\times10^{-12}\,\mathrm{m^2}$ and $\lambda$ stayed
between $-15.77$ and $-6.82\,\mathrm{N/m}$. The multiplier plot shows the effect
of damping even though both runs maintained the link length.

![Cartesian pendulum constraint residual and multiplier for generalized alpha with and without high-frequency damping](../pictures/mechanics_constraints.png)

## Verlet stability limit

For eight unit masses with fixed ends and unit-direction springs of
stiffness $k=100$ and zero rest length, the linear stiffness matrix has
diagonal entries $2k$ and off-diagonal entries $-k$. Its largest modal
frequency is $\omega_{\max}=2\sqrt{k}\sin(8\pi/18)$. Verlet's strictly stable
steps satisfy $\Delta t < 2/\omega_{\max}=0.1015426612\,\mathrm{s}$.
Starting in the highest mode, bisection over runs of 400 steps brackets
the threshold between $0.1015426540$ and $0.1015426636\,\mathrm{s}$ using a
1% limit on modal amplitude growth.

## Mechanical structures

| Setup | Result |
| --- | --- |
| Double pendulum with springs | Maximum change in link length of $0.3133\,\mathrm{m}$. |
| Double pendulum with rigid links | Maximum length error of $5.30\times10^{-12}\,\mathrm{m}$. |
| Four-link rigid chain | Maximum length error of $2.85\times10^{-12}\,\mathrm{m}$. |
| Triangulated crane with axial springs | Tip height oscillated between $0.428$ and $1.001\,\mathrm{m}$ after gravity was applied. |
| Three-mass spinning top with a fixed tip | Maximum $\lvert c\rvert$ of $2.40\times10^{-12}\,\mathrm{m^2}$. Vertical angular momentum went from $24$ to $23.99996\,\mathrm{kg\,m^2/s}$ in five seconds. |

## Reproduce

Run from the repository root with the dependencies in [Contributing](../../CONTRIBUTING.md)
and matplotlib installed.

```sh
cmake -S . -B build/local -DCMAKE_BUILD_TYPE=Release
cmake --build build/local --parallel
ctest --test-dir build/local --output-on-failure
./build/local/mechsystem/test_mass_spring
./build/local/mechsystem/mechanics_experiments
python3 scripts/plot_mechanics.py
```

CTest runs the C++ checks and the Python binding example. For the interactive
3D notebook, install `pythreejs` and put the absolute path to
`build/local/mechsystem` on the notebook kernel's `PYTHONPATH`.

[IntroSC section 21](https://jschoeberl.github.io/IntroSC/ODEs/mechanical.html)
