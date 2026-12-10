# 21.1-21.2 Newmark and Störmer-Verlet

*Source: lecture notes, section 21. Notebook: section 21.1 and 21.2 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

A mechanical system of point masses has the equation $m_i\ddot x_i=F_i(x)$ and the energy $E=\sum\frac12m_i|\dot x_i|^2+U(x)$, which is constant along a solution.
For long simulations a method should keep it. Section 21 uses the energy as the check.

## 21.1 Newmark

The lecturer's `SolveODE_Newmark` (`mechsystem/Newmark.hpp`) takes the acceleration as the unknown and solves the Newmark equations with Newton's method. Our test program `demos/test_newmark.cpp` only sets up the oscillator $\ddot x=-x$.

- **Order:** errors $5.1\cdot10^{-2}$, $1.3\cdot10^{-2}$, $3.2\cdot10^{-3}$, $8.1\cdot10^{-4}$ for 20 to 160 steps: observed order 2.
- **Newmark is Crank-Nicolson:** it agrees with our `CrankNicolson` of section 17.4 up to round-off ($10^{-16}$).
- **Energy over 100 periods** (20 steps per period): Newmark gives 0.500000 (exact 0.5). Explicit Euler multiplies the energy by $1+\tau^2$ in every step (about $10^{81}$ times too large),
  implicit Euler loses it (about $10^{-20}$, the plateau is Newton's absolute tolerance again).

```{image} pictures/fig21_newmark_energy.png
:alt: energy of the oscillator over 100 periods
:width: 85%
:align: center
```

## 21.2 The pendulum over a long time, Störmer-Verlet

Störmer-Verlet is an explicit method for $\ddot x=a(x)$ with one force evaluation per step. We wrote it in `src/verlet.hpp` (velocity form, one step uses the force at both ends).

- **Order:** errors $1.5\cdot10^{-1}$, $3.9\cdot10^{-2}$, $9.9\cdot10^{-3}$, $2.5\cdot10^{-3}$: observed order 2.
- **1000 periods** of the pendulum from 1 rad (20 000 steps): explicit Euler ends with energy 447.6 (start 4.51, largest error 470), implicit Euler has lost all energy (largest error 4.51),
  Crank-Nicolson and Störmer-Verlet keep the energy error in a band that oscillates but does not grow.

```{image} pictures/fig21_pendulum_1000_periods.png
:alt: energy error of four methods over 1000 periods
:width: 90%
:align: center
```
