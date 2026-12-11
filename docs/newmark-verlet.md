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

### The same pendulum with friction

*Source: our own addition (not in the lecture exercise); notebook cells after 21.2.*

A real pendulum has friction, and then the energy must **fall**. We add $-c\,\dot\alpha$ to the acceleration, $\ddot\alpha=-\frac gl\sin\alpha-c\,\dot\alpha$ with $c=0.1$, and run the four methods with $\tau=0.02$ up to $t=40$ (about 19 periods). Now we know what the right answer looks like: $\dot E=-c\,\dot\alpha^2\le0$, and on average $E$ falls like $E_0e^{-ct}$ (the yellow band in the right plot, hidden below the reference). The friction is part of the right-hand side, so the same code and AutoDiff Jacobian work (the Jacobian gets the extra entry $-c$).

```{image} pictures/fig21_pendulum_friction.png
:alt: pendulum with friction, angle and energy for four methods
:width: 95%
:align: center
```

| energy at $t=40$ (start 4.51) | reference | explicit Euler | implicit Euler | Crank-Nicolson | Störmer-Verlet |
|---|---|---|---|---|---|
| $E(40)$ | $8.65\cdot10^{-2}$ | $15.6$ | $3.7\cdot10^{-5}$ | $8.69\cdot10^{-2}$ | $8.63\cdot10^{-2}$ |

- **Explicit Euler** adds more energy per step than the friction removes: the damped pendulum swings *higher and higher* (the sign is wrong, not only the size).
- **Implicit Euler** has a friction of its own (numerical damping) on top of the real one: the energy is about 2300 times too low, the pendulum stops much too early.
- **Crank-Nicolson and Störmer-Verlet** follow the reference: they add no energy and take none away, so the only friction in the result is the physical one.
- A method with numerical damping cannot tell the real friction from its own. For a system *without* friction it gives the wrong answer (above), for a damped one it can look right by luck. The energy-conserving methods are the safe choice in both cases.
- In our Störmer-Verlet the friction term uses the half-step velocity, so it is only a good approximation for small $c\tau$ (here $c\tau=0.002$, agreement with Crank-Nicolson to 0.6 % in the energy).
