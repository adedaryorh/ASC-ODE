# Experiment: Phase error of the time-stepping methods (mass-spring system)

*Author: Dominik Josic*

## Question
Our docs (sections 16.4 and 17, and the chapter 17 graph comparisons) show that
Crank-Nicolson keeps the amplitude exactly, while explicit Euler spirals out and
implicit Euler spirals in. They mention a phase lag of Crank-Nicolson only as a
single value. Is Crank-Nicolson then exact? A second kind of error is
possible: the numerical oscillation can run **too fast or too slow**
(phase error). How large is this error for the four methods, and how does it
depend on the time-step τ?

## Setup
- Mass-spring system with m = k = 1, y(0) = (1, 0). Exact solution: rotation
  in the phase plane with angle τ per time-step (period 2π).
- 10 periods (T = 20π) with 16, 32, 64, 128 and 256 steps per period.
- In every step we measure the rotation angle of the numerical solution in the
  phase plane and sum it up. Phase error = numerical angle − exact angle.
  Negative means the numerical oscillation lags behind, positive means it runs ahead.
- Script: `phase_error_experiment.py` (same folder).

## Result

![Phase error over time-step](phase_error.png)

Phase error after 10 periods (in rad):

| steps per period | Explicit Euler | Improved Euler | Implicit Euler | Crank-Nicolson |
|---|---|---|---|---|
| 16  | −2.960 | +1.536 | −2.960 | −0.789 |
| 32  | −0.789 | +0.399 | −0.789 | −0.201 |
| 64  | −0.201 | +0.101 | −0.201 | −0.050 |
| 128 | −0.050 | +0.025 | −0.050 | −0.013 |
| 256 | −0.013 | +0.006 | −0.013 | −0.003 |

## Observations
- **Crank-Nicolson is not exact:** although the amplitude is perfect, the
  oscillation lags behind. With 16 steps per period it is 0.79 rad (≈ 45°)
  behind after 10 periods.
- Explicit and implicit Euler have **exactly the same** phase error (they lag
  behind). They only differ in the amplitude (one grows, one decays).
- Improved Euler is the only method that **runs ahead** (positive phase error).
- For all four methods the phase error goes down by a factor 4 when τ is halved:
  the phase error is of **order τ²**, also for the first-order Euler methods.
  So the first-order error of the Euler methods comes from the amplitude, not
  from the phase.
- Crank-Nicolson has the smallest phase error: 4 times smaller than the Euler
  methods and 2 times smaller than improved Euler.

## Explanation with the stability function
One step multiplies the solution by R(iτ). Its absolute value changes the
amplitude (sections 16.4 and 17 of our docs), its **argument** is the rotation angle per
step. The exact rotation per step is τ.

| method | rotation per step arg R(iτ) | error per step (Taylor) |
|---|---|---|
| Explicit Euler | arctan(τ) | −τ³/3 |
| Implicit Euler | arctan(τ) | −τ³/3 |
| Improved Euler | arctan(τ / (1 − τ²/2)) | +τ³/6 |
| Crank-Nicolson | 2·arctan(τ/2) | −τ³/12 |

With N = T/τ steps the total phase error is about T·τ²/3, T·τ²/6 and T·τ²/12.
This explains the order 2 and the ratios 4 : 2 : 1 between the methods. The
values predicted from arg R(iτ) agree with the measured values to all printed
digits.

## Conclusion
Energy conservation alone does not make a method exact. For long simulations of
oscillations, Crank-Nicolson keeps the amplitude perfectly, but the phase error
still grows linearly in time (∝ T·τ²). To simulate many periods accurately, the
time-step must be small enough to resolve the oscillation, or a higher-order
method (e.g. Runge-Kutta, section 19) has to be used.
