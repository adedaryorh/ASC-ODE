# Experiment: Long-time behaviour of the higher-order methods (amplitude and phase)

*Author: Dominik Josic*

## Question
In sections 19 and 21 of our docs we measured the **orders** of RK4,
Gauss-Legendre, Radau IIA and Störmer-Verlet. But for a long simulation of an
oscillation the order alone is not the whole story. Two questions:

1. Does the method keep the **amplitude** (radius in the phase plane), or does it
   damp it / blow it up?
2. How large is the **phase error** after many periods?

## Setup
- Mass-spring system with m = k = 1, y(0) = (1, 0), exact solution
  (cos t, −sin t), radius 1 for all times.
- **100 periods** with 8, 16, 32, 64 and 128 steps per period.
- Methods: classical **RK4** (explicit, order 4), **Gauss-Legendre s=2** (implicit,
  order 4), **Radau IIA s=2** (implicit, order 3), **Störmer-Verlet**
  (velocity Verlet, order 2).
- For the Runge-Kutta methods the stage equations are linear here, so they are
  solved exactly with one linear system per step (same Butcher tableaus as in
  section 19).
- We record the largest deviation of the radius from 1 during the whole run and
  the phase error after 100 periods (negative = lags behind, positive = runs ahead).
- Script: `higher_order_longtime_experiment.py` (same folder).

## Result

![Amplitude and phase error of the higher-order methods](higher_order_longtime.png)

Radius at the end of 100 periods:

| steps per period | RK4 | Gauss-Legendre s=2 | Radau IIA s=2 | Störmer-Verlet |
|---|---|---|---|---|
| 8   | 0.300    | 1.000000 | 0.020 | 0.921 |
| 16  | 0.961    | 1.000000 | 0.595 | 0.987 |
| 32  | 0.9987   | 1.000000 | 0.936 | 0.9965 |
| 64  | 0.99996  | 1.000000 | 0.992 | 0.99992 |
| 128 | 0.999999 | 1.000000 | 0.999 | 0.999999 |

Phase error after 100 periods (rad):

| steps per period | RK4 | Gauss-Legendre s=2 | Radau IIA s=2 | Störmer-Verlet |
|---|---|---|---|---|
| 16  | −1.2·10⁻¹ | −2.1·10⁻² | −5.5·10⁻² | +4.1 |
| 32  | −7.7·10⁻³ | −1.3·10⁻³ | −3.5·10⁻³ | +1.0 |
| 64  | −4.8·10⁻⁴ | −8.1·10⁻⁵ | −2.2·10⁻⁴ | +0.25 |
| 128 | −3.0·10⁻⁵ | −5.1·10⁻⁶ | −1.4·10⁻⁵ | +0.063 |

## Observations
- **Gauss-Legendre keeps the radius exactly** (deviation below 10⁻¹², only
  round-off), for every step size. It is the only method here with this property,
  like Crank-Nicolson (which is Gauss-Legendre with s=1).
- **RK4 slowly damps** the oscillation. With 8 steps per period only 30 % of the
  amplitude is left after 100 periods. The damping disappears very fast when τ
  gets smaller (about τ⁵ for the whole run).
- **Radau IIA damps strongly**: with 16 steps per period the amplitude drops to
  0.6. This is the price for its strong stability (good for stiff problems,
  section 20), but bad for long oscillations.
- **Störmer-Verlet does not damp and does not blow up**: the radius only
  oscillates a little around 1 and comes back (bounded error, no drift), although
  it is only of order 2.
- **Phase error:** RK4, Gauss-Legendre and Radau IIA all lag behind and their
  phase error decreases by a factor 16 when τ is halved (order τ⁴).
  Gauss-Legendre has the smallest phase error. Störmer-Verlet runs **ahead**,
  and its phase error is only of order τ²: after 100 periods with 16 steps per
  period it is already 4 rad ahead.

## Explanation with the stability function
For y' = λy one step multiplies the solution by R(z); for the oscillator z = iτ.
|R(iτ)| decides the amplitude, arg R(iτ) the rotation per step.

- **Gauss-Legendre** (and Crank-Nicolson): |R(iy)| = 1 for all real y, so no
  damping and no growth.
- **RK4**: R(z) = 1 + z + z²/2 + z³/6 + z⁴/24, |R(iτ)|² = 1 − τ⁶/72 + τ⁸/576 < 1
  for small τ, so a tiny damping per step.
- **Radau IIA**: |R(iτ)| < 1 (L-stable method, it damps everything that
  oscillates), damping per step of order τ⁴, over the whole run of order τ³.
- **Störmer-Verlet**: the step matrix has determinant 1 and rotation angle
  arccos(1 − τ²/2) ≈ τ + τ³/24 per step. Determinant 1 means the area in the phase
  plane is kept (symplectic), so the solution stays on a slightly deformed closed
  curve. The phase runs ahead by about T·τ²/24.

## Conclusion
- For long simulations of undamped oscillations, **Gauss-Legendre** (and
  Crank-Nicolson) are the best choice: no amplitude error and the smallest phase
  error.
- **Störmer-Verlet** is cheap (explicit) and keeps the energy bounded, but has a
  large phase error, so small time-steps are needed if the timing of the motion
  matters.
- **RK4** is accurate for short times, but damps slowly over long times.
- **Radau IIA** should not be used for long oscillations: its damping is good for
  stiff problems, but here it destroys the motion.
