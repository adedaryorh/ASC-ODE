# 20. Automatic step-size control

*Source: lecture notes, section 20. Notebook: section 20 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

Instead of one constant $\tau$ the program chooses the step itself: it computes two solutions of different order, takes their difference as an estimate of the local error and
accepts or rejects the step. All classes of this section (`src/adaptive.hpp`: `SolveODE_Adaptive`, the embedded stepper, the pair of steppers, the scaled error norm) are **our implementation** of the interface given in the lecture.

## 20.1 Error estimate and embedded Runge-Kutta methods

With the Bogacki-Shampine weights $b$ (order 3) and $\hat b$ (order 2) the same stages give two solutions; $\text{errest}=\|y_{n+1}-\hat y_{n+1}\|$.

| steps | 20 | 40 | 80 | 160 | observed order | theory |
|---|---|---|---|---|---|---|
| error of $b$ | $8.1\cdot10^{-3}$ | $1.0\cdot10^{-3}$ | $1.3\cdot10^{-4}$ | $1.6\cdot10^{-5}$ | 3.00 | 3 |
| error of $\hat b$ | $1.4\cdot10^{-2}$ | $3.3\cdot10^{-3}$ | $8.1\cdot10^{-4}$ | $2.0\cdot10^{-4}$ | 2.02 | 2 |

For one step the estimate agrees with the true error of $\hat y$ to 2 to 3 digits and divides by 8 when $\tau$ is halved. The true error of the solution we continue with is smaller by a factor 2.6 to 20, so the estimate is safe.

## 20.2 `SolveODE_Adaptive` and the effect of the tolerance

A step is accepted if $\text{errest}\le\tau\,\text{tol}$; it is rejected if the error is too large or if Newton's method throws (then $y$ is restored and the step halved). The step is never longer than the rest of the interval and its change is limited.

```cpp
catch (std::exception & e)              // Newton did not converge: smaller step, y is untouched
{
  stat.rejected++;
  stat.newtonFailed++;
  tau = 0.5 * h;
  ...
}
```

The lecture says the error at the end time should decrease proportionally to `tol`. **We measured:** error $\sim\text{tol}^{1.49}$, accepted steps $\sim\text{tol}^{-0.49}$, 0 to 4 rejected steps of 15 to 12 826.
The reason: the control keeps the estimate (error of the order-2 solution, $\sim\tau^3$) at $\tau\,\text{tol}$, so $\tau\approx\sqrt{\text{tol}}$, but we continue with the better order-3 value.

```{image} pictures/fig20_tolerance.png
:alt: error and number of steps against tolerance
:width: 85%
:align: center
```

### How the step size is chosen (decision chart)

The idea: where the solution changes slowly the steps may be large; where something sudden happens (for example the fast passage near the moon in 20.3 or the jumps of the Oregonator in 20.5) the error estimate becomes large, the step is rejected and the next step is much smaller. This is the loop of our `SolveODE_Adaptive` (`src/adaptive.hpp`):

```{mermaid}
flowchart TD
  A["start: time t, state y, trial step h"] --> B["do not step beyond the end: h = min(h, tend - t)"]
  B --> C["one step of size h with both methods: y_new and y_hat"]
  C --> D{"did Newton fail to converge?"}
  D -- yes --> E["reject: keep y, halve the step, h = h / 2"]
  D -- no --> F["errest = norm of the difference of the two solutions"]
  F --> G["factor = (0.5 * h * tol / errest)^(1/p), limited to 0.2 ... 5"]
  G --> H{"errest <= h * tol ?"}
  H -- yes --> I["accept: t = t + h, y = y_new, next step h * factor (larger if the error was small)"]
  H -- no --> J["reject: keep y, next step h * factor (smaller)"]
  E --> K{"h < 1e-14 ?"}
  J --> K
  K -- yes --> L["stop with error: time-step too small"]
  K -- no --> B
  I --> M{"t reached tend ?"}
  M -- no --> B
  M -- yes --> N["done"]
```

In words: the error of one step behaves like $h^{p+1}$, so to get an error of about $\tfrac12h_{\rm new}\,\text{tol}$ the step is multiplied by $(0.5\,h\,\text{tol}/\text{errest})^{1/p}$. The factor 0.5 is a safety margin so that the next step is not rejected again; the limits 0.2 and 5 prevent wild jumps.
A large error (a sudden change) gives a small factor and the step shrinks quickly, a small error lets it grow by at most a factor 5 per step. A failed Newton iteration does not need an error estimate: the step is simply halved.

## 20.3 The Arenstorf orbit

A satellite in the earth-moon system with $\mu=0.012277471$. With $\text{tol}=10^{-6}$ the orbit closes after one period. The step is smallest at the start and end ($6\cdot10^{-7}$, the start point is only 0.006 from the moon),
shows dips to about $7\cdot10^{-4}$ at the four earth passages and is about $5\cdot10^{-3}$ in between: a factor $10^4$.

```{image} pictures/fig20_arenstorf.png
:alt: Arenstorf orbit and step size over time
:width: 90%
:align: center
```

**The 1 km target:** adaptive with $\text{tol}=10^{-5}$ needs 10 261 steps (error 1.9 km), $5\cdot10^{-6}$ needs 14 513 steps (0.66 km); classical $RK_4$ with a constant step needs about $10^5$ steps (1.35 km at 100 000):
roughly **8 times more**, because the constant step must resolve the fast passages everywhere.

### A mission that goes wrong

*Source: our own addition (not in the lecture exercise); notebook cells after 20.3.*

The good orbit above needs exact data and a good step control. We change one thing at a time. The error is the distance of $x(T)$ from the start point; the moon is $384\,000$ km from the earth.

**1. A wrong start velocity.** We add $\Delta v$ to $x_2'(0)=-2.0015851\ldots$ and use the same accurate adaptive method ($\text{tol}=10^{-8}$). The method solves the equations of the wrong start correctly, so the error comes from the data only.

| $\Delta v$ | $0$ | $10^{-6}$ | $10^{-4}$ | $10^{-2}$ | $-10^{-2}$ |
|---|---|---|---|---|---|
| distance from the start | 0.03 km | 34 km | 3 392 km | 305 080 km | 225 480 km |

```{image} pictures/fig20_bad_velocity.png
:alt: Orbits for four start velocities
:width: 70%
:align: center
```

The curves for $\Delta v=0$ (black) and $10^{-4}$ (blue) lie on top of each other at this scale; the orbits for $\pm10^{-2}$ follow completely different paths. The orbit is **very sensitive** to its start data: a change in the sixth digit is already 34 km, and no numerical method can repair a wrong start. A real mission therefore needs a very exact start and corrections on the way.

**2. Right start, but a step that is too large.** Classical $RK_4$ with a constant step and 500, 2000 or 8000 steps for the whole orbit:

| steps | 500 | 2 000 | 8 000 |
|---|---|---|---|
| distance from the start | $9.3\cdot10^{6}$ km | 478 750 km | 34 195 km |

```{image} pictures/fig20_bad_steps.png
:alt: RK4 orbits with too few steps
:width: 70%
:align: center
```

The constant step is too large exactly where the satellite passes the moon quickly, so the path leaves the true orbit there. With 500 steps it flies out of the picture. The adaptive method puts its small steps only at these passages and needs about $10^4$ steps for 1 km.

The computed trajectory is only as good as **the data and the step control**: the error estimate of 20.1 protects against the second problem, nothing protects against the first.

## 20.4 A pair of two time-steppers (for implicit methods)

`EmbeddedTimeStepper` combines two independent steppers, $\text{errest}=\|y_2-y_1\|$, with the handling of non-converging Newton iterations. Test: the stiff RC circuit ($R=100$, $C=10^{-6}$, up to $t=0.1$), accepted steps:

| tol | explicit Bogacki-Shampine | implicit Euler + Radau 2 (lecture) | Radau 2 + Radau 3 |
|---|---|---|---|
| $10^{-2}$ | 2 796 | 1 625 089 | 734 |
| $10^{-3}$ | 6 292 | not run | 1 824 |
| $10^{-4}$ | 15 634 | not run | 4 175 |
| $10^{-5}$ | 43 015 | not run | 9 242 |

The lecture's pair is very expensive here: the estimate is the error of implicit Euler (order 1), which is large. For $\text{tol}\le10^{-4}$ it stops with "time-step too small" (see 20.5 for the cause).

**Newton failure test.** On $y'=-y^2$, $y(0)=1$ (exact $1/(1+t)$) up to $t=10$ with implicit Euler + Crank-Nicolson, tol 0.05 and a huge first step $\tau=100$ (`demos/test_newton_fail.cpp`), Newton fails 3 times; each time the step is halved and $y$ restored, and the run still reaches $t=10$ (22 accepted, 5 rejected steps, error $5.5\cdot10^{-3}$). With first step 1 or 0.1 there is no failure and the error has the same size. (The idea of this test is from another team's page; the program is ours.)

## 20.5 The Oregonator (stiff chemical reaction)

The Belousov-Zhabotinsky reaction on $[0,300]$: concentrations differ by 10 orders of magnitude, so we use the scaled norm $\big(\frac1d\sum((y_{2,k}-y_{1,k})/(\text{atol}+\text{rtol}|y_k|))^2\big)^{1/2}$ (`setScaledNorm`, $\text{atol}=10^{-12}$).
$c_2,c_3,c_5$ oscillate with a period of about 58 (jumps at $t\approx49,107,166,225,284$); the step is up to 0.9 in the slow phases and about $10^{-5}$ at every jump.

```{image} pictures/fig20_oregonator.png
:alt: Oregonator concentrations and step size
:width: 90%
:align: center
```

| method | rtol | accepted | rejected | seconds |
|---|---|---|---|---|
| explicit Bogacki-Shampine | $10^{-4}$ | 11 396 565 | 7 003 409 | 38.3 |
| Radau 2 + Radau 3 | $10^{-4}$ | 5 704 | 99 | 1.5 |
| Radau 2 + Radau 3 | $10^{-6}$ | 13 591 | 353 | 3.4 |

About **2000 times fewer** steps for the implicit pair: the explicit step is limited by stability ($\tau\lesssim6\cdot10^{-6}$), not by accuracy.

### Finding: Newton's absolute tolerance breaks the lecture's pair

The lecturer's `NewtonSolver` stops when the correction is below $10^{-10}$. For small steps implicit Euler then returns the old value:

| $\tau$ | $10^{-5}$ | $10^{-6}$ | $10^{-7}$ | $10^{-8}$ |
|---|---|---|---|---|
| Euler moved the solution by | $1.0\cdot10^{-9}$ | $1.0\cdot10^{-10}$ | $0$ | $0$ |

For $\tau\le10^{-7}$ implicit Euler is a no-operation, so $\text{errest}$ is proportional to $\tau$ (not $\tau^2$) and $\text{errest}\le\tau\,\text{tol}$ can never be reached: the step shrinks until our guard stops it. A tighter Newton tolerance would fix it, but that is a change in the lecturer's file;
we used the pair Radau 2 + Radau 3 instead.
