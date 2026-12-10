# 17. Implementing time-stepping methods

*Source: lecture notes, section 17. Notebook: section 17 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

The lecture implements the methods of section 16 in the C++ library in three layers: **functions** (`NonlinearFunction` with evaluation and Jacobian,
built from blocks such as identity, constant and sum), **time-steppers** (`TimeStepper` with `doStep(tau, y)`: `ExplicitEuler`, `ImplicitEuler`) and
**Newton's method** (`NewtonSolver`, tolerance $10^{-10}$, at most 10 iterations, it throws if it does not converge). All experiments below use the
mass-spring oscillator $y''=-y$ ($m=k=1$) as the first order system $(y_0,y_1)=(y,y')$ with the exact solution $(\cos t,-\sin t)$ on the unit circle.

## 17.1 Explicit Euler for the mass-spring system

One step moves the point along the tangent of the circle, so the radius grows by $\sqrt{1+\tau^2}$ per step: after $N$ steps $(1+\tau^2)^{N/2}$.
With 100 steps for two periods the radius is **2.19**, with 25 steps 16.7; the measurement agrees with the formula in every case.
Each extra digit of accuracy costs ten times more steps: about 830, 7 900 and 79 000 steps for a radius error of 10 %, 1 % and 0.1 % after two periods.
For 50 periods ($\tau\approx0.126$) the radius is $3.2\cdot10^{8}$, and it becomes infinite at step 90 603 (the formula predicts 90 602).

```{image} pictures/fig17_explicit_euler_long.png
:alt: explicit Euler over 50 periods
:width: 90%
:align: center
```

## 17.2 Implicit Euler for the mass-spring system

The lecturer's `ImplicitEuler` builds the equation $y-y_{\rm old}-\tau f(y)=0$ from the function blocks and solves it with `NewtonSolver`:

```cpp
auto ynew = std::make_shared<IdentityFunction>(rhs->dimX());
m_equ = ynew - m_yold - m_tau * m_rhs;
// ...
void doStep(double tau, VectorView<double> y) override
{
  m_yold->set(y);
  m_tau->set(tau);
  NewtonSolver(m_equ, y);
}
```

The radius shrinks by the reciprocal factor: **0.457** after two periods (100 steps), $0.02$ after 10 periods and $3\cdot10^{-9}$ after 50 periods:
the numerical solution has practically stopped moving. It stays bounded for every step size, but stability is not accuracy.

## 17.3 Improved Euler (our implementation)

The lecture asks to implement $\tilde y=y_n+\frac\tau2f(y_n)$, $y_{n+1}=y_n+\tau f(\tilde y)$. This class is not in the lecturer's code; we added it to `src/timestepper.hpp`:

```cpp
void doStep(double tau, VectorView<double> y) override
{
  this->m_rhs->evaluate(y, m_vecf);
  m_ytilde = y;
  m_ytilde += 0.5 * tau * m_vecf;
  this->m_rhs->evaluate(m_ytilde, m_vecf);
  y += tau * m_vecf;
}
```

Its stability function is $g(z)=1+z+z^2/2$, so the radius factor is $\sqrt{1+\tau^4/4}$: **1.0031** after two periods (100 steps), exactly as measured.
It has order 2, and the same stability limit $z\ge-2$ as explicit Euler.

## 17.4 Crank-Nicolson (our implementation)

The new idea compared with `ImplicitEuler`: $f(y_n)$ does not depend on the unknown, so it is a `ConstantFunction` in the Newton equation
$y-y_n-\frac\tau2(f(y_n)+f(y))=0$:

```cpp
m_equ = ynew - m_yold - m_halftau * (m_fold + m_rhs);
```

The radius stays at 1 up to **$10^{-15}$**, also after 50 periods; what remains is a phase error (the position is 0.916 instead of 1 after 50 periods).
Crank-Nicolson is the first method here that is usable for a long oscillation.

```{image} pictures/fig17_four_methods.png
:alt: the four methods on the phase plot
:width: 85%
:align: center
```

## 17.5 Comparison and order

Error at $T=2\pi$ (largest deviation from $(1,0)$):

| steps | explicit Euler | improved Euler | implicit Euler | Crank-Nicolson |
|---|---|---|---|---|
| 16 | $2.0$ | $1.6\cdot10^{-1}$ | $7.0\cdot10^{-1}$ | $7.9\cdot10^{-2}$ |
| order (log-log slope) | 1 | 2 | 1 | 2 |

For an error of $10^{-6}$ the order-1 methods need about $2\cdot10^{7}$ steps, improved Euler 6 430 and Crank-Nicolson 4 550: although an implicit
step costs more (a Newton iteration), the order decides.

```{image} pictures/fig17_order_comparison.png
:alt: error against number of steps for the four methods
:width: 75%
:align: center
```

## 17.6 The RC circuit (autonomous form)

The circuit $U'=(U_0\cos\omega t-U)/(RC)$ becomes autonomous with the time as a second unknown, $y=(U,t)$, $t'=1$. We wrote the right-hand side class
`RCCircuit` in `demos/test_rc.cpp` (with the Jacobian for Newton). For $R=C=1$ all four methods behave as expected (orders 1, 1, 2, 2).
For $R=100$, $C=10^{-6}$ the problem is **stiff** ($\lambda=-10^4$): explicit and improved Euler explode for $\tau\ge2.5\cdot10^{-4}$ (their limit is $\tau\le2\cdot10^{-4}$,
$z=-2$), while implicit Euler and Crank-Nicolson stay bounded for every step size.

```{image} pictures/fig17_rc_stiff.png
:alt: RC circuit with three step sizes and four methods
:width: 100%
:align: center
```
