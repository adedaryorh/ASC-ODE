# 19. Runge-Kutta methods

*Source: lecture notes, section 19. Notebook: section 19 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

A Runge-Kutta method with $s$ stages uses points $c_j$, weights $b_j$ and a matrix $a_{jl}$ (the Butcher tableau). The lecture gives two families:
**Gauss-Legendre** (order $2s$) and **Radau IIA** (order $2s-1$).

## 19.1 The lecturer's `ImplicitRungeKutta`

The constructor builds the equation $k-f(y_n+\tau\,(a\otimes I)\,k)=0$ for all stage slopes $k$ once; `doStep` solves it with Newton's method and adds $\tau\sum b_jk^j$:

```cpp
auto multiple_rhs = std::make_shared<MultipleFunc>(rhs, m_stages);
m_yold = std::make_shared<ConstantFunction>(m_stages*m_n);
auto knew = std::make_shared<IdentityFunction>(m_stages*m_n);
m_equ = knew - Compose(multiple_rhs, m_yold+m_tau*std::make_shared<MatVecFunc>(a, m_n));
```

All stages are solved together, so the Newton matrix has the size $s\cdot n$. Our program `demos/test_rk.cpp` builds the tableau of `GL<s>` or `RA<s>` from the lecturer's `GaussLegendre`, `GaussRadau` and `computeABfromC`.

## 19.2 Recover the tableaus

For the points $c$ of Gauss-Legendre 2 and 3 and Radau IIA 2 and 3, `computeABfromC` gives the tableaus of the literature up to round-off:
largest difference $1.1\cdot10^{-16}$ (GL2), $5.6\cdot10^{-17}$ (RA2), $2.2\cdot10^{-16}$ (GL3), $3.9\cdot10^{-16}$ (RA3).

## 19.3 Orders of Gauss-Legendre and Radau IIA

| method | GL1 | GL2 | GL3 | RA1 | RA2 | RA3 |
|---|---|---|---|---|---|---|
| observed order | 2.00 | 4.00 | 5.99 | 0.83 | 3.00 | 5.00 |
| theory | 2 | 4 | 6 | 1 | 3 | 5 |

Only RA1 (this is implicit Euler) is still at 0.83 for these steps and approaches order 1 slowly.

**Very small steps (round-off floor).** The lines stop falling: GL3 reaches its smallest error $5.4\cdot10^{-16}$ at 640 steps and is worse at 10 240 steps ($1.4\cdot10^{-14}$); RA3 reaches $4.9\cdot10^{-15}$ at 2 560 steps and ends at $1.8\cdot10^{-14}$. GL2 and RA2 are still falling at 10 240 steps. Truncation error is then smaller than round-off, and the Newton tolerance $10^{-10}$ of the stage equations also limits the accuracy. (The idea to give these numbers is from a comparison with other teams.)

```{image} pictures/fig19_orders_gauss_radau.png
:alt: error against step size for Gauss-Legendre and Radau IIA
:width: 75%
:align: center
```

## 19.4 The Gauss points computed ourselves

The Gauss points are the roots of the Legendre polynomial $P_s$. We find them with Newton's method, the derivative from `AutoDiff` (section 18) and the start value
$\cos\big(\pi\frac{j+3/4}{s+1/2}\big)$ of the lecture:

```cpp
double x = std::cos(std::numbers::pi * (j + 0.75) / (s + 0.5));   // start value
for ( ; it < 50; it++)
{
  std::vector<AutoDiff<1>> P;
  LegendrePolynomials(s, AutoDiff<1>(Variable<0>(x)), P);
  double dx = P[s].value() / P[s].deriv()[0];
  x -= dx;
  if (std::abs(dx) < 1e-15) { it++; break; }
}
```

For $s=1,\dots,8$ the points agree with the lecturer's `GaussLegendre` up to round-off, and Newton needs only 3 to 5 steps per point.

## 19.5 An explicit Runge-Kutta time-stepper (our implementation)

For an explicit method stage $j$ needs only the slopes of the stages before it. Our class `ExplicitRungeKutta` (`src/explicitRK.hpp`) has the same constructor as `ImplicitRungeKutta`, so both can be exchanged,
and it checks that $a$ is strictly lower triangular. Measured orders for the oscillator up to $t=2\pi$: explicit Euler 1.03, mid-point $RK_2$ 2.00, classical $RK_4$ **4.00**.

```{image} pictures/fig19_explicit_rk_orders.png
:alt: orders of explicit Euler, RK2 and RK4
:width: 75%
:align: center
```

**Stiff RC circuit again** ($\lambda=-10^4$): explicit Euler and $RK_2$ are stable only up to $\tau=2\cdot10^{-4}$ ($|z|\le2$). $RK_4$ has a larger stability region ($|z|\le2.78$), so it survives $\tau=2.5\cdot10^{-4}$,
but it explodes at $\tau=3.3\cdot10^{-4}$: a higher order moves the limit only by a factor 1.4. The implicit Radau method (RA2) stays bounded for every step size.
Stiff problems need implicit methods, not only a high order.
