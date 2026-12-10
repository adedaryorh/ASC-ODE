# Theory and simple methods (sections 15 and 16)

*Source: lecture notes, sections 15 and 16. The experiments are ours; the notebook cells are in the sections 15 and 16 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

## 15. A little bit of theory

An ODE $y'(t)=f(t,y(t))$ with $y(t_0)=y_0$ has the right-hand side $f$ as the slope of the solution at every point. Three facts from the
lecture, in plain words:

- **Picard-Lindelöf.** If $f$ is Lipschitz in $y$ (constant $L$), there is exactly one solution.
- **Stability with respect to the start value.** Two solutions differ at most by $e^{L(t-t_0)}\|y_0-z_0\|$: an error in the start value can grow exponentially.
- **One-sided Lipschitz constant $\alpha$.** If $\langle f(y)-f(z),y-z\rangle\le\alpha\|y-z\|^2$, the difference is at most $e^{\alpha(t-t_0)}\|y_0-z_0\|$.
  For $y'=ay$ we have $L=|a|$ but $\alpha=a$.

**What we saw.** For $a=+1$ both bounds lie on the true difference. For $a=-1$ the Lipschitz bound grows while the true difference falls; only $\alpha=-1$
describes it. This is why stiff problems (large negative $\alpha$) cannot be judged by $L$.

## 16. Simple time-stepping methods

With the step size $\tau=(T-t_0)/N$ the three methods of the lecture are

| method | formula | type |
|---|---|---|
| explicit Euler | $y_{n+1}=y_n+\tau f(t_n,y_n)$ | explicit |
| implicit Euler | $y_{n+1}=y_n+\tau f(t_{n+1},y_{n+1})$ | implicit (one equation per step) |
| Crank-Nicolson | $y_{n+1}=y_n+\frac\tau2\big(f(t_n,y_n)+f(t_{n+1},y_{n+1})\big)$ | implicit |

### 16.1 Order of convergence

After $N$ steps the error is $e(\tau)\approx C\tau^p$, so halving $\tau$ divides it by $2^p$ and $p\approx\log_2\frac{e(\tau)}{e(\tau/2)}$.
We measured this for $y'=y$: the ratios $e(\tau)/e(\tau/2)$ go to 2 for both Euler methods (order 1) and to 4 for Crank-Nicolson (order 2).
At large step sizes they are not yet exactly 2 and 4 because the next term of the error is still visible.

```{image} pictures/fig16_order.png
:alt: error against step size for the three methods
:width: 75%
:align: center
```

### 16.2 Round-off error

Two errors compete: the truncation error falls like $\tau^p$, the round-off error grows like $\varepsilon_{\rm mach}/\tau$. The sum has a minimum:
at $\tau\approx10^{-8}$ for explicit Euler (best error $3\cdot10^{-8}$) and at $\tau\approx10^{-5}$ for Crank-Nicolson (best error $3\cdot10^{-11}$).
A higher order reaches the round-off level with a much larger step.

### 16.3 Stability

For the test equation $y'=\lambda y$ one step multiplies the solution by $g(z)$, $z=\lambda\tau$:

| method | $g(z)$ | stable for |
|---|---|---|
| explicit Euler | $1+z$ | $\lvert z+1\rvert\le1$ (a disk) |
| implicit Euler | $\frac1{1-z}$ | outside the disk $\lvert z-1\rvert<1$, so every $\operatorname{Re}\lambda\le0$ and every $\tau$ |
| Crank-Nicolson | $\frac{2+z}{2-z}$ | the whole left half plane (A-stable) |

Implicit Euler is also L-stable ($g\to0$ for $\lvert z\rvert\to\infty$); Crank-Nicolson is not ($g\to-1$). For the RC circuit of the lecture with
$\tau=4\cdot10^{-4}$ we have $z=-4$ and $g_{\rm EE}=-3$: every step of explicit Euler triples the error, after 100 steps by $3^{100}\approx5\cdot10^{47}$.

```{image} pictures/fig16_stability_regions.png
:alt: stability regions of the three methods
:width: 90%
:align: center
```

### 16.4 The oscillator without friction

The mass-spring system $y''=-y$ as a first order system has the exact radius $r=1$ in the phase plane. Explicit Euler multiplies the radius by
$\sqrt{1+\tau^2}$ in every step (it grows to about 12 000 after ten periods), implicit Euler by $1/\sqrt{1+\tau^2}$ (about $10^{-4}$),
Crank-Nicolson keeps it at 1 up to round-off. A smaller step only reduces the drift: with 320 steps per period explicit Euler is still at about 1.9 after ten periods.

```{image} pictures/fig16_oscillator.png
:alt: phase plots of the three methods for the oscillator
:width: 90%
:align: center
```
