# 21.3-21.4 The mass-spring system and Newton gravity

*Source: lecture notes, section 21 (21.3); 21.4 is our own addition. Notebook: sections 21.3 and 21.4 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

## 21.3 Mass-spring system, pybind11, exact derivative

The lecture describes larger systems by data classes in `mechsystem/mass_spring.hpp`: `Mass`, `Fix`, `Connector` (refers to a fix or a mass) and `Spring`.
`MSS_Function<D>` returns the acceleration $M^{-1}F(x)$ (gravity plus spring forces, divided by the masses). `bind_mass_spring.cpp` makes the classes available in Python with pybind11
(`py::class_<Spring>(m, "Spring").def(py::init<...>())`), so a system is built and simulated from a notebook.

**Check against a formula:** a mass hanging on a spring ($m=1$, $k=10$, $l=1$) oscillates around $-(l+mg/k)=-1.981$ with the period $2\pi\sqrt{m/k}=1.987$. The simulation gives a mean of $-1.9808$ over about 5 periods, and the extreme values $-2.962$ and $-1.000$ are the undamped ones.

```{image} pictures/fig21_hanging_mass.png
:alt: hanging mass on a spring, simulation against equilibrium
:width: 85%
:align: center
```

**Why the Jacobian is needed** *(our own explanation)*. Every implicit step solves $F(y)=0$ with Newton's method, and each iteration needs $\partial F/\partial y$, which contains $M^{-1}\,\partial F/\partial x$: one $3\times3$ block for every pair of connected masses.
For a spring with $d=p_1-p_2$, rest length $l$ and stiffness $k$ the force on $p_1$ is $-k(|d|-l)\,d/|d|$, and its derivative with respect to $p_1$ is the block
$$A=-k\Big[\big(1-\tfrac{l}{|d|}\big)I+\tfrac{l}{|d|^3}\,d\,d^T\Big].$$
The blocks of the pair are $(p_1,p_1)=A$, $(p_1,p_2)=-A$, $(p_2,p_1)=-A$, $(p_2,p_2)=A$, each row divided by the mass; gravity has no derivative.
Central differences need two force evaluations per coordinate ($6n$ for $n$ masses in 3D) and have an error of about $10^{-7}$; the formula is exact and costs one pass over the springs.
The constraints of 21.8 add the blocks $\pm2\lambda I/m$ and the rows $\pm2(p_1-p_2)^T$.

**Exact derivative (our implementation, exercise of the lecture).** For one spring between $p_1$ and $p_2$ the Jacobian of the force is written out in `mass_spring.hpp` instead of the numerical derivative.
For a chain of 3 masses the largest difference to the numerical Jacobian is $9.4\cdot10^{-7}$ (entries up to 112; this is the accuracy of the central differences), and the two simulations end in the same state up to $10^{-14}$.
The speedup is small (factor 1.8, 1.4, 1.15 for 3, 20, 50 masses).

### How to get the Jacobian, what it looks like, what it is used for

*Source: our own addition (notebook cells at the end of 21.3; the [glossary](glossary.md) has the short version).*

The **Jacobian** of $f$ is the matrix $J_{ij}=\partial f_i/\partial y_j$ of all partial derivatives: $f(y+\delta)\approx f(y)+J\delta$.

**Derivation.** Every spring force has the form $\phi(d)=-k(|d|-l)\,d/|d|$. With $\partial|d|/\partial d=d^T/|d|$ and $\partial(d/|d|)/\partial d=\frac1{|d|}\big(I-\frac{dd^T}{|d|^2}\big)$ the product rule gives
$$\frac{\partial\phi}{\partial d}=-k\Big[\frac{d\,d^T}{|d|^2}+\Big(1-\frac l{|d|}\Big)\Big(I-\frac{d\,d^T}{|d|^2}\Big)\Big]=-k\Big[\Big(1-\frac l{|d|}\Big)I+\frac l{|d|^3}\,d\,d^T\Big]=A.$$
Gravity is constant. For a spring the blocks $+A,-A,-A,+A$ go to the four places of its two ends; each row is divided by the mass.

**How it looks.** The system of 21.8 (fixed point, mass 1, mass 2, $k_1=10$, $k_2=20$, $l=1$, masses 1) at the generic position $p_1=(0.2,0.1,-1.5)$, $p_2=(0.1,0.3,-2.7)$ has the Jacobian of the accelerations (rows and columns $x_1,y_1,z_1,x_2,y_2,z_2$):

```
[[ -7.25   0.16  -0.46   3.73  -0.22   1.32]
 [  0.16  -7.49   3.07  -0.22   4.06  -2.64]
 [ -0.46   3.07 -29.31   1.32  -2.64  19.45]
 [  3.73  -0.22   1.32  -3.73   0.22  -1.32]
 [ -0.22   4.06  -2.64   0.22  -4.06   2.64]
 [  1.32  -2.64  19.45  -1.32   2.64 -19.45]]
```

The $3\times3$ blocks on the diagonal come from the springs at each mass, the off-diagonal blocks couple the masses through the spring between them. It is symmetric (both masses are 1), and the formula agrees with central differences to $3\cdot10^{-9}$.

**What it is used for.**

1. *Newton's method for implicit steps.* An implicit Euler step solves $y-y_n-\tau f(y)=0$ and Newton uses $I-\tau J_f$. For the vertical motion of the two masses (linear $f$) we compare Newton with the Jacobian-free fixed-point iteration $y\leftarrow y_n+\tau f(y)$ (iterations to reach $10^{-10}$):

   | step $\tau$ | 0.01 | 0.05 | 0.10 | 0.15 | 0.20 | 0.50 |
   |---|---|---|---|---|---|---|
   | Newton (exact $J$) | 1 | 1 | 1 | 1 | 1 | 1 |
   | fixed point (no $J$) | 10 | 22 | 58 | diverges | diverges | diverges |

   The fixed point converges only for $\tau<1/\omega_{\max}=0.148$ (the eigenvalues of $\tau J_f$ are $\pm i\tau\omega$ and must be inside the unit circle). The Jacobian is what makes an implicit method usable for large steps.
2. *Frequencies and explicit step size.* The eigenvalues of $J_f$ are $\pm i\omega$ with $\omega=2.09$ and $6.75$ (periods 3.0 and 0.93, as in 21.8). An explicit method needs $\tau<2/\omega_{\max}=0.296$ (21.7); the eigenvalues tell this before any simulation.
3. *Linearization.* $a(x+\delta)\approx a(x)+J\delta$ describes the reaction to a small push: the basis of stability analysis.

**Three ways to get a Jacobian:** by hand (exact, error-prone for large systems), numerically with central differences ($2\cdot\dim$ evaluations, error about $10^{-7}$) or with automatic differentiation (exact up to round-off, as in 18).

## 21.4 Newton gravity (our own addition)

The lecture has gravity only as a constant vector. We added the attraction $G m_im_j/r^2$ between masses to have a system with a known solution (an orbit); `newton_g`, `mass.vel` and `update_acceleration()` are available from Python.

- **Circular orbit** of two equal masses ($G=1$, $d=1$): speed $0.7071$, period $4.443$, energy $-0.5$. With $\rho^\infty=1$ the energy is kept to round-off ($3.6\cdot10^{-15}$ at 50 steps per orbit); with $\rho^\infty=0.8$ it decreases steadily.
- **Elliptic orbit** ($e=0.64$): with a constant step the energy dips at each closest approach, error 64 % of $|E|$ at 50 steps per orbit and 0.16 % at 800.
- **Unequal masses** (1 and 4, $G=1$, $d=1$): with equal masses the two orbits are the same circle, so the bodies look alike. Both bodies turn around the common center of mass, which is at $0.8$ from the light and $0.2$ from the heavy body, so the light body has the larger circle (radius $0.8$ against $0.2$) and is four times as fast ($1.789$ against $0.447$); the period is $2\pi/\omega=2.810$ with $\omega=\sqrt{G(m_1+m_2)/d^3}$ and the energy $-Gm_1m_2/(2d)=-2$. The center of mass stays at the origin (within $2\cdot10^{-15}$ over 10 orbits) and the radii stay $0.8000$ and $0.2000$: momentum and energy are kept. With $\rho^\infty=1$ the energy error is zero, with $\rho^\infty=0.8$ it falls steadily to $-1.1\cdot10^{-3}$ after 10 orbits (50 steps per orbit).
- **Earth and Moon** with the real constants: period 27.29 days (real 27.3), the Earth moves on a circle of radius 4668 km around the common center (inside the Earth); after one period the Moon is 49 km from the start.

```{image} pictures/fig21_two_body_orbit.png
:alt: two body orbit
:width: 85%
:align: center
```

```{image} pictures/fig21_two_body_unequal.png
:alt: two bodies with masses 1 and 4, orbits and energy error
:width: 95%
:align: center
```

## 21.6 Two masses turning around each other (3D view)

*Source: our own addition. Drag with the mouse to turn the view, scroll to zoom (needs an internet connection for three.js; if it stays empty, open the html file directly).*

One spring (stiffness 10, rest length 1) stretched to 1.5, opposite velocities tilted by $25^\circ$ out of the plane. The distance stays 1.5, the energy and the angular momentum are kept to round-off ($10^{-14}$).

```{iframe} visualizations/rotating_pair.html
:width: 100%
:height: 450px
```

More 3D views: [Interactive 3D views](visualizations-3d.md).
