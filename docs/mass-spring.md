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

3D views of these systems are on the page [Interactive 3D views](visualizations-3d.md).
