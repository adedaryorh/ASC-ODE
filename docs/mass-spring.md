# 21.3-21.4 The mass-spring system and Newton gravity

*Source: lecture notes, section 21 (21.3); 21.4 is our own addition. Notebook: sections 21.3 and 21.4 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

## 21.3 Mass-spring system, pybind11, exact derivative

The lecture describes larger systems by data classes in `mechsystem/mass_spring.hpp`: `Mass`, `Fix`, `Connector` (refers to a fix or a mass) and `Spring`.
`MSS_Function<D>` returns the acceleration ^{-1}F(x)$ (gravity plus spring forces, divided by the masses). `bind_mass_spring.cpp` makes the classes available in Python with pybind11
(`py::class_<Spring>(m, "Spring").def(py::init<...>())`), so a system is built and simulated from a notebook.

**Check against a formula:** a mass hanging on a spring (=1$, =10$, =1$) oscillates around hBc(l+mg/k)=-1.981$ with the period \pi\sqrt{m/k}=1.987$. The simulation gives a mean of hBc1.9808$ over about 5 periods, and the extreme values hBc2.962$ and hBc1.000$ are the undamped ones.

```{image} pictures/fig21_hanging_mass.png
:alt: hanging mass on a spring, simulation against equilibrium
:width: 85%
:align: center
```

**Exact derivative (our implementation, exercise of the lecture).** For one spring between $ and $ the Jacobian of the force is written out in `mass_spring.hpp` instead of the numerical derivative.
For a chain of 3 masses the largest difference to the numerical Jacobian is .4\cdot10^{-7}$ (entries up to 112; this is the accuracy of the central differences), and the two simulations end in the same state up to 0^{-14}$.
The speedup is small (factor 1.8, 1.4, 1.15 for 3, 20, 50 masses).

## 21.4 Newton gravity (our own addition)

The lecture has gravity only as a constant vector. We added the attraction  m_im_j/r^2$ between masses to have a system with a known solution (an orbit); `newton_g`, `mass.vel` and `update_acceleration()` are available from Python.

- **Circular orbit** of two equal masses (=1$, =1$): speed /usr/bin/bash.7071$, period .443$, energy hBc0.5$. With $\rho^\infty=1$ the energy is kept to round-off (.6\cdot10^{-15}$ at 50 steps per orbit); with $\rho^\infty=0.8$ it decreases steadily.
- **Elliptic orbit** (=0.64$): with a constant step the energy dips at each closest approach, error 64 % of $|E|$ at 50 steps per orbit and 0.16 % at 800.
- **Earth and Moon** with the real constants: period 27.29 days (real 27.3), the Earth moves on a circle of radius 4668 km around the common center (inside the Earth); after one period the Moon is 49 km from the start.

```{image} pictures/fig21_two_body_orbit.png
:alt: two body orbit
:width: 85%
:align: center
```

3D views of these systems are on the page [Interactive 3D views](visualizations-3d.md) (added at the end of the documentation).
