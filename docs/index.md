# ASC-ODE: exercises and experiments

**Numerical Simulation and Scientific Computing I**, TU Wien, winter semester 2026/27, Part 3 (ordinary differential equations), team 07.

This documentation belongs to our work on the lecture notes
[Introduction to Scientific Computing, chapters 14 to 21](https://jschoeberl.github.io/IntroSC/ODEs/ODEs.html)
and to the C++ library ASC-ODE (code: <https://github.com/adedaryorh/ASC-ODE>). We read the notes, ran the code of the lecturer,
implemented the exercises, and tried small changes of the inputs to see what happens. The pages follow the sections of the lecture notes,
one page per section, and every page says what the lecture asks, what we did, and what we found.

## What is on the pages

| Page | Lecture section | What we did |
|---|---|---|
| [Installation and running](install.md) | 14 | build the library, run the programs, set up the notebook |
| [The ASC-ODE library](intro.md) | 14 | the small demo of the lecturer |
| [Theory and simple methods](theory.md) | 15, 16 | direction field, Lipschitz, order, round-off, stability, oscillator |
| [Implementing time-stepping methods](timestepping.md) | 17 | explicit and implicit Euler, our improved Euler and Crank-Nicolson, order, RC circuit |
| [Automatic differentiation](autodiff.md) | 18 | numerical differentiation, AutoDiff, Legendre polynomials, pendulum |
| [Runge-Kutta methods](runge-kutta.md) | 19 | Gauss-Legendre and Radau IIA, orders, Gauss points, our explicit RK |
| [Automatic step-size control](step-control.md) | 20 | embedded pairs, tolerance, Arenstorf orbit, Oregonator, Newton tolerance finding |
| [Newmark and Störmer-Verlet](newmark-verlet.md) | 21.1, 21.2 | energy, long pendulum run |
| [Mass-spring system, Newton gravity](mass-spring.md) | 21.3, 21.4 | pybind11, exact derivative, orbits |
| [Constraints](constraints.md) | 21.5, 21.8 | pendulum as DAE, rods, chain |
| [Stability limit, crane, spinning top](structures.md) | 21.7, 21.9, 21.10 | Verlet limit, vibration, precession |
| [Interactive 3D views](visualizations-3d.md) | 21 | animations of the examples |
| [Cheatsheet](cheatsheet.md) | all | which method for which situation |
| [Glossary](glossary.md) | all | order, Jacobian, stiff, A-stable, constraint, ... |


## Methods in the library (with our additions)

| Method | Order | Section | Source |
|---|---|---|---|
| explicit Euler | 1 | 16 | lecture |
| implicit Euler | 1 | 17 | lecture |
| improved Euler | 2 | 17 | ours |
| Crank-Nicolson | 2 | 17 | ours |
| explicit Runge-Kutta (mid-point, classical RK4) | 2, 4 | 19 | ours |
| Gauss-Legendre with $s$ stages | $2s$ | 19 | lecture |
| Radau IIA with $s$ stages | $2s-1$ | 19 | lecture |
| Bogacki-Shampine pair (embedded, step-size control) | 3(2) | 20 | ours |
| Newmark | 2 | 21 | lecture |
| generalized-$\alpha$ | 2 | 21 | lecture |
| Störmer-Verlet | 2 | 21 | ours |

**What is the order?** A method of order $p$ has an error of about $C\tau^p$ for the step size $\tau$: halving the step divides the error by $2^p$ (by 2 for order 1, by 4 for order 2, by 16 for order 4). The higher the order, the fewer steps are needed for the same accuracy. More in the [glossary](glossary.md).

## Where to find the work

- the code: <https://github.com/adedaryorh/ASC-ODE> (folders `src`, `demos`, `mechsystem`),
- the notebook `notebook/ODE_exercises.ipynb` with all experiments, outputs and plots in one place,
- these pages, which collect the results in a short form.

## Authors

In alphabetical order of the last name: Abdulahi Adedayo, Dominik Josic, Melis Yagmur Turkeli, Yagiz Kaan Turkeli.
