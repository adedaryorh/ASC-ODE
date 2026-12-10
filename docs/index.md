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

*More pages follow: time-stepping methods (17), automatic differentiation (18), Runge-Kutta methods (19), automatic step-size control (20)
and mechanical systems (21), with an interactive 3D page.*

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

## Where to find the work

- the code: <https://github.com/adedaryorh/ASC-ODE> (folders `src`, `demos`, `mechsystem`),
- the notebook `notebook/ODE_exercises.ipynb` with all experiments, outputs and plots in one place,
- these pages, which collect the results in a short form.

## Authors

Dominik Josic, Melis Yagmur Turkeli, Abdulahi Adedayo, Yagiz Kaan Turkeli.
