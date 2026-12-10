# 21.5 and 21.8 Constraints: the pendulum as DAE, distance constraints

*Source: lecture notes, section 21 (constraints, Lagrange parameters). The implementation and all experiments are ours. Notebook: sections 21.5 and 21.8 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

## 21.5 The pendulum as a DAE

Instead of the angle the position $x$ is kept with the constraint $c(x)=\|x\|^2-l^2=0$ and the force $\lambda\nabla c=2\lambda x$ (Lagrange parameter $\lambda=-T/(2l)$, $T$ the rope tension).
We solve it with the generalized-$\alpha$ method for $\rho^\infty=1$ and $0.8$ (`demos/test_pendulum_dae.cpp`).

- The constraint is kept in every step to about $10^{-12}$ (Newton's tolerance), for both values of $\rho^\infty$.
- $\lambda$ for $\rho^\infty=0.8$ is smooth and follows the exact curve: relative error 2.6 % at 100 steps and 0.65 % at 200 steps (order 2).
- For $\rho^\infty=1$ the position is fine, but $\lambda$ is not damped: it oscillates (range $-50.6$ to $32.9$ at 100 steps), the error of $T$ is 474 %. The damping of the generalized-$\alpha$ method is what makes $\lambda$ usable.

```{image} pictures/fig21_pendulum_dae.png
:alt: constraint and Lagrange parameter of the pendulum DAE
:width: 90%
:align: center
```

## 21.8 Distance constraints in the mass-spring system

A rigid rod between two points of length $l$ is $c=\|p_1-p_2\|^2-l^2=0$. We use the squared distance because it is smooth everywhere (also for $p_1=p_2$), needs no square root and has the simple gradient $2(p_1-p_2)$; the zero set is the same as for $\|p_1-p_2\|-l$.
In `mass_spring.hpp` we added `DistanceConstraint`, `addConstraint`, one $\lambda$ per constraint after the positions in the state, the constraint forces $\pm2\lambda(p_1-p_2)/m$, the exact Jacobian blocks and
`makeConsistent` for a consistent start (from $\ddot c=0$: $CM^{-1}C^T\lambda=-Ca_{\rm free}-\dot C v$). Without constraints the lecturer's results are unchanged. Python: `DistanceConstraint(length, connectors)` and `mss.add(...)`.

Tests (`test_constraints.cpp`): hanging pendulum $\lambda=-4.905=-g/(2l)$ with acceleration 0; swinging pendulum $\lambda_0=-2.4525$ equal to the formula, $|c|\le8.6\cdot10^{-12}$; double pendulum $|c|\le2.3\cdot10^{-11}$.

**Rods instead of springs** (double pendulum): rods keep their length to $5.6\cdot10^{-16}$; springs are too long by $7.3\cdot10^{-2}$, $7.7\cdot10^{-3}$, $7.4\cdot10^{-4}$ for $k=10^3,10^4,10^5$ (proportional to $1/k$), and the motion approaches the rod version when $k$ grows (position difference at $t=2$: 0.32, 0.037, 0.0037).

```{image} pictures/fig21_rods_vs_springs.png
:alt: double pendulum with rods and with springs
:width: 90%
:align: center
```

**A chain of 6 rods:** every rod stays at length 1 to $2.3\cdot10^{-15}$; the upper rods carry the most weight, $\lambda$ at $t=4$ goes from $-102$ at the top to $-4.8$ at the free end.

```{image} pictures/fig21_chain_of_rods.png
:alt: chain of six rods at several times
:width: 85%
:align: center
```
