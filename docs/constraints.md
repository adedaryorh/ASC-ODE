# 21.5 and 21.8 Constraints: the pendulum as DAE, distance constraints

*Source: lecture notes, section 21 (constraints, Lagrange parameters). The implementation and all experiments are ours. Notebook: sections 21.5 and 21.8 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

## 21.5 The pendulum as a DAE

Instead of the angle the position $x$ is kept with the constraint $c(x)=\|x\|^2-l^2=0$ and the force $\lambda\nabla c=2\lambda x$ (Lagrange parameter $\lambda=-T/(2l)$, $T$ the rope tension).
We solve it with the generalized-$\alpha$ method for $\rho^\infty=1$ and $0.8$ (`demos/test_pendulum_dae.cpp`).

**In plain words.** A pendulum is a ball on a rod of length $l$. Normally we describe it by one number, the angle. Here we describe the ball by its position $(x_0,x_1)$ and write the rod as a **condition**: $x_0^2+x_1^2=l^2$ at all times. The rod pushes or pulls the ball along its own direction; we write this force as $\lambda\cdot2x$ with an unknown number $\lambda$ (it is the rope tension, up to the factor $-1/(2l)$).
So at every time step the computer has to find the new position and the number $\lambda$ together, such that the ball again sits exactly on the circle. That is what makes this a DAE and not an ordinary ODE. The advantage is that the same code works for any structure of rods in 3D (21.8), where angles would be awkward.
Why $\rho^\infty$ matters: for $\rho^\infty=1$ nothing damps the numerical noise in $\lambda$, so $\lambda$ jumps although the ball moves correctly; $\rho^\infty=0.8$ damps it.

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

### What the spring constant does

*Source: our own addition (not in the lecture exercise); notebook cells at the end of 21.8.*

A rod is the limit of a spring with $k\to\infty$. To see what $k$ does, we take the basic system of 21.3: a fixed point, a spring $k_1=10$, a mass 1, a spring $k_2=20$, a mass 1, hanging down in the gravity field $g=9.81$ (springs of rest length 1). The masses start at rest at the rest-length positions, so the springs are not stretched at the start; the weight pulls the masses down and sets them swinging. We multiply both stiffnesses by the same factor $s=\frac14$ (soft), $1$ and $4$ (stiff); generalized-$\alpha$ with $\rho^\infty=1$, $\tau=0.002$, $t\le12$. The dotted lines are the equilibrium positions $z_1=-1-\frac{(m_1+m_2)g}{k_1}$, $z_2=z_1-1-\frac{m_2g}{k_2}$.

```{image} pictures/fig21_spring_constant.png
:alt: hanging two-mass system with soft, normal and stiff springs
:width: 100%
:align: center
```

| factor $s$ | $k_1,\ k_2$ | slow period $2\pi/\omega$ (eigenvalues = FFT) | fast period | mean $z_2$ (equilibrium) |
|---|---|---|---|---|
| $\frac14$ | 2.5, 5 | 6.001 | 1.861 | $-11.811$ ($-11.810$) |
| 1 | 10, 20 | 3.001 | 0.930 | $-4.452$ ($-4.453$) |
| 4 | 40, 80 | 1.500 | 0.465 | $-2.613$ ($-2.613$) |

- **The sag is proportional to $1/k$.** The masses swing around the equilibrium and the mean of the computed motion agrees with the static formula to three digits. With soft springs mass 2 hangs at about $-11.8$ and swings down to about $-22$; with stiff springs it hangs at $-2.6$ and swings only between about $-3.2$ and $-2.0$: the stiffer, the closer to the rigid rods of this section (the sag tends to 0).
- **The period is proportional to $1/\sqrt k$.** Multiplying $k$ by 4 halves the period; the periods are $2\pi/\sqrt\lambda$ with $\lambda$ the eigenvalues of $M^{-1}K$, $K=\begin{pmatrix}k_1+k_2&-k_2\\-k_2&k_2\end{pmatrix}$ (the matrix of the chain in 21.7).
- **The price of stiff springs.** An explicit method needs $\tau<2/\omega_{\max}$ (21.7), and this limit goes to 0 for a rod. This is why rods are written as constraints with Lagrange parameters: the implicit generalized-$\alpha$ method has no such limit.

### A chain of 6 rods (3D view)

*Source: our own addition. Drag with the mouse to turn the view, scroll to zoom (needs an internet connection for three.js; if it stays empty, open the html file directly).*

Distance constraints (Lagrange parameters): every rod keeps its length 1 to $2\cdot10^{-15}$.

```{iframe} visualizations/chain.html
:width: 100%
:height: 450px
```

### A chain of 6 rods (3D view)

*Source: our own addition. Drag with the mouse to turn the view, scroll to zoom (needs an internet connection for three.js; if it stays empty, open the html file directly).*

Distance constraints (Lagrange parameters): every rod keeps its length 1 to $2\cdot10^{-15}$.

```{iframe} visualizations/chain.html
:width: 100%
:height: 450px
```
