# Glossary

*Source: our own summary of terms used on the pages (the definitions follow the lecture notes, the examples are ours). Section numbers say where we use the term.*

## Order of a method (16.1, 17.5, 19.3)

A method has **order $p$** if its error behaves like $e(\tau)\approx C\,\tau^p$ for a small step size $\tau$ ($C$ is a constant that depends on the problem and the method).
In words: if we halve the step, the error is divided by $2^p$. The order is measured as $p\approx\log_2\frac{e(\tau)}{e(\tau/2)}$.

| order $p$ | halving $\tau$ divides the error by | example |
|---|---|---|
| 1 | 2 | explicit and implicit Euler |
| 2 | 4 | improved Euler, Crank-Nicolson, Newmark, Störmer-Verlet |
| 4 | 16 | classical Runge-Kutta $RK_4$ |

Example from 17.5 (oscillator, $T=2\pi$, improved Euler): 16, 32, 64, 128 steps give the errors $1.6\cdot10^{-1}$, $4.0\cdot10^{-2}$, $1.0\cdot10^{-2}$, $2.5\cdot10^{-3}$. Every time the number of steps doubles, the error is divided by 4, so $p=2$.

Where the exponent comes from: one step makes a **local error** of size $\approx C\tau^{p+1}$; there are $N=T/\tau$ steps, so the errors add up to a **global error** $\approx C\tau^{p}$.
The order tells how fast the error falls, not how large it is: a method of order 2 with a large constant can be worse than a method of order 1 for a rough step.

## Jacobian (17.4, 18, 21.3)

For a function $f:\mathbb R^n\to\mathbb R^n$ the **Jacobian matrix** collects all partial derivatives, $J_{ij}=\partial f_i/\partial y_j$. It is the derivative of $f$: for a small change $\delta$ of the input, $f(y+\delta)\approx f(y)+J\delta$.

Examples (we use them in the notebook):

- Oscillator $y_0'=y_1,\ y_1'=-y_0$, so $f(y)=(y_1,-y_0)$: $J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$, constant, because $f$ is linear.
- Pendulum $y_0'=y_1,\ y_1'=-\frac gl\sin y_0$: $J=\begin{pmatrix}0&1\\-\frac gl\cos y_0&0\end{pmatrix}$. At $y_0=0.5$ and $g/l=9.81$ the entry is $-8.609$ (this is the number AutoDiff gives in 18.5).

**Why we need it.** An implicit step solves $F(y)=0$ with $F(y)=y-y_n-\tau f(y)$ (implicit Euler). Newton's method repeats $y\leftarrow y-F'(y)^{-1}F(y)$, and the derivative is the matrix $F'(y)=I-\tau J$. A second use: the eigenvalues of $J$ tell how stiff a problem is and how large an explicit step may be (21.7: $\tau_{\max}=2/\sqrt{\lambda_{\max}}$).

**Three ways to get it:**

1. By hand: differentiate every component of $f$ (error-prone; we did this for the oscillator and for the springs in 21.3).
2. Numerically by central differences: $J_{:,j}\approx\frac{f(y+\varepsilon e_j)-f(y-\varepsilon e_j)}{2\varepsilon}$. It needs 2 evaluations of $f$ per column and has an error of about $10^{-7}$ to $10^{-11}$ depending on $\varepsilon$ (18.1).
3. With automatic differentiation: write $f$ once as a template and evaluate it with `AutoDiff<n>` instead of `double`; the gradient of every component comes out exact up to round-off (18.2 to 18.5).

## Stiff, A-stable, L-stable (16.3, 17.6, 20.4)

For the test equation $y'=\lambda y$ one step multiplies the solution by $g(z)$, $z=\lambda\tau$.

- A problem is **stiff** if it has a fast decaying part ($\lambda$ very negative) next to slow parts we care about. Explicit methods then need $\tau\lesssim2/|\lambda|$ (stability), not the step the accuracy would allow.
- A method is **A-stable** if $|g(z)|\le1$ for all $z$ with $\operatorname{Re}z\le0$: implicit Euler, Crank-Nicolson, Gauss-Legendre and Radau IIA are A-stable.
- It is **L-stable** if in addition $g(z)\to0$ for $z\to-\infty$: implicit Euler and Radau IIA are, Crank-Nicolson and Gauss are not ($g\to-1$ resp. $|g|\to1$).

## Embedded pair, error estimate, tolerance (20)

Two methods of different order are computed from the same data; their difference `errest` estimates the local error of the less accurate one. A step is **accepted** if `errest` $\le\tau\cdot\text{tol}$ (error per unit time at most `tol`). See the flowchart on the page [step-size control](step-control.md).

## Constraint, Lagrange parameter, DAE (21.5, 21.8)

A **constraint** $c(x)=0$ is a condition the positions must satisfy at all times (a rod of fixed length). The rod acts with the force $\lambda\nabla c$; the number $\lambda$ is the **Lagrange parameter** (for the pendulum: the rope tension up to a factor).
It is an extra unknown, determined by the condition $c(x)=0$. A system of differential equations plus such an algebraic condition is a **DAE** (differential-algebraic equation).

## Energy and phase plot (16.4, 21.1)

For a mass on a spring the **energy** is $E=\frac12(v^2+x^2)$ (kinetic plus potential, for $m=k=1$) and the exact solution keeps it constant. The **phase plot** draws the pairs (position, velocity); the exact solution is a circle, a method that adds energy spirals outwards, one that removes energy spirals inwards.

## Generalized-$\alpha$ and $\rho^\infty$ (21)

A family of methods for $M\ddot x=F(x)$ with a parameter $\rho^\infty\in[0,1]$: for $\rho^\infty=1$ it is the Newmark / Crank-Nicolson method without damping, for smaller $\rho^\infty$ it damps the fastest oscillations (we use 0.8) while the slow ones stay.
