# 18. Automatic differentiation

*Source: lecture notes, section 18. Notebook: section 18 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

Newton's method (section 17) needs the Jacobian $f'(y)$. In the classes `MassSpring` and `RCCircuit` we wrote it by hand. The lecture shows how to avoid this:
numerical differentiation and automatic differentiation.

## 18.1 Numerical differentiation

The central difference $\frac{f(x+\varepsilon)-f(x-\varepsilon)}{2\varepsilon}$ for $\sin$ at $x=1$: the error falls like $\varepsilon^2$ down to $\varepsilon\approx10^{-5}$,
where it is smallest ($1.1\cdot10^{-11}$), and then rises like $10^{-17}/\varepsilon$ because of round-off. The lecturer's $\varepsilon=10^{-8}$ is not the best choice.

```{image} pictures/fig18_numdiff_error.png
:alt: error of the central difference against epsilon
:width: 70%
:align: center
```

## 18.2 The lecturer's `AutoDiff` class

`AutoDiff<N>` keeps the value and the gradient of a quantity, and every operation applies the rule of calculus: the product rule for `*`, the chain rule for `sin`.
A function written as a template can be called with `double` (value) or with `AutoDiff<2>` (value and both partial derivatives) without changing a line:

```cpp
template <typename T>
T func1 (T x, T y) { return x * sin(y); }
```

The lecturer's demo for $x=1$, $y=2$ gives value $0.909297$ and gradient $(0.909297,\,-0.416147)$, the exact $(\sin y,\,x\cos y)$.
In our test `demos/test_ad.cpp` (17 digits printed) the central difference has a largest error of $1.8\cdot10^{-8}$ for $\varepsilon=10^{-8}$ and $8.2\cdot10^{-11}$ for
$\varepsilon=10^{-5}$ over 201 points, while automatic differentiation has no $\varepsilon$ and is exact up to round-off.

## 18.3 More operators and functions (our implementation)

The lecturer's `autodiff.hpp` has only `+`, `*` and `sin`. We added `-`, `/`, number-minus-`AutoDiff`, `cos`, `exp` and `log` (quotient rule, chain rule).
The test `demos/test_ad_ops.cpp` evaluates every addition at $(1.3,\,0.7)$: all derivatives agree with the exact ones, also for the combination
$x e^y/\ln x-\cos(x-y)$. One rule: a plain number must have the type of the `AutoDiff` (`2.0 * x`, not `2 * x`).

## 18.4 Legendre polynomials and their derivatives

The recursion $P_n=\frac{2n-1}{n}xP_{n-1}-\frac{n-1}{n}P_{n-2}$ is written once as a template. With `AutoDiff<1>` the same code gives the derivatives. Against the closed forms the largest error is
$1.2\cdot10^{-15}$ for the values and $7.1\cdot10^{-15}$ for the derivatives, and $P_n'(1)=n(n+1)/2$ holds for $n=0,\dots,5$.
These polynomials return in section 19 for the Gauss points.

```{image} pictures/fig18_legendre.png
:alt: Legendre polynomials and their derivatives
:width: 85%
:align: center
```

## 18.5 The pendulum with AutoDiff for the Jacobian

The pendulum $\alpha''=-\frac gl\sin\alpha$ as a first order system has its right-hand side written once as a template; `AutoDiff<2>` gives the Jacobian for the implicit methods.
It equals the hand formula $\begin{pmatrix}0&1\\-\frac gl\cos\alpha&0\end{pmatrix}$ (error $0$ at $\alpha=0,0.5,2$).

With a start angle of $170^\circ$ the small-angle cosine is a very bad description: refining the time step from 1 000 to 8 000 steps changes the angle by at most $10^{-3}$,
while the cosine differs by up to $5.9$ rad. So the difference comes from the model, not from the time stepper.

```{image} pictures/fig18_pendulum_angles.png
:alt: pendulum at small and large start angle
:width: 85%
:align: center
```

Energy of the pendulum over a long run: explicit Euler gains energy (from $9.66$ up to $13.90$), implicit Euler loses it (down to $3.99$), Crank-Nicolson changes it
by only $3\cdot10^{-3}$. This is the result of 17.4 again, now for a nonlinear problem with the Jacobian from AutoDiff.
