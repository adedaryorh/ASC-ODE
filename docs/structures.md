# 21.7, 21.9, 21.10 Stability limit, crane and spinning top

*Source: lecture notes, section 21 (exercises). The programs and experiments are ours. Notebook: sections 21.7, 21.9 and 21.10 of
[`notebook/ODE_exercises.ipynb`](https://github.com/adedaryorh/ASC-ODE/blob/kaan/notebook/ODE_exercises.ipynb).*

## 21.7 Stability limit of Störmer-Verlet for a chain

For $\ddot x=-Ax$ Störmer-Verlet is stable if $\omega\tau\le2$ for every eigenfrequency, so $\tau_{\max}=2/\sqrt{\lambda_{\max}}$ with $\lambda_{\max}$ the largest eigenvalue of the Jacobian.
For a chain of $n$ masses with stiffness $k$ and mass $m$: $\lambda_{\max}=\frac{4k}{m}\sin^2\frac{n\pi}{2(n+1)}$, so $\tau_{\max}\to1/\sqrt{k/m}$ for long chains.

| n | 2 | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|
| $\lambda_{\max}$ (exact Jacobian = formula) | 30.0 | 36.18 | 38.79 | 39.66 | 39.91 |
| $\tau_{\max}$ | 0.3651 | 0.3325 | 0.3211 | 0.3176 | 0.3166 |

For every $n$ Verlet is stable at 0.99 and unstable at 1.01 times $\tau_{\max}$ (resolution 1 %). This was also the real test of our exact Jacobian from 21.3.

```{image} pictures/fig21_verlet_stability.png
:alt: Verlet around the stability limit
:width: 85%
:align: center
```

## 21.9 A crane made of beams: vibration

A flat truss fixed at two wall points and reaching to $x=4$, built from springs with the rest length of the start shape (diagonals prevent shearing), a heavy load at the tip.
The tip oscillates like a single mass on the elastic truss: the frequency from the simulation against $\sqrt{g/\delta}$ ($\delta$ the static sag):

| stiffness $k$ | static sag | $\omega$ measured | $\sqrt{g/\delta}$ |
|---|---|---|---|
| $3\cdot10^4$ | 0.832 | 3.371 | 3.433 |
| $6\cdot10^4$ | 0.456 | 4.629 | 4.639 |

A stiffer truss vibrates faster, $\omega\propto\sqrt k$. (With $k=10^5$ Newton's method did not converge; we did not investigate this.)

```{image} pictures/fig21_crane.png
:alt: vibration of the crane
:width: 85%
:align: center
```

### The crane in 3D

*Source: our own addition. Drag with the mouse to turn the view, scroll to zoom (needs an internet connection for three.js; if it stays empty, open the html file directly).*

A truss of springs with a heavy load at the tip; the tip vibrates with $\omega\approx\sqrt{g/\delta}$.

```{iframe} visualizations/crane.html
:width: 100%
:height: 450px
```

### The crane in 3D

*Source: our own addition. Drag with the mouse to turn the view, scroll to zoom (needs an internet connection for three.js; if it stays empty, open the html file directly).*

A truss of springs with a heavy load at the tip; the tip vibrates with $\omega\approx\sqrt{g/\delta}$.

```{iframe} visualizations/crane.html
:width: 100%
:height: 450px
```

## 21.10 A spinning top

A rigid body from 3 masses and 6 distance constraints with a fixed pivot, spinning and in gravity. A fast top precesses with $\Omega=Mgh/(I_s\omega_s)$:

| spin $\omega_0$ | $\Omega$ measured / formula | tilt of the axis | relative energy change |
|---|---|---|---|
| 40 | 1.087 / 0.981 | 30.0 to 38.8 degrees | $2.9\cdot10^{-4}$ |
| 80 | 0.502 / 0.490 | 30 to 31.7 degrees | $6.2\cdot10^{-4}$ (dt 0.001), $7.4\cdot10^{-5}$ (dt 0.0005) |

**What is this and why does it spin so fast?** The top is a small rigid body: 3 masses at the corners of a triangle, joined to each other and to a fixed pivot by 6 rods (distance constraints), like a toy top standing on its tip. It spins about its axis with $\omega_0=40$ or $80$ rad/s, that is about 6 or 13 turns per second. A slow top falls over, because gravity pulls on its centre of mass and tips the axis (we saw this with $\omega_0=12$). A fast top has a large angular momentum, and a torque can then only turn this angular momentum slowly: the axis does not fall but circles slowly around the vertical, which is the **precession** $\Omega=Mgh/(I_s\omega_s)$. Doubling the spin halves the precession rate, as in the table. The animation is slowed down 3 times, otherwise the spin could not be followed by eye.

The rate does not depend on the time step (0.001 and 0.0005 give the same). With gravity only $L_z$ and the energy are conserved; without gravity all components of $L$ are. With $\omega_0=12$ the top falls over (the spin is too small compared with the torque of the weight): that is physics, not a bug.

```{image} pictures/fig21_spinning_top.png
:alt: spinning top, precession
:width: 85%
:align: center
```

### The spinning top in 3D

*Source: our own addition. Drag with the mouse to turn the view, scroll to zoom (needs an internet connection for three.js; if it stays empty, open the html file directly).*

Three masses and six distance constraints with a fixed pivot; the animation is slowed down 3 times, and the axis precesses.

```{iframe} visualizations/spinning_top.html
:width: 100%
:height: 450px
```

### The spinning top in 3D

*Source: our own addition. Drag with the mouse to turn the view, scroll to zoom (needs an internet connection for three.js; if it stays empty, open the html file directly).*

Three masses and six distance constraints with a fixed pivot; the animation is slowed down 3 times, and the axis precesses.

```{iframe} visualizations/spinning_top.html
:width: 100%
:height: 450px
```

## All structures at a glance

| structure | masses | springs (bars) | constraints | what we measured |
|---|---|---|---|---|
| double pendulum with rods (21.8) | 2 | 0 | 2 | rod lengths keep $5.6\cdot10^{-16}$ |
| chain of rods (21.8) | 6 | 0 | 6 | rod lengths keep $2.3\cdot10^{-15}$ |
| crane (21.9) | 8 | 16 | 0 | tip frequency 4.629 against $\sqrt{g/\delta}=4.639$ |
| spinning top (21.10) | 3 | 0 | 6 | precession 1.087/0.981 and 0.502/0.490; relative energy change $7.4\cdot10^{-5}$ to $6.2\cdot10^{-4}$ |

Rods hold their length to round-off at the price of one extra unknown $\lambda$ per rod and a Newton solve in every step; springs need no extra unknown but are never exactly rigid and force explicit methods to small steps (21.7).
