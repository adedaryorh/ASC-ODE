# Interactive 3D views

*Source: our own addition (animations written by `helpers.write_orbit_html` in the notebook, three.js from a CDN, so an internet connection is needed). Each view is a motion computed with the C++ library and
saved as a stand-alone html file; drag with the mouse to turn the view, scroll to zoom. The files are in `docs/visualizations/`.*

## Two masses turning around each other (21.6)

One spring (stiffness 10, rest length 1) stretched to 1.5, opposite velocities tilted by $25^\circ$ out of the plane. The distance stays 1.5, the energy and the angular momentum are kept to round-off ($10^{-14}$).

```{iframe} visualizations/rotating_pair.html
:width: 100%
:height: 450px
```

## Chain of 6 rods (21.8)

Distance constraints (Lagrange parameters), every rod keeps its length 1 to $2\cdot10^{-15}$.

```{iframe} visualizations/chain.html
:width: 100%
:height: 450px
```

## Crane (21.9)

A truss of springs with a heavy load at the tip; the tip vibrates with $\omega\approx\sqrt{g/\delta}$.

```{iframe} visualizations/crane.html
:width: 100%
:height: 450px
```

## Spinning top (21.10)

Three masses and six distance constraints with a fixed pivot; the animation is slowed down 3 times, and the axis precesses.

```{iframe} visualizations/spinning_top.html
:width: 100%
:height: 450px
```

If a view stays empty, open the html file directly in the browser (it needs the three.js library from the internet).
