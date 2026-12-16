# Installation and running

*Lecture section 14 (getting the code and building it).*

## Requirements

- a C++ compiler with C++20 (GCC 11 or newer, or Clang), CMake 3.20 or newer,
- Python 3.8 or newer with `pybind11` (for the module `mass_spring` of section 21),
- for the notebook: `numpy`, `matplotlib`, `jupyter`, `ipywidgets` and `pythreejs`.

## Build

The library `nanoblas` (vectors and matrices) is a git submodule, so clone with `--recurse-submodules`:

```bash
git clone --recurse-submodules https://github.com/adedaryorh/ASC-ODE.git
cd ASC-ODE

cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
```

## Run the programs

Every program is a small test with printed numbers; the results are explained in the pages of the sections.

| Program | Section | What it does |
|---|---|---|
| `build/test_ode`, `build/test_rc` | 17 | explicit, implicit Euler, improved Euler, Crank-Nicolson; the RC circuit |
| `build/demo_autodiff`, `build/test_ad`, `build/test_pendulum`, `build/test_legendre` | 18 | automatic differentiation, the pendulum, Legendre polynomials |
| `build/test_rk`, `build/test_gauss`, `build/test_erk` | 19 | Gauss and Radau Runge-Kutta methods, explicit Runge-Kutta |
| `build/test_adaptive`, `build/test_embedded`, `build/test_pair`, `build/test_arenstorf`, `build/test_oregonator` | 20 | automatic step-size control, the Arenstorf orbit, the Oregonator |
| `build/test_newmark`, `build/test_verlet`, `build/test_pendulum_dae` | 21 | Newmark, Störmer-Verlet, the pendulum as DAE |
| `build/mechsystem/test_mss_deriv`, `build/mechsystem/test_verlet_chain`, `build/mechsystem/test_constraints` | 21 | exact derivative, stability limit of Verlet, distance constraints |

The mass-spring system is also available from Python (module `mass_spring` in `build/mechsystem`):

```python
import sys
sys.path.append('build/mechsystem')
from mass_spring import *

mss = MassSpringSystem3d()
mss.gravity = (0, 0, -9.81)
mA = mss.add(Mass(1, (1, 0, 0)))
f1 = mss.add(Fix((0, 0, 0)))
mss.add(Spring(1, 10, (f1, mA)))
mss.simulate(0.1, 10)
print(mss.getState())
```

## The notebook

All experiments of sections 17 to 21 are in `notebook/ODE_exercises.ipynb`. Create a Python environment, build the library first
(the notebook runs the programs from `build/`), and start Jupyter:

```bash
python -m venv venv && source venv/bin/activate
pip install numpy matplotlib jupyter ipywidgets pythreejs
jupyter lab notebook/ODE_exercises.ipynb
```

## Build this documentation

```bash
pip install "jupyter-book>=2"
cd docs
jupyter-book start          # live preview in the browser
jupyter-book build --html   # the site is written to docs/_build/html
```
