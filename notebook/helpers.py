"""Small helpers for the ODE notebook: build the C++ programs, run them with inputs, read the numbers back.

The C++ programs print numbers in columns (for example: time, position, velocity). `run` returns them as a
numpy array, one row per printed line, so a notebook cell can plot them or compute errors.
"""
import subprocess
from pathlib import Path

import numpy as np

# repository root = the folder above notebook/
ROOT = Path(__file__).resolve().parent.parent
BUILD = ROOT / "build"


def build():
    """Compile everything with CMake. Raises an error with the compiler messages if it fails."""
    if not BUILD.exists():
        subprocess.run(["cmake", "-S", str(ROOT), "-B", str(BUILD)], check=True, capture_output=True, text=True)
    r = subprocess.run(["cmake", "--build", str(BUILD), "-j4"], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("build failed:\n" + "\n".join((r.stdout + r.stderr).splitlines()[-40:]))
    return "build ok"


def run(program, *args):
    """Run build/<program> with the given inputs and return its printed numbers as a 2D numpy array."""
    exe = BUILD / program
    r = subprocess.run([str(exe), *map(str, args)], capture_output=True, text=True, cwd=BUILD)
    if r.returncode != 0:
        raise RuntimeError(f"{program} {' '.join(map(str, args))} failed:\n{r.stderr or r.stdout}")
    rows = []
    for line in r.stdout.splitlines():
        try:
            rows.append([float(x) for x in line.split()])
        except ValueError:
            pass  # skip text lines such as headers
    return np.array(rows)


def observed_order(taus, errors):
    """p = log2(e(tau) / e(tau/2)) for consecutive step sizes where tau is halved each time."""
    errors = np.asarray(errors, dtype=float)
    return np.log2(errors[:-1] / errors[1:])
