"""Small helpers for the ODE notebook: build the C++ programs, run them with inputs, read the numbers back.

The C++ programs print numbers in columns (for example: time, position, velocity). `run` returns them as a
numpy array, one row per printed line, so a notebook cell can plot them or compute errors.
"""
import subprocess
import tempfile
from pathlib import Path

import numpy as np

# repository root = the folder above notebook/
ROOT = Path(__file__).resolve().parent.parent
BUILD = ROOT / "build"
# the programs write an output file into their working directory; a temp folder on the Linux disk is much faster than the Windows disk
RUNDIR = Path(tempfile.gettempdir())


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
    r = subprocess.run([str(exe), *map(str, args)], capture_output=True, text=True, cwd=RUNDIR)
    if r.returncode != 0:
        raise RuntimeError(f"{program} {' '.join(map(str, args))} failed:\n{r.stderr or r.stdout}")
    rows = []
    for line in r.stdout.splitlines():
        try:
            rows.append([float(x) for x in line.split()])
        except ValueError:
            pass  # skip text lines such as headers
    return np.array(rows)


def solve(problem, method, steps, tend, param=1.0):
    """Run build/ode_experiment (the lecture's time steppers) and return (data, seconds).

    data has one row per time point: t, then the state. seconds = time used for the time stepping only."""
    exe = BUILD / "ode_experiment"
    r = subprocess.run([str(exe), problem, method, str(steps), repr(float(tend)), repr(float(param))],
                       capture_output=True, text=True, cwd=RUNDIR)
    if r.returncode != 0:
        raise RuntimeError(f"ode_experiment {problem} {method} failed:\n{r.stderr or r.stdout}")
    seconds = float(r.stderr.split("# seconds")[1].split()[0])
    return np.array([[float(x) for x in line.split()] for line in r.stdout.splitlines()]), seconds


def observed_order(taus, errors):
    """p = log2(e(tau) / e(tau/2)) for consecutive step sizes where tau is halved each time."""
    errors = np.asarray(errors, dtype=float)
    return np.log2(errors[:-1] / errors[1:])


def excerpt(path, chunks, who, after=None, rev=None):
    """Print a reference to a source file and only the lines that carry the idea.

    path:   file relative to the repository root, for example 'src/timestepper.hpp'
    chunks: list of (start, end) texts; each chunk is the part of the file from `start` up to (not including) `end`.
            The chunks are searched one after the other, so the same text can start two different chunks.
    who:    'lecturer' or 'ours', printed in the reference line
    after:  optional text; the search for the first chunk starts there (for example 'class ImprovedEuler')
    rev:    optional git commit; then the file is read as it was in that commit (the text then stays the same later)
    """
    if rev:
        text = subprocess.run(['git', 'show', f'{rev}:{path}'], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    else:
        text = (ROOT / path).read_text()
    pos = text.index(after) if after else 0
    print(f"// Full code: {path}  ({who}{', commit ' + rev if rev else ''})")
    for k, (start, end) in enumerate(chunks):
        a = text.index(start, pos)
        b = text.index(end, a + len(start)) if end else len(text)
        print(text[a:b].rstrip())
        if k < len(chunks) - 1:
            print("  // ...")
        pos = b


def excerpt_lines(path, pattern, who):
    """Print a reference to a source file and only the lines that match the regular expression `pattern`."""
    import re
    print(f"// Full code: {path}  ({who}), lines containing '{pattern}':")
    for line in (ROOT / path).read_text().splitlines():
        if re.search(pattern, line):
            print(line)
