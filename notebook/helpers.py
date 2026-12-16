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


def mss_view(mss, width=600, height=400, radius=0.12):
    """pythreejs view of a MassSpringSystem3d (like the lecturer's mass_spring.ipynb):
    red spheres = masses, blue spheres = fixed points, cyan lines = springs, z axis up.
    Returns (renderer, update). Call update() after simulate() to move the picture."""
    from pythreejs import (Mesh, SphereBufferGeometry, MeshStandardMaterial, LineSegmentsGeometry, LineMaterial,
                           LineSegments2, AxesHelper, PerspectiveCamera, DirectionalLight, AmbientLight, Scene,
                           OrbitControls, Renderer)
    masses = [Mesh(SphereBufferGeometry(radius, 16, 16), MeshStandardMaterial(color='red'), position=tuple(m.pos))
              for m in mss.masses]
    fixes = [Mesh(SphereBufferGeometry(radius, 16, 16), MeshStandardMaterial(color='blue'), position=tuple(f.pos))
             for f in mss.fixes]

    def spring_positions():
        return [[mss[s.connectors[0]].pos, mss[s.connectors[1]].pos] for s in mss.springs]

    springs = LineSegments2(LineSegmentsGeometry(positions=spring_positions()), LineMaterial(linewidth=3, color='cyan'))
    camera = PerspectiveCamera(position=[4, 3, 3], up=[0, 0, 1], aspect=width / height)
    scene = Scene(children=[*masses, *fixes, springs, AxesHelper(1), camera,
                            DirectionalLight(position=[0, 10, 10]), AmbientLight()])
    renderer = Renderer(camera=camera, scene=scene, controls=[OrbitControls(controlling=camera)],
                        width=width, height=height)

    def update():
        for m, mesh in zip(mss.masses, masses):
            mesh.position = tuple(m.pos)
        springs.geometry = LineSegmentsGeometry(positions=spring_positions())

    return renderer, update


def write_orbit_html(path, frames, links, title, radius=0.1, fps=30):
    """Write a standalone html file (three.js from a CDN, no Python needed) that plays an animation:
    frames has the shape (number of frames, number of masses, 3), links is a list of pairs (i, j) drawn as lines."""
    import json
    data = json.dumps({"frames": np.round(np.asarray(frames), 5).tolist(), "links": links, "radius": radius, "fps": fps})
    page = """<!doctype html>
<html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title>
<style>html,body{margin:0;height:100%;background:#101018;color:#ddd;font-family:sans-serif}
#info{position:absolute;left:8px;top:6px;font-size:13px}</style>
<script type="importmap">{"imports":{"three":"https://cdn.jsdelivr.net/npm/three@0.160.0/build/three.module.js",
"three/addons/":"https://cdn.jsdelivr.net/npm/three@0.160.0/examples/jsm/"}}</script></head>
<body><div id="info">__TITLE__ (drag to rotate, wheel to zoom)</div>
<script type="module">
import * as THREE from 'three';
import {OrbitControls} from 'three/addons/controls/OrbitControls.js';
const D = __DATA__;
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(50, innerWidth / innerHeight, 0.1, 100);
camera.up.set(0, 0, 1); camera.position.set(3, 2.5, 2);
const renderer = new THREE.WebGLRenderer({antialias: true});
renderer.setSize(innerWidth, innerHeight); document.body.appendChild(renderer.domElement);
new OrbitControls(camera, renderer.domElement);
scene.add(new THREE.AmbientLight(0xffffff, 0.6));
const light = new THREE.DirectionalLight(0xffffff, 1.2); light.position.set(3, 5, 8); scene.add(light);
scene.add(new THREE.AxesHelper(1));
const balls = D.frames[0].map(() => { const m = new THREE.Mesh(new THREE.SphereGeometry(D.radius, 24, 16),
  new THREE.MeshStandardMaterial({color: 0xff4040})); scene.add(m); return m; });
const lines = D.links.map(() => { const g = new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3()]);
  const l = new THREE.Line(g, new THREE.LineBasicMaterial({color: 0x40e0e0})); scene.add(l); return l; });
function show(k) {
  const f = D.frames[k];
  balls.forEach((b, i) => b.position.set(f[i][0], f[i][1], f[i][2]));
  lines.forEach((l, n) => { const [i, j] = D.links[n];
    l.geometry.setFromPoints([new THREE.Vector3(...f[i]), new THREE.Vector3(...f[j])]); });
}
const t0 = performance.now();
renderer.setAnimationLoop(() => { show(Math.floor((performance.now() - t0) / 1000 * D.fps) % D.frames.length); renderer.render(scene, camera); });
addEventListener('resize', () => { camera.aspect = innerWidth / innerHeight; camera.updateProjectionMatrix(); renderer.setSize(innerWidth, innerHeight); });
</script></body></html>"""
    page = page.replace("__TITLE__", title).replace("__DATA__", data)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(page, encoding="utf-8")
