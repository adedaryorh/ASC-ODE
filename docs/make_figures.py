"""Extract the figures of the documentation from the outputs of notebook/ODE_exercises.ipynb.

Usage (from the docs folder):  python make_figures.py
Every entry is (cell index, first characters of the cell source, file name): the check of the source avoids
taking a wrong figure when cells are added to the notebook (then the index must be updated here).
"""
import base64
import sys
from pathlib import Path

import nbformat

NOTEBOOK = Path(__file__).resolve().parent.parent / "notebook" / "ODE_exercises.ipynb"
OUT = Path(__file__).resolve().parent / "pictures"

FIGURES = [
    (15, "# Source: lecture idea", "fig16_order.png"),
    (19, "# Source: our own addition (plot code), g(z)", "fig16_stability_regions.png"),
    (23, "# Source: lecture statement, our code. The oscillator", "fig16_oscillator.png"),
    (40, "# Source: our own experiment (idea from the exercise)", "fig17_explicit_euler_long.png"),
    (53, "# Source: our own experiment (idea from the exercise)", "fig17_implicit_euler_long.png"),
    (67, "# Source: our own experiment (stability function", "fig17_four_methods.png"),
    (73, "# Source: our code (plot)", "fig17_order_comparison.png"),
    (84, "# Source: our own experiment", "fig17_rc_stiff.png"),
    (88, "# Source: our own plot", "fig18_numdiff_error.png"),
    (110, "# Source: lecture exercise (plot), our code", "fig18_legendre.png"),
    (119, "# Source: our own experiment", "fig18_pendulum_angles.png"),
    (132, "# Source: our own plot", "fig19_orders_gauss_radau.png"),
    (142, "# Source: lecture exercise, our own experiment", "fig19_explicit_rk_orders.png"),
    (156, "# Source: lecture exercise, our own experiment", "fig20_tolerance.png"),
    (161, "# Source: lecture exercise, our own experiment", "fig20_arenstorf.png"),
    (173, "# Source: lecture exercise, our own experiment", "fig20_oregonator.png"),
    (184, "# Source: lecture statement (energy", "fig21_newmark_energy.png"),
    (193, "# Source: lecture exercise, our own experiment", "fig21_pendulum_1000_periods.png"),
    (202, "# Source: our own check of the lecture", "fig21_hanging_mass.png"),
    (213, "# Source: our own addition (physics), lecture method", "fig21_two_body_orbit.png"),
    (222, "# Source: lecture exercise, our own experiment", "fig21_pendulum_dae.png"),
    (234, "# Source: our own addition", "fig21_verlet_stability.png"),
    (241, "# Source: our own experiment (lecture exercise: replace", "fig21_rods_vs_springs.png"),
    (245, "# Source: our own experiment (lecture exercise: extend", "fig21_chain_of_rods.png"),
    (250, "# Source: our own experiment", "fig21_crane.png"),
    (254, "# Source: our own experiment", "fig21_spinning_top.png"),
]


def main():
    nb = nbformat.read(NOTEBOOK, 4)
    OUT.mkdir(exist_ok=True)
    for index, prefix, name in FIGURES:
        cell = nb.cells[index]
        if not cell.source.startswith(prefix):
            sys.exit(f"cell {index} does not start with {prefix!r}: update make_figures.py")
        images = [o.data["image/png"] for o in cell.outputs if o.output_type == "display_data" and "image/png" in o.data]
        if not images:
            sys.exit(f"cell {index} has no figure (run the notebook first)")
        (OUT / name).write_bytes(base64.b64decode(images[0]))
        print(f"{name}: cell {index}, {len(images[0]) * 3 // 4 // 1000} kB")


if __name__ == "__main__":
    main()
