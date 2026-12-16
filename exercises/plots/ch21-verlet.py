"""Plot the CSV output from ch21_verlet. Run from its output directory."""
from common import finish, np, page, read

from common import group

fig, axes = page("Verlet stability of the highest-frequency chain mode", 1, 1)
axis = next(axes)
for size, data in group(read("verlet_stability"), "h"):
    axis.semilogy(data["step"], data["amplitude"], label=f"h = {size:.5f}")
axis.set(xlabel="Step number", ylabel="Maximum mass displacement")
finish(fig, "ch21-verlet.png")
