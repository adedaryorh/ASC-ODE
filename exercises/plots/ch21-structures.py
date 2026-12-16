"""Plot the CSV output from ch21. Run from its output directory."""
from common import finish, np, page, read

fig, axes = page("Mechanical structures", 2, 2)
for axis, name in zip(axes, ("chain2", "chain4", "crane", "top")):
    data = read(name)
    dim = 3 if name == "top" else 2
    count = sum(field.startswith("x") for field in data.dtype.names) // dim
    for mass in range(count):
        axis.plot(data[f"x{dim * mass}"], data[f"x{dim * mass + 1}"], label=f"Mass {mass + 1}")
    axis.set(title=name, xlabel="x", ylabel="y", aspect="equal")
finish(fig, "ch21-structures.png")
