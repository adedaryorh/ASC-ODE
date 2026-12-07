"""Run ch18 > ch18.csv, then plot from the CSV output directory."""
from common import finish, np, page, read

from common import group

fig, axes = page("Legendre polynomials and their AD derivatives", 1, 2)
value, derivative = axes
for degree, data in group(read("ch18"), "n"):
    value.plot(data["x"], data["P"], label=f"P{degree}")
    derivative.plot(data["x"], data["derivative"], label=f"P{degree}′")
value.set(xlabel="x", ylabel="Value")
derivative.set(xlabel="x", ylabel="Derivative")
finish(fig, "ch18-legendre.png")
