"""Run ch17_convergence > ch17_convergence.csv, then plot from the CSV output directory."""
from common import finish, np, page, read

from common import group

fig, axes = page("Spring convergence over one period", 1, 1)
axis = next(axes)
for method, data in group(read("ch17_convergence"), "method"):
    axis.loglog(data["h"], data["error"], ".-", label=method)
axis.set(xlabel="Step size", ylabel="Final state error")
finish(fig, "q4-spring-convergence.png")
