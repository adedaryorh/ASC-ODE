"""Run ch19 > ch19.csv, then plot from the CSV output directory."""
from common import finish, group, page, read

fig, axes = page("Runge–Kutta convergence and the roundoff floor", 1, 2)
axes = list(axes)
for method, data in group(read("ch19"), "method"):
    panels = axes if method == "rk4" else [axes[int(method.startswith("radau"))]]
    for axis in panels:
        axis.loglog(data["h"], data["error"], ".-", label=method)
for axis, title in zip(axes, ("Gauss–Legendre vs. RK4", "Radau IIA vs. RK4")):
    axis.set(title=title, xlabel="Step size", ylabel="Final state error")
finish(fig, "ch19-runge-kutta.png")
