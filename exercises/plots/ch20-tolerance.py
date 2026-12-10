"""Run ch20 > ch20.csv, then plot from the CSV output directory."""
from common import finish, np, page, read

fig, axes = page("Adaptive Bogacki–Shampine on the unit spring", 1, 2)
data = read("ch20")
axes[0].loglog(data["tolerance"], data["error"], "o-")
axes[1].loglog(data["tolerance"], data["steps"], "o-")
axes[0].set(xlabel="Absolute tolerance", ylabel="Final state error")
axes[1].set(xlabel="Absolute tolerance", ylabel="Accepted steps")
finish(fig, "ch20-tolerance.png")
