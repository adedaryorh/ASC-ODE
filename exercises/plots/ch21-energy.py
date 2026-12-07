"""Plot the CSV output from ch21_energy. Run from its output directory."""
from common import finish, np, page, read

fig, axes = page("Pendulum energy over 1,000 periods", 2, 1)
data = read("energy")
periods = data["t"] / (data["t"][-1] / 1000)
for method in ("explicit", "implicit", "cn", "verlet"):
    axes[0].plot(periods, data[method], label=method)
for method in ("cn", "verlet"):
    axes[1].plot(periods, data[method] - data[method][0], label=method)
axes[0].set(xlabel="Periods", ylabel="Energy")
axes[1].set(xlabel="Periods", ylabel="Energy change")
finish(fig, "ch21-energy.png")
