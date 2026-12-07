"""Plot the CSV output from ch20_orbit. Run from its output directory."""
from common import finish, np, page, read

fig, axes = page("Adaptive Arenstorf orbit", 1, 2)
data = read("orbit")
axes[0].plot(data["x"], data["y"])
axes[0].set(xlabel="x (Earth–Moon distances)", ylabel="y", aspect="equal")
axes[1].semilogy(data["t"][1:], data["h"][1:])
axes[1].set(xlabel="Time (model units)", ylabel="Accepted step")
finish(fig, "ch20-orbit.png")
