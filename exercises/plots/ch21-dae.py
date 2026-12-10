"""Plot the CSV output from ch21_dae. Run from its output directory."""
from common import finish, np, page, read

fig, axes = page("Generalized-alpha pendulum damping comparison", 2, 1)
for name, rho in (("dae_1", "1.0"), ("dae_08", "0.8")):
    data = read(name)
    for axis, column in zip(axes, ("c0", "lambda0")):
        axis.plot(data["t"], data[column], label=f"ρ∞ = {rho}")
axes[0].set(xlabel="Time", ylabel="Squared length residual")
axes[1].set(xlabel="Time", ylabel="Lagrange multiplier")
finish(fig, "ch21-dae.png")
