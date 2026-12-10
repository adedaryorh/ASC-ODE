"""Plot the CSV output from ch17_circuit. Run from its output directory."""
from common import finish, np, page, read

fig, axes = page("RC circuit voltage under sinusoidal forcing", 2, 3)
for rc in (1, 0.0001):
    for steps in (100, 1000, 2000):
        axis = next(axes)
        for method in ("explicit", "implicit", "midpoint", "cn"):
            data = read(f"{method}_rc_{rc:.6f}_{steps}")
            axis.plot(data["t"], data["voltage"], label=method)
        axis.plot(data["t"], data["exact"], "k--", label="exact")
        if rc < 1 and steps == 100:
            axis.set_yscale("symlog", linthresh=1)
        axis.set(xlabel="Time (s)", ylabel="Voltage (V)", title=f"RC={rc:g} s, N={steps}")
finish(fig, "ch17-circuit.png")
