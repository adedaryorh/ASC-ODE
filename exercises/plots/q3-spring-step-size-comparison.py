"""Plot the CSV output from ch17_steps. Run from its output directory."""
from common import finish, np, page, read

fig, axes = page("Spring motion at different step counts", 2, 3)
axes = list(axes)
methods = {
    "explicit": "Explicit Euler",
    "implicit": "Implicit Euler",
    "midpoint": "Improved Euler",
    "cn": "Crank–Nicolson",
}
exact = np.linspace(0, 2 * np.pi, 400)
for steps, axis in zip((16, 32, 128), axes[:3]):
    axis.plot(np.cos(exact), -np.sin(exact), "k--", label="Exact")
    for method, label in methods.items():
        trace = read(f"{method}_phase_{steps}")
        axis.plot(trace["p"], trace["v"], label=label)
    axis.set(title=f"{steps} steps per period", xlabel="Position", ylabel="Velocity",
             xlim=(-2.2, 3.2), ylim=(-2.0, 3.2), aspect="equal")

for steps, axis in zip((32, 128), axes[3:5]):
    for method, label in methods.items():
        trace = read(f"{method}_long_{steps}")
        axis.semilogy(trace["t"] / (2 * np.pi), np.hypot(trace["p"], trace["v"]),
                      label=label)
    axis.set(title=f"Amplitude at {steps} steps per period", xlabel="Periods",
             ylabel="Amplitude")
axes[5].set_visible(False)
finish(fig, "q3-spring-step-size-comparison.png")
