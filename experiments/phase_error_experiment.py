# Experiment by Dominik Josic: phase (frequency) error of the time-stepping methods
# for the mass-spring system m=k=1, y0=(1,0).
# Run: python3 phase_error_experiment.py  -> creates phase_error.png, phase_table.txt
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

A = np.array([[0.0, 1.0], [-1.0, 0.0]])
I2 = np.eye(2)

def step_matrix(method, tau):
    if method == "Explicit Euler":
        return I2 + tau * A
    if method == "Improved Euler":
        return I2 + tau * A @ (I2 + 0.5 * tau * A)
    if method == "Implicit Euler":
        return np.linalg.inv(I2 - tau * A)
    if method == "Crank-Nicolson":
        return np.linalg.inv(I2 - 0.5 * tau * A) @ (I2 + 0.5 * tau * A)

# predicted rotation angle per step = arg R(i tau)
theta = {
    "Explicit Euler": lambda t: np.arctan(t),
    "Improved Euler": lambda t: np.arctan2(t, 1 - t**2 / 2),
    "Implicit Euler": lambda t: np.arctan(t),
    "Crank-Nicolson": lambda t: 2 * np.arctan(t / 2),
}
methods = list(theta)
periods = 10
lines = []
taus, errs = [], {m: [] for m in methods}
for N_per in [16, 32, 64, 128, 256]:
    tau = 2 * np.pi / N_per
    N = periods * N_per
    taus.append(tau)
    for m in methods:
        M = step_matrix(m, tau)
        y = np.array([1.0, 0.0])
        total = 0.0
        for _ in range(N):
            ynew = M @ y
            # signed rotation angle of this step (clockwise motion: x'=v, v'=-x)
            ang = np.arctan2(y[0]*ynew[1] - y[1]*ynew[0], y @ ynew)
            total += -ang
            y = ynew
        exact = N * tau
        err = total - exact          # >0: numerical oscillation runs ahead
        pred = N * (theta[m](tau) - tau)
        errs[m].append(abs(err))
        lines.append(f"{N_per:4d} {m:16s} phase error after {periods} periods = {err:+.5f} rad (predicted {pred:+.5f})")
with open("phase_table.txt", "w") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))

taus = np.array(taus)
fig, ax = plt.subplots(figsize=(7, 4.2))
mk = {"Explicit Euler": "o-", "Improved Euler": "s-", "Implicit Euler": "x--", "Crank-Nicolson": "d-"}
for m in methods:
    ax.loglog(taus, errs[m], mk[m], label=m)
ax.loglog(taus, 2 * taus**2 * errs["Crank-Nicolson"][0] / (2 * taus[0]**2), "k:", label=r"slope 2 ($\sim\tau^2$)")
ax.set_xlabel(r"time-step $\tau$")
ax.set_ylabel("|phase error| after 10 periods [rad]")
ax.set_title("Mass-spring: phase error (m = k = 1)")
ax.grid(True, which="both", alpha=0.3)
ax.legend()
fig.tight_layout()
fig.savefig("phase_error.png", dpi=130)
