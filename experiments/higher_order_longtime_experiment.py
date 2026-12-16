# Experiment by Dominik Josic: long-time behaviour (amplitude and phase) of
# higher-order methods for the mass-spring system m=k=1, y0=(1,0):
# RK4, Gauss-Legendre (s=2), Radau IIA (s=2) and Stoermer-Verlet.
# Run: python3 higher_order_longtime_experiment.py -> creates higher_order_longtime.png, higher_order_table.txt
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Aode = np.array([[0.0, 1.0], [-1.0, 0.0]])   # y = (x, v), x' = v, v' = -x
s3 = np.sqrt(3.0)
tableaus = {
    "RK4 (explicit)": (np.array([[0, 0, 0, 0], [0.5, 0, 0, 0], [0, 0.5, 0, 0], [0, 0, 1, 0]]),
                       np.array([1/6, 1/3, 1/3, 1/6])),
    "Gauss-Legendre s=2": (np.array([[0.25, 0.25 - s3/6], [0.25 + s3/6, 0.25]]),
                           np.array([0.5, 0.5])),
    "Radau IIA s=2": (np.array([[5/12, -1/12], [0.75, 0.25]]),
                      np.array([0.75, 0.25])),
}

def rk_step_matrix(A, b, tau):
    # linear problem: stages k_j = Aode (y + tau sum_l A_jl k_l)  -> solve one linear system
    s = len(b)
    n = 2
    K = np.eye(s * n) - tau * np.kron(A, Aode)
    rhs = np.kron(np.ones((s, 1)), Aode)          # maps y -> (Aode y, ..., Aode y)
    Kmap = np.linalg.solve(K, rhs)                # stages as linear map of y
    M = np.eye(n) + tau * np.kron(b.reshape(1, -1), np.eye(n)) @ Kmap
    return M

def verlet_step_matrix(tau):
    # velocity Verlet for x'' = -x
    # v_half = v - tau/2 x ; x_new = x + tau v_half ; v_new = v_half - tau/2 x_new
    M1 = np.array([[1, 0], [-tau/2, 1]])
    M2 = np.array([[1, tau], [0, 1]])
    return M1 @ M2 @ M1

methods = list(tableaus) + ["Stoermer-Verlet"]

def step_matrix(m, tau):
    if m == "Stoermer-Verlet":
        return verlet_step_matrix(tau)
    A, b = tableaus[m]
    return rk_step_matrix(A, b, tau)

periods = 100
lines = []
phase_err = {m: [] for m in methods}
amp_dev = {m: [] for m in methods}
taus = []
for N_per in [8, 16, 32, 64, 128]:
    tau = 2*np.pi/N_per
    taus.append(tau)
    N = periods*N_per
    for m in methods:
        M = step_matrix(m, tau)
        y = np.array([1.0, 0.0])
        total = 0.0
        rmax = rmin = 1.0
        for _ in range(N):
            ynew = M @ y
            total += -np.arctan2(y[0]*ynew[1] - y[1]*ynew[0], y @ ynew)
            y = ynew
            r = np.hypot(*y)
            rmax, rmin = max(rmax, r), min(rmin, r)
        perr = total - N*tau
        r_end = np.hypot(*y)
        phase_err[m].append(abs(perr))
        amp_dev[m].append(max(abs(rmax-1), abs(rmin-1)))
        lines.append(f"{N_per:4d} {m:20s} radius_end={r_end:.10f} max|r-1|={max(abs(rmax-1),abs(rmin-1)):.3e} phase_err={perr:+.4e}")
with open("higher_order_table.txt", "w") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))

taus = np.array(taus)
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
mk = {"RK4 (explicit)": "o-", "Gauss-Legendre s=2": "d-", "Radau IIA s=2": "s-", "Stoermer-Verlet": "^-"}
for m in methods:
    axs[0].loglog(taus, np.maximum(amp_dev[m], 1e-16), mk[m], label=m)
    axs[1].loglog(taus, phase_err[m], mk[m], label=m)
axs[0].set_title("max |radius - 1| over 100 periods")
axs[1].set_title("|phase error| after 100 periods [rad]")
for ax in axs:
    ax.set_xlabel(r"time-step $\tau$")
    ax.grid(True, which="both", alpha=0.3)
axs[0].legend(fontsize=8)
fig.tight_layout()
fig.savefig("higher_order_longtime.png", dpi=130)
