"""Shared helpers for exercise plots. Requires NumPy and Matplotlib."""
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(name):
    return np.genfromtxt(name + ".csv", delimiter=",", names=True,
                         dtype=None, encoding="utf-8")


def group(data, field):
    for value in dict.fromkeys(data[field]):
        yield value, data[data[field] == value]


def page(title, rows, cols):
    fig, axes = plt.subplots(rows, cols, figsize=(10, 4 * rows),
                             squeeze=False, layout="constrained")
    fig.suptitle(title, fontsize=16)
    return fig, axes.flat


def finish(fig, filename):
    for axis in fig.axes:
        axis.grid(alpha=0.25)
        if axis.get_legend_handles_labels()[0]:
            axis.legend(fontsize=8)
    fig.savefig(filename, dpi=140)
    plt.close(fig)


def spring_comparison(title, counts, methods, filename):
    fig, axes = page(title, len(counts), 2)
    exact = np.linspace(0, 2 * np.pi, 400)
    for count in counts:
        motion, phase = next(axes), next(axes)
        motion.plot(exact, np.cos(exact), "k--", label="Exact")
        phase.plot(np.cos(exact), -np.sin(exact), "k--", label="Exact")
        for method, label in methods:
            trace = read(f"{method}_spring_{count}")
            motion.plot(trace["t"], trace["p"], label=label)
            phase.plot(trace["p"], trace["v"], label=label)
        motion.set(title=f"{count} steps per period", xlabel="Time", ylabel="Position")
        phase.set(xlabel="Position", ylabel="Velocity", aspect="equal")
    finish(fig, filename)
