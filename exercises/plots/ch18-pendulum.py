"""Run ch18_pendulum > ch18_pendulum.csv, then plot from the CSV output directory."""
from common import finish, np, page, read

fig, axes = page("Pendulum Jacobian from automatic differentiation", 1, 1)
axis = next(axes)
data = read("ch18_pendulum")
axis.plot(data["angle"], data["exact"], label="Analytic")
axis.plot(data["angle"][::10], data["ad"][::10], "o", label="AutoDiff")
axis.set(xlabel="Angle (rad)", ylabel="Derivative of acceleration with respect to angle")
finish(fig, "ch18-pendulum.png")
