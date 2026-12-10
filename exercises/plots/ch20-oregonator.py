"""Plot the CSV output from ch20_oregonator. Run from its output directory."""
from common import finish, np, page, read

fig, axes = page("Oregonator concentrations with scaled error control", 2, 1)
for axis, method in zip(axes, ("explicit", "implicit")):
    data = read("chem_" + method)
    for species in data.dtype.names[1:]:
        axis.semilogy(data["t"], data[species], label=species)
    axis.set(xlabel="Time", ylabel="Concentration", title=method)
finish(fig, "ch20-oregonator.png")
