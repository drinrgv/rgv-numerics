import numpy as np
import matplotlib.pyplot as plt

# Load simulation data
data = np.genfromtxt(
    "results/solution.csv",
    delimiter=",",
    names=True
)

x = data["x"]
uh = data["u_fem"]
exact = data["u_exact"]
error = data["error"]

# Create figure
fig, (ax1, ax2) = plt.subplots(
    2, 1,
    figsize=(12, 8),
    sharex=True,
    height_ratios=[2, 1]
)

nodes = np.genfromtxt(
    "results/nodes.csv",
    delimiter=",",
    names=True
)

# FEM solution
ax1.plot(x, exact, color="black",
         linewidth=2, label="Analytical solution")

ax1.plot(x, uh, color="royalblue",
         linestyle="--", linewidth=2, label="FEM solution")

# Mesh nodes (100 samples per quadratic element)
ax1.scatter(
    nodes["x"],
    nodes["u"],
    color="crimson",
    s=30,
    zorder=5,
    label="Nodes"
)

ax1.set_ylabel("u(x)")
ax1.set_title("RGV Numerics | 1D Poisson Equation")
ax1.legend()
ax1.grid(alpha=0.25)

# Absolute error
ax2.plot(x, error, color="darkorange", linewidth=1.5)
ax2.fill_between(x, error, alpha=0.15, color="darkorange")

ax2.set_xlabel("x")
ax2.set_ylabel("Absolute error")
ax2.grid(alpha=0.25)
ax2.ticklabel_format(axis="y", style="scientific", scilimits=(0, 0))

# Element boundaries
for boundary in x[::100]:
    for ax in (ax1, ax2):
        ax.axvline(boundary, color="gray",
                   linestyle=":", alpha=0.5)

plt.tight_layout()
plt.savefig("results/solution.png", dpi=300)
plt.show()