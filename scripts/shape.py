import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("./results/shape.csv", delimiter=",", skiprows=1)

xi = data[:,0]
N = data[:,1:]

n = N.shape[1]
p = n - 1

for i in range(n):
    plt.plot(xi, N[:, i], label=f"$N_{{{i}}}$")

plt.xlabel(r"$\xi$")
plt.ylabel(r"$N_i(\xi)$")
plt.title(f"Lagrange Shape Functions (p = {p})")

plt.legend()
plt.grid(True)
plt.show()