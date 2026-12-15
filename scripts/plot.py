import numpy as np
import matplotlib.pyplot as plt

# import C++ results
data = np.loadtxt("results/results.csv", delimiter=",", skiprows=1)

x = data[:, 0]
u = data[:, 1]

plt.scatter(x, u, label="Grid points")

plt.xlabel("x")
plt.ylabel("Du(x)")
plt.legend()
plt.grid()
plt.show()
