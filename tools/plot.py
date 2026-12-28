import argparse
import numpy as np
import matplotlib.pyplot as plt

parser = argparse.ArgumentParser()

parser.add_argument("file")
parser.add_argument("--title", default="Numerical solution")
parser.add_argument("--xlabel", default=None)
parser.add_argument("--ylabel", default="Value")
parser.add_argument("--save", default=None)

args = parser.parse_args()

data = np.genfromtxt(
    args.file,
    delimiter=",",
    names=True,
    ndmin=1
)

columns = data.dtype.names
x = data[columns[0]]

fig, ax = plt.subplots(figsize=(10, 6))

for column in columns[1:]:
    ax.plot(x, data[column], marker="o", label=column)

ax.set_title(args.title)
ax.set_xlabel(args.xlabel or columns[0])
ax.set_ylabel(args.ylabel)

ax.grid(True, alpha=0.3)
ax.legend()

fig.tight_layout()

if args.save:
    fig.savefig(args.save, dpi=300)

plt.show()
