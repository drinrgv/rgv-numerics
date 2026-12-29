import matplotlib.pyplot as plt
import pandas as pd

df = pd.read_csv("results/mesh2d.csv")

cells = df[df["type"] == "cell"]
xFaces = df[df["type"] == "xFace"]
yFaces = df[df["type"] == "yFace"]

fig, ax = plt.subplots(figsize=(12, 8))

# Vertical faces
for face in xFaces.itertuples():
    ax.vlines(
        face.x,
        face.y - face.area / 2,
        face.y + face.area / 2,
        color="black",
        linewidth=1
    )

# Horizontal faces
for face in yFaces.itertuples():
    ax.hlines(
        face.y,
        face.x - face.area / 2,
        face.x + face.area / 2,
        color="black",
        linewidth=1
    )

# Cell centers
ax.scatter(
    cells.x, cells.y,
    color="royalblue",
    s=40,
    label="Cell centers",
    zorder=3
)

# Face centers
ax.scatter(
    xFaces.x, xFaces.y,
    color="red",
    s=25,
    label="Vertical faces",
    zorder=3
)

ax.scatter(
    yFaces.x, yFaces.y,
    color="green",
    s=25,
    label="Horizontal faces",
    zorder=3
)

# Cell numbering
for cell in cells.itertuples():
    ax.annotate(
        str(cell.id),
        (cell.x, cell.y),
        xytext=(6, 6),
        textcoords="offset points",
        fontsize=11,
        color="royalblue"
    )

ax.set_aspect("equal")
ax.set_xlabel("x [m]")
ax.set_ylabel("y [m]")
ax.set_title("RGV Numerics – 2D Finite Volume Mesh")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=3)

plt.tight_layout()
plt.show()