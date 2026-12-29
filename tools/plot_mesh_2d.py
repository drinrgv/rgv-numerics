"""Plot a Cartesian FVM mesh exported at unit depth.

Example: python tools/plot_mesh_2d.py results/mesh2d.csv --cells --faces --numbering
"""

import argparse
import csv

import matplotlib.pyplot as plt
import numpy as np


def read_mesh(path):
    groups = {"cell": [], "xFace": [], "yFace": []}
    with open(path, newline="", encoding="utf-8-sig") as file:
        reader = csv.DictReader(file, skipinitialspace=True)
        if not {"type", "id", "x", "y", "area"}.issubset(reader.fieldnames or []):
            raise ValueError("Expected CSV columns type,id,x,y,area")

        for row in reader:
            kind = row["type"]
            if kind not in groups:
                raise ValueError(f"Line {reader.line_num}: unknown type {kind!r}")
            try:
                index = int(row["id"])
                x, y = float(row["x"]), float(row["y"])
                length = 0.0 if kind == "cell" else float(row["area"])
            except (TypeError, ValueError) as error:
                raise ValueError(f"Line {reader.line_num}: invalid numeric field") from error
            if not np.isfinite([x, y, length]).all() or (kind != "cell" and length <= 0):
                raise ValueError(f"Line {reader.line_num}: check coordinates and face area")
            groups[kind].append((index, x, y, length))

    for kind, rows in groups.items():
        if not rows:
            raise ValueError(f"No {kind} rows found")
    return groups


def plot_mesh(groups, args):
    fig, ax = plt.subplots(figsize=(10, 6))
    for kind, rows in groups.items():
        ids, xs, ys, lengths = zip(*rows)
        x, y = np.asarray(xs), np.asarray(ys)
        half = np.asarray(lengths) / 2

        # At unit depth the exported face area equals the segment length.
        if kind == "xFace":
            ax.vlines(x, y - half, y + half, color="#334155", linewidth=1)
            label, color, prefix = "Vertical faces", "#c2410c", "x"
        elif kind == "yFace":
            ax.hlines(y, x - half, x + half, color="#334155", linewidth=1)
            label, color, prefix = "Horizontal faces", "#087755", "y"
        else:
            label, color, prefix = "Cell centers", "#1d4ed8", ""

        show = args.cells if kind == "cell" else args.faces
        if show:
            ax.scatter(x, y, s=22, color=color, label=label, zorder=3)
        if args.numbering and (show or (kind == "cell" and not args.faces)):
            for index, px, py in zip(ids, x, y):
                ax.annotate(f"{prefix}{index}", (px, py), xytext=(4, 4),
                            textcoords="offset points", color=color, fontsize=9)

    ax.set(title=args.title, xlabel=args.xlabel, ylabel=args.ylabel, aspect="equal")
    ax.margins(0.08)
    if args.cells or args.faces:
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3)
    fig.tight_layout()
    return fig


def main():
    parser = argparse.ArgumentParser(description="Plot a unit-depth Cartesian FVM mesh.")
    parser.add_argument("file", help="CSV with type,id,x,y,area columns")
    parser.add_argument("--cells", action="store_true", help="Mark cell centers")
    parser.add_argument("--faces", action="store_true", help="Mark face centers")
    parser.add_argument("--numbering", action="store_true",
                        help="Label selected centers (cell IDs by default, x/y prefixes for faces)")
    parser.add_argument("--title", default="RGV Numerics – 2D finite volume mesh")
    parser.add_argument("--xlabel", default="x [m]")
    parser.add_argument("--ylabel", default="y [m]")
    parser.add_argument("--save", help="Save the plot to a file instead of opening a window")
    args = parser.parse_args()

    try:
        groups = read_mesh(args.file)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))

    fig = plot_mesh(groups, args)
    if args.save:
        fig.savefig(args.save, dpi=300, bbox_inches="tight")
    else:
        plt.show()


if __name__ == "__main__":
    main()
