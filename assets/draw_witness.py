"""Draw the extremal size-eight matrix and the two kinds of linear-term contributions."""

from itertools import product
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

ORDER = 8
FREE = {(1, 6), (3, 6), (2, 7), (1, 8), (3, 8)}  # One-based coordinates.
INK, BLUE, GREY = "#192738", "#205A80", "#626D78"
BLOCK = "#E0ECF4"
SOURCE = Path(__file__).resolve().parent


def matrix_entry(row, col):
    if col == row - 1:
        return 1
    return 2 if col - row in (1, 2, 6) else 0


def linear_contributions():
    totals = {}
    for length in range(2, ORDER + 1):
        for parts in product((1, 2, 3, 7), repeat=length):
            if sum(parts) != ORDER or parts.count(1) != 1:
                continue
            group = tuple(sorted(parts))
            orders, value = totals.get(group, (0, 0))
            totals[group] = (orders + 1, value + (-2) ** (length - 1))
    return totals


def draw_matrix(ax):
    ax.set(xlim=(-0.97, 7.8), ylim=(8.05, -1.12), aspect="equal")
    ax.axis("off")
    for row in range(1, ORDER + 1):
        for col in range(1, ORDER + 1):
            value = matrix_entry(row, col)
            x, y = col - 1, row - 1
            if (row, col) in FREE:
                assert value == 0
                ax.add_patch(Circle((x, y), 0.36, fill=False, color=BLUE, lw=0.85))
            ax.text(x, y, str(value), ha="center", va="center", fontsize=10.3,
                    color=INK if value or (row, col) in FREE else GREY,
                    fontweight="bold" if value == 2 else "normal")
    for x, offset in [(-0.62, 0.22), (7.62, -0.22)]:
        ax.plot([x + offset, x, x, x + offset], [-0.53, -0.53, 7.53, 7.53],
                color=INK, lw=1, solid_capstyle="butt", solid_joinstyle="miter")
    ax.text(-0.67, -0.98, "Witness matrix", va="bottom", fontsize=11, color=INK,
            fontweight="bold")


def example_blocks(ax, lengths, y):
    start = 0
    for part in lengths:
        x = start + 0.045
        ax.add_patch(Rectangle((x, y - 0.175), part - 0.09, 0.35,
                               edgecolor=BLUE, facecolor="white" if part == 1 else BLOCK,
                               lw=0.88))
        ax.text(start + part / 2, y, str(part), ha="center", va="center",
                color=INK, fontsize=10)
        start += part
    return start


def draw_compositions(ax):
    ax.set(xlim=(-0.05, 8.15), ylim=(0, 3.04))
    ax.axis("off")
    ax.text(0, 3.08, "Contributions to the linear coefficient", color=INK,
            fontsize=11, fontweight="bold", va="center")
    groups = linear_contributions()
    assert groups == {(1, 7): (2, -4), (1, 2, 2, 3): (12, -96)}
    for y, order in [(2.38, (7, 1)), (1.40, (2, 2, 3, 1))]:
        assert example_blocks(ax, order, y) == ORDER
        count, total = groups[tuple(sorted(order))]
        num_factors = len(order) - 1
        weight = "(-2)" if num_factors == 1 else rf"(-2)^{{{num_factors}}}"
        arithmetic = rf"${count}\,\mathrm{{orders}}\ \times\ {weight}={total}$"
        ax.text(0, y - 0.40, arithmetic, fontsize=10.2, va="center", color=INK)
    ax.plot([0, 7.95], [0.67, 0.67], color="#99A7B2", linewidth=0.72)
    ax.text(0, 0.35, r"$[x]\,\det(xI-H_8)=-4-96=\mathbf{-100}$",
            color=INK, fontsize=11.4, va="center")


def check_witness():
    # Encodings used by the independent exact verifier (bit 0 is the top row).
    masks = tuple(sum(1 << (i - 1) for i in range(1, j) if matrix_entry(i, j) == 2)
                  for j in range(1, ORDER + 1))
    assert masks == (0, 1, 3, 6, 12, 24, 49, 98)
    for choices in product((0, 1, 2), repeat=len(FREE)):
        entries = dict(zip(sorted(FREE), choices))
        constant, linear = [1], [0]
        for j in range(1, ORDER + 1):
            values = [entries.get((i, j), matrix_entry(i, j)) for i in range(1, j)]
            linear.append(constant[-1] - sum(v * linear[i] for i, v in enumerate(values)))
            constant.append(-sum(v * constant[i] for i, v in enumerate(values)))
        assert linear[-1] == -100


def main():
    check_witness()
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "mathtext.fontset": "dejavusans", "savefig.facecolor": "white"})
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.18, 2.96),
                                      gridspec_kw={"width_ratios": [0.96, 1.12]})
    fig.subplots_adjust(left=0.025, right=0.985, bottom=0.035, top=0.92, wspace=0.13)
    draw_matrix(left)
    draw_compositions(right)
    fig.savefig(SOURCE / "witness.pdf", bbox_inches="tight", pad_inches=0.075,
                metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(SOURCE / "witness.png", dpi=210, bbox_inches="tight", pad_inches=0.075)
    plt.close(fig)


if __name__ == "__main__":
    main()
