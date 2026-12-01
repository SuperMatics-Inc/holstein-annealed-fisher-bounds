from pathlib import Path
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
ZETA3 = 1.2020569031595942854


HERE = Path(__file__).resolve().parent
BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
VERMILION = "#D55E00"
INK = "#333333"
PALE_BLUE = "#EAF3F8"
PALE_ORANGE = "#FBF3E3"
PALE_GREEN = "#EAF5F1"


def setup_style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.labelsize": 10,
        "axes.titlesize": 11,
        "axes.edgecolor": INK,
        "axes.linewidth": 0.8,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.08,
    })


def save_both(fig, stem):
    fig.savefig(HERE / f"{stem}.pdf")
    fig.savefig(HERE / f"{stem}.png", dpi=180)
    plt.close(fig)


def draw_box(ax, xy, width, height, face, title, body):
    x, y = xy
    box = FancyBboxPatch(
        (x, y), width, height,
        boxstyle="round,pad=0.02,rounding_size=0.06",
        linewidth=1.2, edgecolor=INK, facecolor=face,
    )
    ax.add_patch(box)
    ax.text(x + width / 2, y + height * 0.69, title,
            ha="center", va="center", fontsize=10, fontweight="bold")
    ax.text(x + width / 2, y + height * 0.37, body,
            ha="center", va="center", fontsize=8.4, linespacing=1.35)


def proof_route():
    fig, ax = plt.subplots(figsize=(8.2, 4.15))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5.4)
    ax.axis("off")

    w, h, y = 2.75, 1.55, 3.15
    xs = [0.25, 3.62, 6.99]
    draw_box(ax, (xs[0], y), w, h, PALE_BLUE,
             "Static phonon mode",
             r"Average with $p_0(b_0)$" + "\nFisher bound on response")
    draw_box(ax, (xs[1], y), w, h, PALE_GREEN,
             "One dynamic contraction",
             r"Normalized-minor Ward bound" + "\ncontrols the first derivative")
    draw_box(ax, (xs[2], y), w, h, PALE_ORANGE,
             "First-order result",
             r"$\mathbb{E}_0|\Delta S^{(1)}|$" + "\n" + r"$\leq C_1^{\mathrm{phys}}(\Omega/\tau)^2$")
    for left, right in [(xs[0] + w, xs[1]), (xs[1] + w, xs[2])]:
        ax.add_patch(FancyArrowPatch((left + 0.08, y + h / 2),
                                     (right - 0.08, y + h / 2),
                                     arrowstyle="-|>", mutation_scale=12,
                                     linewidth=1.4, color=BLUE))

    ax.text(5, 2.48, "Why this does not yet give a ceiling for the full pair structure factor",
            ha="center", va="center", fontsize=10, fontweight="bold", color=VERMILION)
    notes = [
        (0.42, "Second derivative", r"clean 2D metal: $\tau^{-2}$"),
        (3.74, "Reweighting", r"synthetic mixture: $V(\Omega/\tau)^2$"),
        (7.08, "Dressed response", "comparison with static response\nremains open"),
    ]
    for x, head, text in notes:
        ax.text(x + 1.2, 1.45, head, ha="center", va="center",
                fontsize=9, fontweight="bold", color=VERMILION)
        ax.text(x + 1.2, 0.97, text, ha="center", va="center", fontsize=8.4)
    ax.text(5, 0.28,
            "These are scoped mathematical bounds and obstructions, not a measured transition or a proof that every route fails.",
            ha="center", va="center", fontsize=8.2, color=INK)
    fig.tight_layout()
    save_both(fig, "holstein_setup")


def one_contraction_bound():
    coefficient = 1 / 24 + ZETA3 / (8 * math.pi**3)
    ratios = [2 * i / 400 for i in range(401)]
    bound = [coefficient * r * r for r in ratios]

    fig, ax = plt.subplots(figsize=(6.6, 3.9))
    ax.plot(ratios, bound, color=BLUE, linewidth=2.5,
            label=r"$C_1^{\mathrm{phys}}(\Omega/\tau)^2$")
    ax.fill_between(ratios, bound, color=PALE_BLUE, alpha=0.9)
    ax.set_xlim(0, 2)
    ax.set_ylim(0, max(bound) * 1.12)
    ax.set_xlabel(r"Dimensionless phonon-to-temperature ratio $\Omega/\tau$")
    ax.set_ylabel(r"Right-hand side bounding $\mathbb{E}_0|\Delta S^{(1)}|$")
    ax.grid(axis="y", color="#D6D6D6", linewidth=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=False, loc="upper left")
    ax.text(0.99, 0.04,
            "Formula evaluation only; not a measured or simulated structure factor",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8,
            color=INK)
    fig.tight_layout()
    save_both(fig, "pair_bounds")


if __name__ == "__main__":
    setup_style()
    proof_route()
    one_contraction_bound()
