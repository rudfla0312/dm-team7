"""Figure: overall experimental pipeline (schematic, no data)."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import report_style as rs

SIZE = rs.FONT_SIZE


def block(ax, x, y, w, h, title, lines, edge=rs.GRAY):
    ax.add_patch(Rectangle((x, y), w, h, fill=False, ec=edge, lw=0.9))
    ax.text(x + w / 2, y + h - 0.1, title, ha="center", va="top", fontweight="bold")
    ax.text(x + w / 2, y + h - 0.38, "\n".join(lines), ha="center", va="top", linespacing=1.4)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", color="#555", lw=0.9,
                                                       shrinkA=0, shrinkB=0))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=Path("pipeline.png"))
    args = p.parse_args()
    rs.apply()
    fig, ax = plt.subplots(figsize=(6.5, 3.0))
    ax.set_xlim(0, 6.5); ax.set_ylim(0, 3.0); ax.axis("off")
    mid = 1.55
    block(ax, 0.00, mid - 0.7, 1.00, 1.4, "OptimusKG", ["v3.2", "190,939 nodes", "21.8M edges"])
    block(ax, 1.16, mid - 0.7, 1.20, 1.4, "Preprocessing",
          ["58,174 indications", "− 339 conflicts", "= 57,835 pairs", "+ gene relations"])
    block(ax, 2.52, mid - 0.7, 1.12, 1.4, "Common split", ["seed 42", "Train 35,068", "Val. 11,290", "Test 11,477"])
    methods = [("PPR", "random walk"), ("CBF", "gene similarity"), ("Louvain", "disease communities"),
               ("Truncated SVD", "low-rank matrix"), ("Popularity", "baseline")]
    h, gap, top = 0.5, 0.07, 2.98
    for i, (name, desc) in enumerate(methods):
        y = top - (i + 1) * h - i * gap
        base = name == "Popularity"
        ax.add_patch(Rectangle((3.86, y), 1.48, h, fill=False, ec=rs.GRAY if base else rs.BLUE, lw=0.9,
                               ls=(0, (3, 2)) if base else "-"))
        ax.text(4.60, y + h - 0.07, name, ha="center", va="top", fontweight="bold")
        ax.text(4.60, y + 0.06, desc, ha="center", va="bottom")
        arrow(ax, 3.64, mid, 3.86, y + h / 2)
        arrow(ax, 5.34, y + h / 2, 5.58, mid)
    block(ax, 5.58, mid - 0.7, 0.92, 1.4, "Evaluator", ["Recall@K", "NDCG@K", "Coverage"])
    arrow(ax, 1.00, mid, 1.16, mid)
    arrow(ax, 2.36, mid, 2.52, mid)
    ax.text(1.82, 0.42, "Settings chosen on Validation →\nrefit on Train + Validation →\nTest evaluated once",
            ha="center", va="center", style="italic", linespacing=1.4)
    fig.savefig(args.output)


if __name__ == "__main__":
    main()
