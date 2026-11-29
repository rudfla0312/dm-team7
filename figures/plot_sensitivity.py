"""Figure: PPR validation sensitivity to the move probability alpha and the drug-direction share b."""
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt

import report_style as rs

ALPHAS = [0.5, 0.65, 0.75, 0.8, 0.85, 0.9, 0.95]
BUDGETS = [0.5, 0.75, 0.9, 0.95]


def panel(ax, xs, recall, ndcg, selected, title, xlabel, reference=None):
    ax.plot(xs, recall, color=rs.BLUE, lw=1.6, marker="o", ms=4.5, mec="white", mew=0.8, label="Recall@10", zorder=3)
    ax.plot(xs, ndcg, color=rs.ORANGE, lw=1.6, ls="--", marker="s", ms=4.5, mec="white", mew=0.8,
            label="NDCG@10", zorder=3)
    i = xs.index(selected)
    for y in (recall[i], ndcg[i]):
        ax.plot([selected], [y], marker="o", ms=9, mfc="none", mec=rs.INK, mew=0.9, zorder=4)
    ax.annotate("selected", (selected, recall[i]), xytext=(0, 9), textcoords="offset points", ha="center")
    if reference is not None:
        ax.axhline(reference, color=rs.GRAY, lw=0.9, ls=":", zorder=1)
        ax.text(0.83, reference - 0.25, r"basic PPR NDCG@10 ($\alpha$ = 0.65)", color="#555", va="top", ha="center")
    ax.set_title(title, loc="left")
    ax.set_xlabel(xlabel)
    ax.set_xticks(xs, [f"{x:.2f}" for x in xs])
    rs.ygrid(ax)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True, help="ppr/results/validation_comparison.csv")
    p.add_argument("--output", type=Path, default=Path("ppr_sensitivity.png"))
    args = p.parse_args()
    rows = {r["setting"]: r for r in csv.DictReader(args.input.open(encoding="utf-8"))}
    get = lambda s, k: 100 * float(rows[s][k])
    basic = [f"basic_alpha_{a}" for a in ALPHAS]
    weighted = [f"weighted_alpha_0.65_budget_{b}" for b in BUDGETS]
    rs.apply()
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.7), sharey=True)
    panel(axes[0], ALPHAS, [get(s, "recall@10") for s in basic], [get(s, "ndcg@10") for s in basic], 0.65,
          "(a) Basic PPR", r"Move probability $\alpha$")
    panel(axes[1], BUDGETS, [get(s, "recall@10") for s in weighted], [get(s, "ndcg@10") for s in weighted], 0.95,
          r"(b) Relation-weighted PPR ($\alpha$ = 0.65)", r"Drug-direction share $b$",
          reference=get("basic_alpha_0.65", "ndcg@10"))
    axes[0].set_ylabel("Validation score (%)")
    axes[0].set_ylim(15.5, 26.5)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper right", ncol=2, bbox_to_anchor=(1.0, 1.04))
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(args.output)


if __name__ == "__main__":
    main()
