"""Figure: CBF Validation sensitivity (12 settings) and paired-bootstrap comparison."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BLUE = "#2F5597"
# (colour, marker, line style) for every (feature mode, similarity exponent p)
STYLE = {("raw", 1): ("#7F7F7F", "o", "--"), ("raw", 2): ("#B5502B", "s", "--"),
         ("idf", 1): ("#1F7A6B", "^", "-"), ("idf", 2): (BLUE, "D", "-")}


def apply_style():
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlesize": 9.5, "hatch.linewidth": 0.8})


def mode_name(mode):
    return "IDF" if mode == "idf" else "Raw"


def setting_key(row):
    return row["feature_mode"], int(float(row["k"])), int(float(row["p"]))


def panel_sensitivity(ax, rows, selected):
    for (mode, p), (color, marker, style) in STYLE.items():
        line = sorted((int(float(r["k"])), float(r["ndcg@10"])) for r in rows
                      if r["feature_mode"] == mode and int(float(r["p"])) == p)
        ax.plot(*zip(*line), color=color, marker=marker, ls=style, lw=1.6, ms=5,
                label=f"{mode_name(mode)}, p={p}")
    chosen = (selected["feature_mode"], selected["k"], selected["p"])
    best = next(float(r["ndcg@10"]) for r in rows if setting_key(r) == chosen)
    ax.annotate(f"selected\n{best:.4f}", (chosen[1], best), xytext=(-62, -2), textcoords="offset points",
                fontsize=8, arrowprops=dict(arrowstyle="-", color="#444"))
    ax.set_xticks([10, 20, 50])
    ax.set_xlabel("Neighbor count k")
    ax.set_ylabel("Validation NDCG@10")
    ax.grid(alpha=.25)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.set_title("NDCG@10 by setting (y-axis truncated)", loc="left")


def comparison_label(c):
    sel, ch = c["selected"], c["challenger"]
    full = lambda s: f"{mode_name(s['feature_mode'])} k={s['k']} p={s['p']}"
    if (sel["k"], sel["p"]) == (ch["k"], ch["p"]):  # same k and p, only the feature mode differs
        return f"{mode_name(sel['feature_mode'])} vs {mode_name(ch['feature_mode'])}\n(k={sel['k']}, p={sel['p']})"
    return f"{full(sel)}\nvs {full(ch)}"


def panel_bootstrap(ax, comparisons):
    labels = [comparison_label(c) for c in comparisons]
    means = [c["mean_delta_ndcg@10"] for c in comparisons]
    lows = [c["ndcg@10_paired_bootstrap_ci95"][0] for c in comparisons]
    highs = [c["ndcg@10_paired_bootstrap_ci95"][1] for c in comparisons]
    y = np.arange(len(labels))[::-1]
    ax.errorbar(means, y, xerr=[np.array(means) - lows, np.array(highs) - means], fmt="o", color=BLUE,
                ecolor=BLUE, capsize=4, lw=1.6)
    ax.axvline(0, color="#444", lw=1, ls=":")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_ylim(-0.6, len(labels) - 0.4)
    ax.set_xlabel("Mean difference in NDCG@10 (95% paired bootstrap CI)")
    for yi, m, lo, hi in zip(y, means, lows, highs):
        ax.text(m, yi + 0.18, f"{m:+.4f}\n[{lo:+.4f}, {hi:+.4f}]", ha="center", fontsize=7.5)
    n = comparisons[0]["n_paired_validation_diseases"]
    ax.set_title(f"Paired bootstrap ({n:,} Val. diseases)", loc="left")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-dir", type=Path, required=True,
                   help="cbf/results folder with validation_comparison.csv, "
                        "validation_paired_bootstrap.json and selected_config.json")
    p.add_argument("--output", type=Path, default=Path("cbf_sensitivity.png"))
    args = p.parse_args()
    with (args.results_dir / "validation_comparison.csv").open(encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    selected = json.loads((args.results_dir / "selected_config.json").read_text(encoding="utf-8"))
    bootstrap = json.loads((args.results_dir / "validation_paired_bootstrap.json").read_text(encoding="utf-8"))
    apply_style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 3.9), gridspec_kw={"width_ratios": [1.25, 1]})
    panel_sensitivity(left, rows, selected)
    panel_bootstrap(right, bootstrap["comparisons"])
    fig.suptitle("CBF hyperparameter sensitivity | Shared validation", fontweight="bold", fontsize=10.5)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(args.output, dpi=200)
    print(f"{len(rows)} settings; selected {selected}")


if __name__ == "__main__":
    main()
