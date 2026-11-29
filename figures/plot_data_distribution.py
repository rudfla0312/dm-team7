"""Figure: how indications are spread over diseases and drugs (binned counts)."""
import argparse
import csv
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt

import report_style as rs

BINS = [(1, 1, "1"), (2, 2, "2"), (3, 5, "3–5"), (6, 20, "6–20"), (21, 100, "21–100"), (101, 10**9, ">100")]


def panel(ax, degree, title, xlabel, ylabel):
    values = [sum(lo <= d <= hi for d in degree) for lo, hi, _ in BINS]
    bars = ax.bar(range(len(BINS)), values, width=0.7, color=rs.BLUE, zorder=3)
    for bar, v in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2, v, f"{v:,}", ha="center", va="bottom")
    ax.set_xticks(range(len(BINS)), [b[2] for b in BINS])
    ax.set_title(f"{title} (n = {len(degree):,})", loc="left")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_ylim(0, max(values) * 1.12)
    rs.ygrid(ax)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--indications", type=Path, required=True, help="indication.csv with disease_id, drug_id")
    p.add_argument("--output", type=Path, default=Path("data_distribution.png"))
    args = p.parse_args()
    rows = list(csv.DictReader(args.indications.open(encoding="utf-8-sig")))
    rs.apply()
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.3))
    panel(axes[0], list(Counter(r["disease_id"] for r in rows).values()),
          "(a) Drugs per disease", "Indicated drugs", "Diseases")
    panel(axes[1], list(Counter(r["drug_id"] for r in rows).values()),
          "(b) Diseases per drug", "Indicated diseases", "Drugs")
    fig.tight_layout(w_pad=1.5)
    fig.savefig(args.output)
    print(len(rows), "indication pairs")


if __name__ == "__main__":
    main()
