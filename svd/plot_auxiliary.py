"""Rebuild the SVD report figures from aggregate results."""
import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "figures"))
from auxiliary_style import column, layout, lines, pct, save, METRICS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    results = HERE / "results" / "auxiliary"
    parser.add_argument("--energy", type=Path, default=results / "energy_validation.json")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    ranks = json.loads(args.energy.read_text(encoding="utf-8"))
    xs = column(ranks, "rank")
    rule = next(r for r in ranks if r["energy_90_percent_rule"])
    best = max(ranks, key=lambda r: r["recall@10"])
    fig, (a, b) = layout("SVD reconstruction and ranking | Shared validation", 2, 9.8)
    lines(a, xs, [column(ranks, "retained_energy"), column(ranks, "relative_frobenius_error")],
          ["Energy retained", "Relative reconstruction error"])
    lines(b, xs, [column(ranks, key) for key in ("recall@10", "ndcg@10")], METRICS)
    a.set_ylim(0, 1.05)
    b.set_ylim(0, .31)
    for ax in (a, b):
        ax.set_xlabel("Rank")
        ax.set_xticks([10, best["rank"], 600, 800, rule["rank"]])
        for rank in (best["rank"], rule["rank"]):
            ax.axvline(rank, color="#758396", linewidth=.9, linestyle=":")
        pct(ax)
    save(fig, args.output, "04_svd_energy_rank")


if __name__ == "__main__":
    main()
