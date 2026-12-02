"""Rebuild the Louvain report figures from aggregate results."""
import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "figures"))
from auxiliary_style import bars, column, layout, lines, pct, save, METRICS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    results = HERE / "results" / "auxiliary"
    parser.add_argument("--hierarchy", type=Path, default=results / "hierarchy_validation.json")
    parser.add_argument("--boundary", type=Path, default=results / "boundary_test.json")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    hierarchy = json.loads(args.hierarchy.read_text(encoding="utf-8"))
    level = column(hierarchy, "level")
    fig, (a, b) = layout("Louvain aggregation levels | Shared validation", 2, 9.1)
    lines(a, level, [column(hierarchy, k) for k in ("modularity", "median_conductance")],
          ["Modularity", "Median conductance"])
    lines(b, level, [column(hierarchy, k) for k in ("recall@10", "ndcg@10")], METRICS)
    pct(b, "Ranking score")
    for ax in (a, b):
        ax.set_xticks(level, [f"{r['level']}\n({r['communities']} groups)" for r in hierarchy])
        ax.set_xlabel("Aggregation level")
    save(fig, args.output, "01_louvain_hierarchy")

    boundary = json.loads(args.boundary.read_text(encoding="utf-8"))
    restricted, unrestricted = (boundary["metrics"][k] for k in
                                ("within_community", "all_positive_neighbors"))
    fig, (a, b) = layout("Louvain community boundaries | Shared test", 2, 10.2)
    metrics = ["recall@10", "ndcg@10", "catalog_coverage@10", "query_coverage"]
    bars(a, ["Recall@10", "NDCG@10", "Drug coverage\n@10", "Disease\ncoverage"],
         [[row[m] for m in metrics] for row in (restricted, unrestricted)],
         ["Same community", "No boundary"], 1.05)
    ns = [10, 30, 50]
    values = [boundary["retention"][str(k)]["macro"] for k in ns]
    lines(b, ns, [values], [""])
    for k, y in zip(ns, values):
        b.annotate(f"{y:.1%}", (k, y), xytext=(0, 8), textcoords="offset points", ha="center")
    b.set(xticks=ns, ylim=(0, 1), xlabel="Top K positive neighbors")
    pct(b, "Mean share in same community")
    save(fig, args.output, "02_louvain_boundary_retention")


if __name__ == "__main__":
    main()
