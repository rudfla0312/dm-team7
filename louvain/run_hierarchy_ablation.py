"""Evaluate Louvain aggregation levels on the shared Validation split."""
import argparse
import json
from pathlib import Path
from statistics import median

from run_louvain import evaluate, matrix, read, write_scores

import networkx as nx
from louvain_helpers import (
    build_graph, feature_similarities, group_weights, sorted_similarity_rows,
)


def louvain_validation(R, diseases, processed, save):
    sim = feature_similarities(processed, diseases)["idf_cosine"]
    graph, _ = build_graph(diseases, sorted_similarity_rows(diseases, sim), 30)
    results = []
    for level, partition in enumerate(nx.community.louvain_partitions(
            graph, weight="weight", resolution=1., seed=42), 1):
        Q = nx.community.modularity(graph, partition, weight="weight", resolution=1.)
        conductance = []
        total_volume = 2 * graph.size(weight="weight")
        for community in partition:
            volume = nx.volume(graph, community, weight="weight")
            if 0 < volume < total_volume:
                conductance.append(nx.conductance(graph, community, weight="weight"))
        results.append({
            "level": level, "communities": len(partition),
            "singletons": sum(len(c) == 1 for c in partition),
            "largest": max(map(len, partition)), "modularity": Q,
            "median_conductance": median(conductance) if conductance else None,
            **save(f"louvain_level_{level}",
                   (group_weights(sim, partition, diseases, 2) @ R).toarray(), True),
        })
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--split-dir", type=Path, required=True)
    p.add_argument("--processed", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    split = args.split_dir / "team_split.csv"
    conflicts_path = args.split_dir / "contraindication_conflicts.csv"
    rows, conflicts = read(split), read(conflicts_path)
    fit = [r for r in rows if r["split"] == "train"]
    diseases = sorted({r["disease_id"] for r in fit})
    validation = {r["disease_id"] for r in rows if r["split"] == "validation"}
    queries = [i for i, d in enumerate(diseases) if d in validation]
    R, drugs = matrix(fit, diseases)

    def save(name, scores, positive_only):
        path = args.output / f"{name}_scores.csv"
        write_scores(path, scores, queries, diseases, drugs, fit, conflicts, positive_only)
        metrics = evaluate("validation", path, args.output / name, split, conflicts_path)
        print(name, metrics["recall@10"], metrics["ndcg@10"], flush=True)
        return metrics

    results = louvain_validation(R, diseases, args.processed, save)
    (args.output / 'hierarchy_validation.json').write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
