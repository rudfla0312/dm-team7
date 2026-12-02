"""Compare SVD energy and ranking across ranks on the shared Validation split."""
import argparse
import json
from pathlib import Path

from run_svd import evaluate, matrix, read, write_scores

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix


def svd_validation(R, save):
    # Match the normalization and column rescaling in the submitted SVD run.
    dr = np.maximum(np.asarray(R.sum(axis=1)).ravel(), 1.)
    dc = np.maximum(np.asarray(R.sum(axis=0)).ravel(), 1.)
    X = csr_matrix(R.multiply(dr[:, None] ** -.5).multiply(dc[None, :] ** -.3))
    ranks = (10, 50, 100, 200, 300, 400, 600, 800)
    gram = (X @ X.T).toarray()
    energy = float(np.trace(gram))
    eigenvalues, vectors = eigh(gram)
    U, eigenvalues = vectors[:, ::-1], eigenvalues[::-1]
    cumulative = np.cumsum(np.maximum(eigenvalues, 0)) / energy
    energy_rank = int(np.searchsorted(cumulative, .90)) + 1
    ranks = sorted(set(ranks) | {energy_rank})
    U = U[:, :max(ranks)]
    Z = X.T @ U
    results = []
    for k in ranks:
        scores = (U[:, :k] @ Z[:, :k].T) * dc[None, :] ** .3
        retained = float(cumulative[k - 1])
        results.append({
            "rank": k, "energy_90_percent_rule": k == energy_rank, "retained_energy": retained,
            "relative_frobenius_error": float(np.sqrt(max(0., 1. - retained))),
            **save(f"svd_rank_{k}", scores, False),
        })
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--split-dir", type=Path, required=True)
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

    results = svd_validation(R, save)
    (args.output / 'energy_validation.json').write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
