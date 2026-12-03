"""Compare all methods on the common Test split and run paired bootstrap tests.

Inputs are the output folders written by common/evaluate.py (--stage test).
Each folder must contain summary.json and per_disease.csv.

Example:
python common/compare_methods.py \
  --popularity outputs/ppr/test/popularity/evaluation \
  --cbf outputs/cbf/test \
  --louvain outputs/louvain/louvain_test_idf_cosine_k30_r1.0_p2 \
  --basic-ppr outputs/ppr/test/basic_alpha_0.65/evaluation \
  --weighted-ppr outputs/ppr/test/weighted_alpha_0.65_budget_0.95/evaluation \
  --svd outputs/svd/svd_test_rank300 \
  --disease-gene outputs/features/disease_gene.csv \
  --output-dir outputs/final_comparison
"""
import argparse
import csv
import json
import random
import statistics as st
from pathlib import Path

KEYS = ["recall@10", "ndcg@10", "recall@50", "recall@100", "ndcg@100",
        "query_coverage", "catalog_coverage@10", "catalog_coverage@100"]
PAIRS = [("SVD", "Weighted PPR"), ("Weighted PPR", "Basic PPR"), ("Basic PPR", "CBF"),
         ("CBF", "Louvain"), ("Louvain", "Popularity")]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("popularity", "cbf", "louvain", "basic-ppr", "weighted-ppr", "svd"):
        p.add_argument(f"--{name}", type=Path, required=True,
                       help="evaluate.py output folder (summary.json, per_disease.csv)")
    p.add_argument("--disease-gene", type=Path, required=True,
                   help="features/disease_gene.csv from common/prepare_features.py")
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--resamples", type=int, default=2000)
    p.add_argument("--seed", type=int, default=42)
    return p.parse_args()


def read_per_disease(folder):
    with (folder / "per_disease.csv").open(encoding="utf-8", newline="") as f:
        return {r["disease_id"]: r for r in csv.DictReader(f)}


def paired_bootstrap(per_disease, diseases, a, b, key, resamples, seed):
    rng = random.Random(seed)
    diff = [float(per_disease[a][d][key]) - float(per_disease[b][d][key]) for d in diseases]
    means = sorted(st.mean(rng.choices(diff, k=len(diff))) for _ in range(resamples))
    lo = means[int(0.025 * resamples)]
    hi = means[int(0.975 * resamples) - 1]
    return {"a": a, "b": b, "metric": key, "diff": round(100 * st.mean(diff), 2),
            "ci_low": round(100 * lo, 2), "ci_high": round(100 * hi, 2),
            "a_better": sum(x > 0 for x in diff), "b_better": sum(x < 0 for x in diff)}


def main():
    args = parse_args()
    folders = {"Popularity": args.popularity, "CBF": args.cbf, "Louvain": args.louvain,
               "Basic PPR": args.basic_ppr, "Weighted PPR": args.weighted_ppr, "SVD": args.svd}
    per_disease = {k: read_per_disease(v) for k, v in folders.items()}
    summary = {k: json.loads((v / "summary.json").read_text(encoding="utf-8")) for k, v in folders.items()}
    diseases = sorted(per_disease["SVD"])
    for name, rows in per_disease.items():
        if sorted(rows) != diseases:
            raise ValueError(f"{name} does not evaluate the same Test diseases")
    print("Test diseases:", len(diseases))

    rows = [{"method": k, **{x: round(100 * summary[k][x], 2) for x in KEYS},
             "runtime_s": summary[k].get("runtime_seconds")} for k in folders]
    boots = [paired_bootstrap(per_disease, diseases, a, b, key, args.resamples, args.seed)
             for a, b in PAIRS for key in ("recall@10", "ndcg@10")]
    boots += [paired_bootstrap(per_disease, diseases, "SVD", "Weighted PPR", "recall@100",
                               args.resamples, args.seed)]

    with args.disease_gene.open(encoding="utf-8", newline="") as f:
        with_gene = {r["disease_id"] for r in csv.DictReader(f)}
    groups = {}
    for label, keep in (("with_gene", lambda d: d in with_gene), ("no_gene", lambda d: d not in with_gene)):
        subset = [d for d in diseases if keep(d)]
        groups[label] = {"n": len(subset),
                         "recall@10": {k: round(100 * st.mean(float(per_disease[k][d]["recall@10"]) for d in subset), 2)
                                       for k in folders}}

    args.output_dir.mkdir(parents=True, exist_ok=False)
    (args.output_dir / "comparison.json").write_text(
        json.dumps({"summary": rows, "paired_bootstrap": boots, "gene_groups": groups},
                   indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    with (args.output_dir / "comparison.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print(r)
    for b in boots:
        print(b)
    print(groups)


if __name__ == "__main__":
    main()
