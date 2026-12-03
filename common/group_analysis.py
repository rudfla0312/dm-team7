"""Test results by disease group (gene profile availability and number of fitting indications).

Groups follow cbf/run_cbf.py: has_gene_profile, and fit_degree_group with bins 0-2, 3-5, 6-20, 21+,
where the degree is the number of distinct drugs a disease has in Train + Validation.

Example:
python common/group_analysis.py \
  --split outputs/splits/team_split.csv \
  --disease-gene outputs/features/disease_gene.csv \
  --method "Weighted PPR=outputs/ppr/test/weighted_alpha_0.65_budget_0.95/evaluation" \
  --method "SVD=outputs/svd/svd_test_rank300" \
  --output-dir outputs/group_analysis
"""
import argparse
import csv
import json
import statistics as st
from collections import defaultdict
from pathlib import Path

BINS = [("0-2", 0, 2), ("3-5", 3, 5), ("6-20", 6, 20), ("21+", 21, float("inf"))]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--split", type=Path, required=True, help="team_split.csv")
    p.add_argument("--disease-gene", type=Path, required=True, help="features/disease_gene.csv")
    p.add_argument("--method", action="append", required=True, metavar="NAME=FOLDER",
                   help="evaluate.py output folder with per_disease.csv (repeatable)")
    p.add_argument("--output-dir", type=Path, required=True)
    return p.parse_args()


def main():
    args = parse_args()
    fit = defaultdict(set)
    with args.split.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r["split"] in ("train", "validation"):
                fit[r["disease_id"]].add(r["drug_id"])
    with args.disease_gene.open(encoding="utf-8", newline="") as f:
        with_gene = {r["disease_id"] for r in csv.DictReader(f)}

    rows = []
    for spec in args.method:
        name, folder = spec.split("=", 1)
        with (Path(folder) / "per_disease.csv").open(encoding="utf-8", newline="") as f:
            data = list(csv.DictReader(f))
        groups = {"has_gene_profile=True": [r for r in data if r["disease_id"] in with_gene],
                  "has_gene_profile=False": [r for r in data if r["disease_id"] not in with_gene]}
        for label, lo, hi in BINS:
            groups[f"fit_degree={label}"] = [r for r in data if lo <= len(fit[r["disease_id"]]) <= hi]
        for group, sub in groups.items():
            rows.append({"method": name, "group": group, "n_diseases": len(sub),
                         "recall@10": round(100 * st.mean(float(r["recall@10"]) for r in sub), 2),
                         "ndcg@10": round(100 * st.mean(float(r["ndcg@10"]) for r in sub), 2),
                         "n_with_recommendation": sum(int(r["n_recommended_up_to_100"]) > 0 for r in sub),
                         "query_coverage": round(100 * st.mean(int(r["n_recommended_up_to_100"]) > 0 for r in sub), 2)})
    args.output_dir.mkdir(parents=True, exist_ok=False)
    with (args.output_dir / "group_analysis.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    (args.output_dir / "group_analysis.json").write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
