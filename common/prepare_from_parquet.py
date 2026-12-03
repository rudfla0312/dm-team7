"""Rebuild the team's three input CSVs from the raw OptimusKG v3.2 Parquet files.

This script was written on 2026-11-05.

Outputs (new directory, never overwritten):
  indication.csv       drug_id, disease_id, phase   relation == INDICATION only
  disease_gene_t03.csv disease_id, gene_id, score   evidence_score >= threshold (default 0.3)
  drug_gene.csv        drug_id, gene_id, action     all rows, action = relation

Run: python common/prepare_from_parquet.py --parquet-dir <dir> --output-dir <new dir>
Needs pyarrow. Row counts must be 58,174 / 810,225 / 36,611.
"""
import argparse
import csv
from pathlib import Path

import pyarrow.compute as pc
import pyarrow.parquet as pq

EXPECTED = {"indication.csv": 58174, "disease_gene_t03.csv": 810225, "drug_gene.csv": 36611}


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        count = 0
        for row in rows:
            writer.writerow(row)
            count += 1
    return count


def indication(table):
    phase = pc.struct_field(table["properties"], "highest_clinical_trial_phase").to_pylist()
    for src, dst, rel, p in zip(table["from"].to_pylist(), table["to"].to_pylist(),
                                table["relation"].to_pylist(), phase):
        if rel == "INDICATION":
            yield src, dst, "" if p is None else p


def disease_gene(table, threshold):
    score = pc.struct_field(table["properties"], "evidence_score")
    kept = table.filter(pc.greater_equal(score, threshold))
    kept_score = pc.struct_field(kept["properties"], "evidence_score").to_pylist()
    yield from zip(kept["from"].to_pylist(), kept["to"].to_pylist(), kept_score)


def drug_gene(table):
    yield from zip(table["from"].to_pylist(), table["to"].to_pylist(), table["relation"].to_pylist())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("--parquet-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True, help="new directory")
    parser.add_argument("--threshold", type=float, default=0.3)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True)

    cols = ["from", "to", "relation", "properties"]
    counts = {
        "indication.csv": write(args.output_dir / "indication.csv", ["drug_id", "disease_id", "phase"],
                                indication(pq.read_table(args.parquet_dir / "drug_disease.parquet", columns=cols))),
        "disease_gene_t03.csv": write(args.output_dir / "disease_gene_t03.csv", ["disease_id", "gene_id", "score"],
                                      disease_gene(pq.read_table(args.parquet_dir / "disease_gene.parquet", columns=cols),
                                                   args.threshold)),
        "drug_gene.csv": write(args.output_dir / "drug_gene.csv", ["drug_id", "gene_id", "action"],
                               drug_gene(pq.read_table(args.parquet_dir / "drug_gene.parquet", columns=cols))),
    }
    for name, count in counts.items():
        flag = "OK" if count == EXPECTED[name] else f"MISMATCH (expected {EXPECTED[name]:,})"
        print(f"{name}: {count:,} rows {flag}")


if __name__ == "__main__":
    main()
