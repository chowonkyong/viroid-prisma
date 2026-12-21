#!/usr/bin/env python3
"""Numeric audit for viral genome / PRISMA analyses.

Catches the exact failure modes seen across the 2026-12-11 manuscript batch:
  1. Cohort arithmetic: starting - recombinant - contaminants == final.
  2. Mean variant frequency must not exceed the per-site maximum (CP 16.13% bug).
  3. Co-occurrence matrix diagonals must equal the true carrier counts
     (Figure 4 diagonals were exactly 2x the true counts).
  4. Stated percentages must match n/N.
  5. Percentage groups must sum to ~100%.
  6. Genomic coordinates must lie inside the genome length (CP ending at 9,941 nt).
  7. Molecular clock gate: R2 < threshold, or an implausible root year, fails.
  8. No duplicate accessions in metadata.tsv.

Input: results_summary.json (see examples/clean_summary.json for the schema).
Exit code 0 = all checks pass; 1 = at least one FAIL.
"""
import argparse
import csv
import json
import sys


class Auditor:
    def __init__(self):
        self.failures = []
        self.warnings = []

    def check(self, name, ok, detail):
        status = "PASS" if ok else "FAIL"
        print(f"[{status}] {name}: {detail}")
        if not ok:
            self.failures.append(name)

    def warn(self, name, detail):
        print(f"[WARN] {name}: {detail}")
        self.warnings.append(name)


def load_json(path):
    with open(path) as fh:
        return json.load(fh)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--summary", required=True, help="results_summary.json")
    ap.add_argument("--matrix", help="co-occurrence matrix CSV (optional)")
    ap.add_argument("--metadata", help="metadata.tsv (optional, duplicate check)")
    ap.add_argument("--clock-r2-min", type=float, default=0.2)
    ap.add_argument("--min-root-year", type=float, default=1800)
    args = ap.parse_args()

    a = Auditor()
    s = load_json(args.summary)

    # 1. Cohort arithmetic
    c = s.get("cohorts", {})
    if {"starting", "recombinant_excluded", "contaminants_excluded", "final"} <= c.keys():
        expected = c["starting"] - c["recombinant_excluded"] - c["contaminants_excluded"]
        a.check("cohort_arithmetic", expected == c["final"],
                f"{c['starting']} - {c['recombinant_excluded']} - {c['contaminants_excluded']} "
                f"= {expected}, stated final = {c['final']}")
    else:
        a.warn("cohort_arithmetic", "cohorts block incomplete; skipping")

    # 2. Mean <= max per ORF (variant frequencies)
    for orf, v in s.get("orf_variant_freq", {}).items():
        a.check(f"mean_le_max[{orf}]", v["mean"] <= v["max"],
                f"mean {v['mean']}% vs max {v['max']}%")

    # 3. Co-occurrence diagonals == carrier counts
    if args.matrix:
        carriers = s.get("key_mutations", {})
        with open(args.matrix, newline="") as fh:
            rows = list(csv.DictReader(fh))
        diag = {r["mutation"]: float(r["diagonal"]) for r in rows if "mutation" in r and "diagonal" in r}
        for name, true_n in carriers.items():
            if name in diag:
                d = diag[name]
                a.check(f"diagonal[{name}]", d == true_n,
                        f"diagonal {d:g} vs true carriers {true_n:g}"
                        + (" — exactly 2x, doubling bug!" if d == 2 * true_n else ""))
            else:
                a.warn(f"diagonal[{name}]", "mutation missing from matrix")

    # 4. Stated percentages match n/N
    for item in s.get("percentages", []):
        n, N, stated = item["n"], item["N"], item["pct"]
        actual = 100.0 * n / N if N else None
        ok = actual is not None and abs(actual - stated) <= 0.1
        a.check(f"percentage[{item['label']}]", ok,
                f"{n}/{N} = {actual:.2f}% vs stated {stated}%")

    # 5. Percentage groups sum to ~100
    for group in s.get("percentage_groups", []):
        total = sum(group["values"])
        a.check(f"percentage_sum[{group['label']}]", abs(total - 100.0) <= 0.5,
                f"sum = {total:.2f}%")

    # 6. Coordinates inside genome length
    glen = s.get("genome_length_nt")
    if glen:
        for feat in s.get("coordinates", []):
            a.check(f"coordinate[{feat['label']}]", feat["end"] <= glen,
                    f"{feat['start']}-{feat['end']} nt vs genome length {glen} nt")

    # 7. Molecular clock gate
    clock = s.get("clock", {})
    if "r2" in clock:
        a.check("clock_r2", clock["r2"] >= args.clock_r2_min,
                f"R2 = {clock['r2']} (min {args.clock_r2_min}); "
                "below this, do not report TMRCA/rate as firm")
    if "root_year" in clock:
        a.check("clock_root_year", clock["root_year"] >= args.min_root_year,
                f"root year = {clock['root_year']} (implausible if < {args.min_root_year:g})")

    # 8. Duplicate accessions
    if args.metadata:
        seen, dups = set(), set()
        with open(args.metadata) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                acc = row.get("accession", "")
                if acc in seen:
                    dups.add(acc)
                seen.add(acc)
        a.check("metadata_no_duplicates", not dups,
                f"{len(dups)} duplicated accessions: {sorted(dups)[:5]}" if dups else f"{len(seen)} accessions, no duplicates")

    print(f"\n{a.failures and 'AUDIT FAILED' or 'AUDIT PASSED'}: "
          f"{len(a.failures)} failures, {len(a.warnings)} warnings")
    sys.exit(1 if a.failures else 0)


if __name__ == "__main__":
    main()
