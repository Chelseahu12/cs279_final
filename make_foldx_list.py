#!/usr/bin/env python3
"""
make_foldx_list.py -- turn check_designs.py output into a FoldX mutant file.

Reads the designs CSV, converts mutations from Q34K form into FoldX's
{wt}{chain}{position}{mut} form, and writes individual_list.txt plus an
index mapping each FoldX line back to its design.

Usage:
    python3 make_foldx_list.py out/seqs/ara_designs.csv
    python3 make_foldx_list.py ara_designs.csv --chain E --top 30 --min-muts 4
"""

import argparse
import csv
import os
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv_file", help="designs CSV from check_designs.py")
    ap.add_argument("--chain", default="E", help="chain id in the repaired PDB (default E)")
    ap.add_argument("--out", default="individual_list.txt")
    ap.add_argument("--top", type=int, default=0,
                    help="keep only the N designs with most mutations (0 = all)")
    ap.add_argument("--min-muts", type=int, default=1,
                    help="skip designs with fewer mutations than this")
    ap.add_argument("--dedupe", action="store_true",
                    help="drop designs whose mutation set already appeared")
    args = ap.parse_args()

    with open(args.csv_file) as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        sys.exit("CSV is empty")
    if "mutations" not in rows[0]:
        sys.exit("No 'mutations' column -- is this the check_designs.py CSV?")

    kept, seen, skipped = [], set(), 0
    for r in rows:
        muts = r["mutations"].split()
        if len(muts) < args.min_muts:
            continue
        if r.get("n_illegal") not in (None, "", "0"):
            skipped += 1
            continue
        key = frozenset(muts)
        if args.dedupe and key in seen:
            continue
        seen.add(key)
        # Q34K -> QE34K
        foldx = ",".join(f"{m[0]}{args.chain}{m[1:-1]}{m[-1]}" for m in muts)
        kept.append((r.get("sample", "?"), len(muts), foldx, r.get("score", "")))

    kept.sort(key=lambda t: -t[1])
    if args.top:
        kept = kept[:args.top]

    outdir = os.path.dirname(args.out) or "."
    with open(args.out, "w") as fh:
        for _, _, foldx, _ in kept:
            fh.write(foldx + ";\n")

    index = os.path.join(outdir, "foldx_index.csv")
    with open(index, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["foldx_line", "sample", "n_mutations", "mpnn_score", "mutations"])
        for i, (sample, n, foldx, score) in enumerate(kept, start=1):
            w.writerow([i, sample, n, score, foldx])

    print(f"wrote {args.out}  ({len(kept)} designs)")
    print(f"wrote {index}")
    if skipped:
        print(f"skipped {skipped} design(s) with illegal mutations")
    if kept:
        print(f"\nfirst lines:")
        for _, n, foldx, _ in kept[:3]:
            print(f"  {foldx};")
    print("\nthen:")
    print("  foldx --command=RepairPDB --pdb=ara.pdb")
    print(f"  foldx --command=BuildModel --pdb=ara_Repair.pdb "
          f"--mutant-file={os.path.basename(args.out)} --numberOfRuns=3")


if __name__ == "__main__":
    main()