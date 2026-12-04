#!/usr/bin/env python3
"""
substitution_freq.py -- how often ProteinMPNN proposed each substitution and writes two CSVs:
  *_by_position.csv    one row per designable position
  *_long.csv           one row per distinct substitution
"""

import argparse
import csv
import os
import re
from collections import Counter, defaultdict

EPITOPE = {34: "13T1", 111: "13T1", 112: "13T1", 114: "13T1", 115: "13T1",
           118: "13T1", 119: "13T1",
           86: "13T5", 88: "13T5", 89: "13T5", 90: "13T5", 93: "13T5",
           145: "22S1", 146: "22S1", 147: "22S1", 150: "22S1"}

RSA = {34: 0.59, 86: 0.47, 88: 0.31, 89: 0.41, 90: 0.36, 93: 0.46,
       111: 0.33, 112: 0.00, 114: 0.51, 115: 0.46, 118: 0.53, 119: 0.27,
       145: 0.13, 146: 0.51, 147: 0.32, 150: 0.11}


def exposure(rsa):
    if rsa is None:
        return ""
    return "buried" if rsa < 0.20 else ("partial" if rsa < 0.40 else "exposed")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mutant_file")
    ap.add_argument("--prefix")
    args = ap.parse_args()

    designs = []
    with open(args.mutant_file) as fh:
        for line in fh:
            line = line.strip().rstrip(";")
            if line:
                designs.append(line.split(","))
    n = len(designs)
    if not n:
        raise SystemExit("no designs found")

    bypos = defaultdict(Counter)
    wt_of = {}
    for d in designs:
        for m in d:
            mm = re.fullmatch(r"([A-Z])([A-Za-z0-9])(\d+)([A-Z])", m.strip())
            if not mm:
                continue
            wt, _chain, pos, mut = mm.groups()
            pos = int(pos)
            wt_of[pos] = wt
            bypos[pos][mut] += 1

    prefix = args.prefix or os.path.splitext(os.path.basename(args.mutant_file))[0]
    outdir = os.path.dirname(args.mutant_file) or "."

    # --- per position ---
    rows = []
    for p in sorted(set(list(EPITOPE) + list(bypos))):
        c = bypos.get(p, Counter())
        tot = sum(c.values())
        top = c.most_common(3)
        row = {
            "position": p,
            "wildtype": wt_of.get(p, ""),
            "epitope": EPITOPE.get(p, ""),
            "rsa": RSA.get(p, ""),
            "exposure": exposure(RSA.get(p)),
            "n_designs_mutated": tot,
            "pct_mutated": round(100 * tot / n, 1),
            "n_distinct_substitutions": len(c),
        }
        for i in range(3):
            row[f"top{i+1}"] = f"{wt_of.get(p,'')}{p}{top[i][0]}" if i < len(top) else ""
            row[f"top{i+1}_n"] = top[i][1] if i < len(top) else ""
        row["all"] = " ".join(f"{a}:{k}" for a, k in c.most_common())
        rows.append(row)

    f1 = os.path.join(outdir, f"{prefix}_by_position.csv")
    with open(f1, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # --- long format ---
    longrows = []
    for p in sorted(bypos):
        for aa, k in bypos[p].most_common():
            longrows.append({
                "substitution": f"{wt_of[p]}{p}{aa}",
                "position": p, "wildtype": wt_of[p], "mutant": aa,
                "epitope": EPITOPE.get(p, ""), "rsa": RSA.get(p, ""),
                "count": k, "pct": round(100 * k / n, 1),
            })
    longrows.sort(key=lambda r: -r["count"])
    f2 = os.path.join(outdir, f"{prefix}_long.csv")
    with open(f2, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(longrows[0].keys()))
        w.writeheader()
        w.writerows(longrows)

    print(f"{n} designs\n")
    print(f"  {'pos':>4} {'wt':>3} {'epitope':<8} {'rsa':>5} {'exposure':<8} "
          f"{'mutated':>8}  top choices")
    print("  " + "-" * 74)
    for r in rows:
        tops = ", ".join(f"{r[f'top{i}']}={r[f'top{i}_n']}"
                         for i in (1, 2, 3) if r[f"top{i}"])
        print(f"  {r['position']:>4} {r['wildtype']:>3} {r['epitope']:<8} "
              f"{str(r['rsa']):>5} {r['exposure']:<8} "
              f"{r['pct_mutated']:>7}%  {tops}")

    print(f"\nmost frequent substitutions overall:")
    for r in longrows[:8]:
        print(f"  {r['substitution']:<8} {r['count']:>3}/{n}  ({r['pct']:>5.1f}%)  {r['epitope']}")
    print(f"\nwrote {f1}\nwrote {f2}")


if __name__ == "__main__":
    main()