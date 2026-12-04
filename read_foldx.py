#!/usr/bin/env python3
"""
read_foldx.py -- read FoldX BuildModel output
"""

import argparse
import csv
import sys


def read_fxout(path):
    """Return (header, rows). FoldX files have a preamble before the table."""
    with open(path) as fh:
        lines = [l.rstrip("\n") for l in fh]
    start = None
    for i, l in enumerate(lines):
        if l.startswith("Pdb\t") or l.split("\t")[0].strip() == "Pdb":
            start = i
            break
    if start is None:
        print("--- first 15 lines of the file ---")
        for l in lines[:15]:
            print("   ", l[:120])
        sys.exit("\nCould not find the table header (a line starting with 'Pdb'). "
                 "Paste the lines above to me and I'll adjust the parser.")
    header = [h.strip() for h in lines[start].split("\t")]
    rows = []
    for l in lines[start + 1:]:
        if not l.strip():
            continue
        parts = l.split("\t")
        if len(parts) < 2:
            continue
        rows.append(dict(zip(header, [p.strip() for p in parts])))
    return header, rows


def pick(header, *names):
    """Find a column by any of several candidate names, case-insensitive."""
    low = {h.lower(): h for h in header}
    for n in names:
        if n.lower() in low:
            return low[n.lower()]
    for h in header:
        if any(n.lower() in h.lower() for n in names):
            return h
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fxout", help="Average_<pdb>.fxout from BuildModel")
    ap.add_argument("index", help="foldx_index.csv from make_foldx_list.py")
    ap.add_argument("--out", default="ddg_results.csv")
    args = ap.parse_args()

    header, rows = read_fxout(args.fxout)
    print(f"columns found: {header[:6]}{' ...' if len(header) > 6 else ''}")

    ecol = pick(header, "total energy", "total_energy", "ddG")
    scol = pick(header, "SD")
    if ecol is None:
        sys.exit(f"No energy column in {header}")
    print(f"using '{ecol}' as ddG" + (f", '{scol}' as SD" if scol else ""))

    with open(args.index) as fh:
        designs = list(csv.DictReader(fh))

    if len(rows) != len(designs):
        print(f"\n!! {len(rows)} fxout rows vs {len(designs)} designs in the index.")
        print("!! Joining by position anyway; check the counts line up.")

    out = []
    for i, r in enumerate(rows):
        d = designs[i] if i < len(designs) else {}
        try:
            ddg = float(r[ecol])
        except (KeyError, ValueError):
            continue
        out.append({
            "rank": 0,
            "sample": d.get("sample", "?"),
            "n_mutations": d.get("n_mutations", ""),
            "ddG": round(ddg, 2),
            "SD": round(float(r[scol]), 2) if scol and r.get(scol) else "",
            "mpnn_score": d.get("mpnn_score", ""),
            "mutations": d.get("mutations", ""),
            "pdb": r.get("Pdb", ""),
        })

    out.sort(key=lambda x: x["ddG"])
    for i, r in enumerate(out, 1):
        r["rank"] = i

    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    vals = [r["ddG"] for r in out]
    print("\n" + "=" * 70)
    print(f"{len(vals)} designs scored")
    print(f"ddG kcal/mol -- min {min(vals):.2f}  median "
          f"{sorted(vals)[len(vals)//2]:.2f}  max {max(vals):.2f}")
    bands = [("< 1  essentially free", lambda v: v < 1),
             ("1-3  mild", lambda v: 1 <= v < 3),
             ("3-6  real cost", lambda v: 3 <= v < 6),
             ("> 6  likely broken", lambda v: v >= 6)]
    for label, test in bands:
        n = sum(1 for v in vals if test(v))
        print(f"  {label:26s} {n:3d}  {'#' * n}")

    print("\nTen most stable designs:")
    print(f"  {'rank':>4} {'sample':>6} {'muts':>5} {'ddG':>7} {'SD':>6}  mutations")
    for r in out[:10]:
        print(f"  {r['rank']:>4} {r['sample']:>6} {r['n_mutations']:>5} "
              f"{r['ddG']:>7.2f} {str(r['SD']):>6}  {r['mutations'][:60]}")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()