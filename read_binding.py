#!/usr/bin/env python3
"""
read_binding.py -- binding ddG from FoldX AnalyseComplex output.

Reads every Interaction_*.fxout in a folder, pairs each mutant with its
matched wild type, and reports ddG of binding = mutant - WT.
Positive means weakened binding, which is what a hypoallergen wants.

Usage:
    python3 read_binding.py ac_13T1 --label 13T1
    python3 read_binding.py ac_13T5 --label 13T5 --csv binding_13T5.csv
"""

import argparse
import csv
import glob
import os
import re
import sys

# complex_Repair_N  ->  which design, and its folding ddG
DESIGNS = {
    1: dict(line=12, sample=8,  fold=-3.34, carries="R147E only"),
    2: dict(line=16, sample=14, fold=-2.70, carries="both"),
    3: dict(line=17, sample=15, fold=-5.01, carries="both"),
    4: dict(line=24, sample=32, fold=-4.30, carries="neither"),
    5: dict(line=26, sample=36, fold=-4.39, carries="E114R only"),
}


def parse(path):
    """Return (is_wt, index, interaction_energy, n_interface) or None."""
    with open(path) as fh:
        lines = [l.rstrip("\n") for l in fh]
    hdr = next((i for i in range(len(lines))
                if lines[i].split("\t")[0].strip() == "Pdb"), None)
    if hdr is None:
        return None
    cols = [c.strip() for c in lines[hdr].split("\t")]
    try:
        ie = cols.index("Interaction Energy")
    except ValueError:
        sys.exit(f"No 'Interaction Energy' column in {path}: {cols[:8]}")
    nres = cols.index("Interface Residues") if "Interface Residues" in cols else None

    for l in lines[hdr + 1:]:
        parts = l.split("\t")
        if len(parts) <= ie or not parts[0].strip():
            continue
        name = os.path.basename(parts[0].strip())
        m = re.search(r"(WT_)?complex\d*_Repair_(\d+)", name)
        if not m:
            continue
        return (bool(m.group(1)), int(m.group(2)), float(parts[ie]),
                parts[nres].strip() if nres else "")
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", help="folder of Interaction_*.fxout files")
    ap.add_argument("--label", default="antibody")
    ap.add_argument("--csv")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.folder, "Interaction_*.fxout")))
    if not files:
        sys.exit(f"No Interaction_*.fxout in {args.folder}")

    mut, wt, nres = {}, {}, {}
    for f in files:
        r = parse(f)
        if r is None:
            print(f"!! could not parse {os.path.basename(f)}")
            continue
        is_wt, idx, energy, n = r
        (wt if is_wt else mut)[idx] = energy
        if not is_wt:
            nres[idx] = n

    print(f"\n=== {args.label} ===")
    print(f"{len(mut)} mutant and {len(wt)} wild-type structures parsed\n")
    missing = set(mut) ^ set(wt)
    if missing:
        print(f"!! unpaired structures: {sorted(missing)}\n")

    rows = []
    for idx in sorted(set(mut) & set(wt)):
        d = DESIGNS.get(idx, {})
        ddg = mut[idx] - wt[idx]
        rows.append({
            "structure": f"complex_Repair_{idx}",
            "sample": d.get("sample", "?"),
            "carries": d.get("carries", "?"),
            "folding_ddG": d.get("fold", ""),
            "binding_WT": round(wt[idx], 2),
            "binding_mut": round(mut[idx], 2),
            "binding_ddG": round(ddg, 2),
            "interface_residues": nres.get(idx, ""),
        })

    print(f"  {'struct':18s} {'sample':>6} {'carries':<12} {'fold':>6} "
          f"{'WT':>8} {'mut':>8} {'ddG_bind':>9}")
    print("  " + "-" * 74)
    for r in sorted(rows, key=lambda x: -x["binding_ddG"]):
        print(f"  {r['structure']:18s} {str(r['sample']):>6} {r['carries']:<12} "
              f"{str(r['folding_ddG']):>6} {r['binding_WT']:>8.2f} "
              f"{r['binding_mut']:>8.2f} {r['binding_ddG']:>+9.2f}")

    print("\n  positive ddG = weaker binding = what a hypoallergen wants")
    byg = {}
    for r in rows:
        byg.setdefault(r["carries"], []).append(r["binding_ddG"])
    print("\n  by validated-substitution content:")
    for k in ("both", "E114R only", "R147E only", "neither"):
        if k in byg:
            v = byg[k]
            print(f"    {k:<12} n={len(v)}  mean ddG {sum(v)/len(v):+.2f}")

    path = args.csv or os.path.join(args.folder, f"binding_{args.label}.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\n  wrote {path}")


if __name__ == "__main__":
    main()