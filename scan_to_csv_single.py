#!/usr/bin/env python3
"""
Pull the LAST N data rows out of a FoldX Dif_*.fxout and label them with the
N mutations in your mutant file.

    python3 scan_to_csv4.py <mutant-file.txt> [Dif_file.fxout]

If you don't name the .fxout it looks for Dif_ara_Repair.fxout, and if there
are several Dif_ files it lists them and stops rather than guessing.
Writes scan_single_mutants.csv
"""
import csv, glob, os, re, sys

KEEP = ["total energy", "Backbone Hbond", "Sidechain Hbond", "Van der Waals",
        "Electrostatics", "Solvation Polar", "Solvation Hydrophobic",
        "Van der Waals clashes", "entropy sidechain", "entropy mainchain"]
IDX = re.compile(r"_(\d+)(?:_(\d+))?\.pdb$", re.I)

def read_mutations(path):
    out = []
    for line in open(path):
        line = line.strip().rstrip(";")
        if not line:
            continue
        parts = []
        for p in [x.strip() for x in line.split(",") if x.strip()]:
            parts.append(p[0] + p[2:] if len(p) >= 4 and p[1].isalpha() and p[2].isdigit() else p)
        out.append("+".join(parts))
    return out

def pick_source():
    cands = sorted(glob.glob("Dif_*.fxout")) + sorted(glob.glob("*/Dif_*.fxout"))
    if not cands:
        sys.exit("no Dif_*.fxout found here or one level down.\n"
                 "Pass the path:  python3 scan_to_csv4.py <mutfile> <path/to/Dif_file.fxout>")
    pref = [c for c in cands if os.path.basename(c) == "Dif_ara_Repair.fxout"]
    if len(pref) == 1:
        return pref[0]
    if len(cands) == 1:
        return cands[0]
    print("Several Dif_ files here -- say which one you mean:\n")
    for c in cands:
        print(f"    python3 {os.path.basename(sys.argv[0])} {sys.argv[1]} {c}")
    sys.exit("")

def main():
    if len(sys.argv) < 2:
        sys.exit("usage: python3 scan_to_csv4.py <mutant-file.txt> [Dif_file.fxout]")
    mutfile = sys.argv[1]
    if not os.path.exists(mutfile):
        sys.exit(f"can't find {mutfile}")

    if len(sys.argv) >= 3:
        src = sys.argv[2]
        if not os.path.exists(src):
            sys.exit(f"can't find {src}")
    else:
        src = pick_source()

    header, rows = None, []
    for line in open(src):
        line = line.rstrip("\n")
        if not line.strip():
            continue
        if header is None:
            if line.split("\t")[0].strip().lower() == "pdb":
                header = [h.strip() for h in line.split("\t")]
            continue
        cells = [c.strip() for c in line.split("\t")]
        if len(cells) >= 2 and not os.path.basename(cells[0]).startswith("WT_"):
            rows.append(cells)
    if header is None:
        sys.exit(f"no 'Pdb' header line in {src}")

    muts = read_mutations(mutfile)
    n = len(muts)
    print(f"reading {src}: {len(rows)} data rows total")
    print(f"{n} mutations in {mutfile}")
    if len(rows) < n:
        sys.exit(f"only {len(rows)} rows -- that's fewer than {n}, so this is the "
                 f"wrong .fxout. Pass the right one as a second argument.")
    if len(rows) > n:
        print(f"taking the LAST {n} rows (the first {len(rows)-n} are an earlier run)")
    block = rows[-n:]

    seen = []
    for r in block:
        m = IDX.search(os.path.basename(r[0]))
        seen.append(int(m.group(1)) if m else None)
    if seen != list(range(1, n + 1)):
        print(f"\n  *** the last rows are not indices 1..{n} in order ***")
        print("  got:", seen)
        print("  labels may be wrong -- check before using.\n")
    else:
        print(f"index check OK: last rows are 1..{n} in order\n")

    hi = {h: i for i, h in enumerate(header)}
    cols = [c for c in KEEP if c in hi]
    with open("scan_single_mutants.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mutation", "pdb_file"] + cols)
        for mut, r in zip(muts, block):
            vals = []
            for c in cols:
                try:
                    vals.append(round(float(r[hi[c]]), 3))
                except (ValueError, IndexError):
                    vals.append("")
            w.writerow([mut, os.path.basename(r[0])] + vals)
    print(f"wrote scan_single_mutants.csv  (in {os.getcwd()})\n")

    te = hi.get("total energy")
    rank = []
    for mut, r in zip(muts, block):
        try:
            rank.append((float(r[te]), mut))
        except (ValueError, IndexError, TypeError):
            pass
    print("  folding ddG, kcal/mol (negative = FoldX calls it more stable than WT)")
    for v, mut in sorted(rank):
        print(f"    {mut:<8} {v:+7.2f}")

if __name__ == "__main__":
    main()