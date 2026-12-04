#!/usr/bin/env python3
"""
FoldX BuildModel output -> CSV, one row per MUTATION (replicates averaged).

Usage, from the folder holding the .fxout files:
    python3 scan_to_csv2.py individual_list_scanE.txt

Groups rows by the mutant index in the filename (ara_Repair_<N>_<run>.pdb),
so --numberOfRuns=3 gives one averaged row per mutation, not three rows.
Writes scan_stability.csv
"""
import csv, glob, os, re, statistics, sys

KEEP = [
    "total energy", "Backbone Hbond", "Sidechain Hbond", "Van der Waals",
    "Electrostatics", "Solvation Polar", "Solvation Hydrophobic",
    "Van der Waals clashes", "entropy sidechain", "entropy mainchain",
]
IDX_RE = re.compile(r"_(\d+)_\d+\.pdb$", re.I)

def read_mutations(path):
    muts = []
    with open(path) as fh:
        for line in fh:
            line = line.strip().rstrip(";")
            if not line:
                continue
            clean = []
            for p in [x.strip() for x in line.split(",") if x.strip()]:
                if len(p) >= 4 and p[1].isalpha() and p[2].isdigit():
                    clean.append(p[0] + p[2:])          # QE88L -> Q88L
                else:
                    clean.append(p)
            muts.append("+".join(clean))
    return muts

def read_fxout(path):
    header, rows = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if header is None:
                if line.split("\t")[0].strip().lower() == "pdb":
                    header = [h.strip() for h in line.split("\t")]
                continue
            cells = [c.strip() for c in line.split("\t")]
            if len(cells) >= 2:
                rows.append(cells)
    return header, rows

def main():
    if len(sys.argv) < 2:
        sys.exit("usage: python3 scan_to_csv2.py <mutant-file.txt>")
    mutfile = sys.argv[1]
    if not os.path.exists(mutfile):
        sys.exit(f"can't find {mutfile} -- run this from the folder that has it")

    cands = sorted(glob.glob("Dif_*.fxout")) or sorted(glob.glob("Average_*.fxout"))
    if not cands:
        sys.exit("no Dif_*.fxout or Average_*.fxout here")
    src, kind = cands[0], ("Dif" if cands[0].startswith("Dif") else "Average")
    print(f"reading   {src}   ({kind})")
    print(f"modified  {__import__('time').ctime(os.path.getmtime(src))}")

    muts = read_mutations(mutfile)
    header, rows = read_fxout(src)
    if header is None:
        sys.exit(f"no 'Pdb' header line found in {src}")
    rows = [r for r in rows if not os.path.basename(r[0]).startswith("WT_")]

    # group by mutant index parsed from the filename
    groups = {}
    for r in rows:
        m = IDX_RE.search(os.path.basename(r[0]))
        key = int(m.group(1)) if m else None
        groups.setdefault(key, []).append(r)
    order = sorted(k for k in groups if k is not None)

    reps = sorted({len(v) for v in groups.values()})
    print(f"\n{len(rows)} data rows -> {len(order)} distinct mutants, "
          f"{reps if len(reps) > 1 else reps[0]} replicate(s) each")
    print(f"{len(muts)} mutations listed in {mutfile}")

    if len(order) != len(muts):
        print("\n  *** MISMATCH ***")
        print(f"  The .fxout has {len(order)} mutants but your mutant file lists {len(muts)}.")
        print("  Most likely this .fxout is left over from a DIFFERENT run.")
        print("  Mutations beyond the list are written as '?'. Do not trust the labels.")

    idx = {n: i for i, n in enumerate(header)}
    cols = [c for c in KEEP if c in idx]

    with open("scan_stability.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mutant_index", "mutation", "n_runs"] + cols + ["total_energy_SD"])
        for k in order:
            g = groups[k]
            mut = muts[k - 1] if 1 <= k <= len(muts) else "?"
            vals = []
            for c in cols:
                xs = []
                for r in g:
                    try:
                        xs.append(float(r[idx[c]]))
                    except (ValueError, IndexError):
                        pass
                vals.append(round(statistics.fmean(xs), 3) if xs else "")
            te = []
            for r in g:
                try:
                    te.append(float(r[idx["total energy"]]))
                except (ValueError, IndexError, KeyError):
                    pass
            sd = round(statistics.stdev(te), 3) if len(te) > 1 else 0.0
            w.writerow([k, mut, len(g)] + vals + [sd])

    print("\nwrote scan_stability.csv")
    if kind == "Dif":
        print("'total energy' = folding ddG, kcal/mol. Negative = FoldX calls it more stable than WT.")
    else:
        print("Average file: 'total energy' is absolute, NOT a ddG. Use Dif_*.fxout for ddG.")

    print()
    ranked = []
    for k in order:
        mut = muts[k - 1] if 1 <= k <= len(muts) else "?"
        xs = []
        for r in groups[k]:
            try:
                xs.append(float(r[idx["total energy"]]))
            except (ValueError, IndexError, KeyError):
                pass
        if xs:
            ranked.append((statistics.fmean(xs), k, mut))
    for v, k, mut in sorted(ranked):
        print(f"  {k:>3}  {mut:<10} {v:+7.2f}")

if __name__ == "__main__":
    main()