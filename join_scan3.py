#!/usr/bin/env python3
"""
Join the single-mutant folding scan to the binding scans, by mutant index.

Run from fold_x/:
    python3 ../join_scan.py individual_list_scanE.txt

Reads   scan_single_mutants.csv
        scan_13T1/binding_antibody.csv
        scan_13T5/binding_antibody.csv
Writes  scan_joined.csv   (one row per mutation, fold + both binding ddGs)

Ignores the sample/carries/fold columns inside binding_antibody.csv -- those
come from an older foldx_index.csv and do not describe this scan.
"""
import csv, os, re, sys

IDX = re.compile(r"_(\d+)(?:_\d+)?(?:\.pdb)?\s*$", re.I)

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

def find_col(header, must_have, avoid=()):
    for h in header:
        lo = h.lower()
        if all(t in lo for t in must_have) and not any(a in lo for a in avoid):
            return h
    return None

def read_binding(path):
    """-> {mutant_index: ddG_bind}"""
    if not os.path.exists(path):
        print(f"  missing: {path}")
        return {}
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        print(f"  empty: {path}")
        return {}
    header = list(rows[0].keys())
    ddg = (find_col(header, ["bind", "ddg"])
           or find_col(header, ["ddg"], avoid=["fold"])
           or find_col(header, ["bind"], avoid=["wt", "mut", "residue", "interface"]))
    sid = (find_col(header, ["struct"]) or find_col(header, ["pdb"])
           or find_col(header, ["complex"]))
    if ddg is None or sid is None:
        print(f"  can't read {path}; columns are: {header}")
        return {}
    print(f"  {os.path.basename(os.path.dirname(path))}: "
          f"structure column '{sid}', ddG column '{ddg}'")
    out = {}
    for r in rows:
        m = IDX.search((r.get(sid) or "").strip())
        if not m:
            continue
        try:
            out[int(m.group(1))] = float(r[ddg])
        except (TypeError, ValueError):
            pass
    return out

def main():
    if len(sys.argv) < 2:
        sys.exit("usage: python3 join_scan.py <mutant-file.txt>")
    muts = read_mutations(sys.argv[1])
    print(f"{len(muts)} mutations\n")

    fold = {}
    if os.path.exists("scan_single_mutants.csv"):
        with open("scan_single_mutants.csv", newline="") as fh:
            for r in csv.DictReader(fh):
                m = IDX.search((r.get("pdb_file") or "").strip())
                if m:
                    try:
                        fold[int(m.group(1))] = float(r["total energy"])
                    except (TypeError, ValueError, KeyError):
                        pass
        print(f"  folding: {len(fold)} values from scan_single_mutants.csv")
    else:
        print("  scan_single_mutants.csv not here -- fold column will be blank")

    b1 = read_binding(os.path.join("scan_13T1", "binding_antibody.csv"))
    b5 = read_binding(os.path.join("scan_13T5", "binding_antibody.csv"))
    b2 = read_binding(os.path.join("scan_22S1", "binding_antibody.csv"))
    if not b2:
        print("  (no scan_22S1 yet -- that column will be blank)")

    with open("scan_joined.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["index", "mutation", "ddG_fold", "ddG_bind_13T1",
                    "ddG_bind_13T5", "ddG_bind_22S1", "epitope_hit"])
        for i, mut in enumerate(muts, start=1):
            f = fold.get(i, "")
            x1, x5, x2 = b1.get(i, ""), b5.get(i, ""), b2.get(i, "")
            hits = []
            for v, name in ((x1, "13T1"), (x5, "13T5"), (x2, "22S1")):
                if isinstance(v, float) and v > 0.3:
                    hits.append(name)
            rnd = lambda v: round(v, 3) if v != "" else ""
            w.writerow([i, mut, rnd(f), rnd(x1), rnd(x5), rnd(x2),
                        "+".join(hits) if hits else "none"])

    print("\nwrote scan_joined.csv\n")
    print(f"  {'mut':<8} {'fold':>7} {'13T1':>7} {'13T5':>7} {'22S1':>7}   hit")
    print("  " + "-" * 52)
    rows = []
    for i, mut in enumerate(muts, start=1):
        best = max([v for v in (b1.get(i), b5.get(i), b2.get(i))
                    if isinstance(v, float)] or [0.0])
        rows.append((best, i, mut))
    for _, i, mut in sorted(rows, reverse=True):
        f, x1, x5, x2 = fold.get(i), b1.get(i), b5.get(i), b2.get(i)
        hits = []
        for v, name in ((x1, "13T1"), (x5, "13T5"), (x2, "22S1")):
            if isinstance(v, float) and v > 0.3:
                hits.append(name)
        fmt = lambda v: f"{v:+7.2f}" if isinstance(v, float) else "      ."
        print(f"  {mut:<8} {fmt(f)} {fmt(x1)} {fmt(x5)} {fmt(x2)}   "
              f"{'+'.join(hits) or '-'}")

if __name__ == "__main__":
    main()