#!/usr/bin/env python3
"""
check_designs.py -- audit ProteinMPNN output for the Ara h 2 hypoallergen run.

Reads the FASTA that ProteinMPNN writes, compares every design against the
native sequence, and reports:
  * mutations per design, in PDB numbering (e.g. Q34E)
  * any design that changed a position it was not allowed to
  * how often each designable position actually changed
  * designs that changed nothing (ProteinMPNN often recovers wild type)

Usage:
    python check_designs.py out/seqs/ara.pdb.fa
    python check_designs.py out/seqs/aa.pdb.fa --csv designs.csv
    python check_designs.py out/seqs/ara.pdb.fa --min-muts 4
"""

import argparse
import csv
import os
import sys

# Chain E of 8G4P, in file order. Index i (0-based) is MPNN position i+1.
# Note the jump 56 -> 85: residues 57-84 are unmodelled.
PDB_NUMBERS = [
    30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45,
    46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 85, 86, 87, 88, 89,
    90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 101, 102, 103, 104, 105,
    106, 107, 108, 109, 110, 111, 112, 113, 114, 115, 116, 117, 118, 119, 120, 121,
    122, 123, 124, 125, 126, 127, 128, 129, 130, 131, 132, 133, 134, 135, 136, 137,
    138, 139, 140, 141, 142, 143, 144, 145, 146, 147, 148, 149, 150, 151,
]

NATIVE = ("ARRCQSQLERANLRPCEQHLMQKIQRDSQHQERCCNELNEFENNQRCMCEALQQIM"
          "ENQSDRLQGRQQEQQFKRELRNLPQQCGLRAPQRCDLD")

DESIGNABLE_PDB = [34, 86, 88, 89, 90, 93, 111, 112, 114, 115, 118, 119,
                  145, 146, 147, 150]

# Two parse conventions are possible and they differ after the 57-84 gap:
#   94 residues  -> gaps skipped; use PDB_NUMBERS above
#   122 residues -> gaps padded, continuous PDB 30..151; PDB = index + 29
# The right one is chosen from the FASTA length at run time.
PDB_NUMBERS_PADDED = list(range(30, 152))

PDB2IDX = {}
ALLOWED_IDX = set()
NUMBERING = None


def choose_numbering(length):
    """Pick the index->PDB mapping that matches this FASTA."""
    global PDB2IDX, ALLOWED_IDX, NUMBERING
    if length == len(PDB_NUMBERS):
        order, NUMBERING = PDB_NUMBERS, "gaps skipped (94 residues)"
    elif length == len(PDB_NUMBERS_PADDED):
        order, NUMBERING = PDB_NUMBERS_PADDED, "gaps padded (122 residues, PDB 30-151)"
    else:
        sys.exit(
            f"FASTA has {length} residues; expected 94 (gaps skipped) or "
            f"122 (gaps padded). Is this chain E of 8G4P?")
    PDB2IDX = {p: i for i, p in enumerate(order)}
    ALLOWED_IDX = {PDB2IDX[p] for p in DESIGNABLE_PDB}
    return order


def read_fasta(path):
    """[(header, sequence), ...] in file order."""
    records, header, chunks = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header, chunks = line[1:], []
            else:
                chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def field(header, key):
    for part in header.split(","):
        part = part.strip()
        if part.startswith(key + "="):
            return part.split("=", 1)[1]
    return ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta", help="ProteinMPNN output, e.g. out/seqs/ara.pdb.fa")
    ap.add_argument("--csv", help="where to write the table "
                    "(default: alongside the FASTA as <name>_designs.csv)")
    ap.add_argument("--no-csv", action="store_true", help="skip the CSV")
    ap.add_argument("--min-muts", type=int, default=0,
                    help="only list designs with at least this many mutations")
    args = ap.parse_args()

    records = read_fasta(args.fasta)
    if not records:
        sys.exit("No sequences found -- is that the right file?")

    native = records[0][1]
    order = choose_numbering(len(native))
    globals()["PDB_NUMBERS_ACTIVE"] = order
    print(f"numbering: {NUMBERING}")
    nx = native.count("X")
    if nx:
        print(f"           {nx} unresolved (X) positions in the native sequence")
    if native.replace("X", "") != NATIVE and len(native) == len(PDB_NUMBERS):
        print("NOTE: first record differs from the stored 8G4P chain E sequence.")
        print("      Using the first record as native anyway.")
    print()

    rows, violations, changed_count = [], [], {p: 0 for p in DESIGNABLE_PDB}
    unchanged = 0

    for header, seq in records[1:]:
        if len(seq) != len(native):
            print(f"!! skipping a record of length {len(seq)}")
            continue
        muts, bad = [], []
        for i, (w, m) in enumerate(zip(native, seq)):
            if w == m:
                continue
            label = f"{w}{PDB_NUMBERS_ACTIVE[i]}{m}"
            if i in ALLOWED_IDX:
                muts.append(label)
                changed_count[PDB_NUMBERS_ACTIVE[i]] += 1
            else:
                bad.append(label)
        if bad:
            violations.append((header, bad))
        if not muts and not bad:
            unchanged += 1
        row = {
            "sample": field(header, "sample") or field(header, "id"),
            "T": field(header, "T"),
            "score": field(header, "score"),
            "seq_recovery": field(header, "seq_recovery"),
            "n_mutations": len(muts),
            "mutations": " ".join(muts),
            "n_illegal": len(bad),
            "illegal": " ".join(bad),
        }
        # one column per designable position: the residue this design put there
        for p in DESIGNABLE_PDB:
            row[f"p{p}"] = seq[PDB2IDX[p]]
        row["sequence"] = seq
        rows.append(row)

    n = len(rows)
    print("=" * 68)
    print(f"{n} designs read from {args.fasta}")
    print("=" * 68)

    if violations:
        print(f"\n!! {len(violations)} design(s) changed a position outside the")
        print("!! designable set. The fixed-positions file did not apply.")
        for header, bad in violations[:5]:
            print(f"   sample {field(header, 'sample')}: {' '.join(bad[:12])}")
        if len(violations) > 5:
            print(f"   ... and {len(violations) - 5} more")
    else:
        print("\nOK: every change falls inside the 16 designable positions.")

    print(f"\nIdentical to wild type at all 16 positions: {unchanged} / {n}")
    counts = [r["n_mutations"] for r in rows]
    if counts:
        print(f"Mutations per design: min {min(counts)}, "
              f"median {sorted(counts)[len(counts) // 2]}, max {max(counts)}")

    print("\nHow often each designable position changed:")
    print(f"  {'PDB':>5} {'MPNN':>5} {'wt':>3} {'changed':>8}   {'':<20}")
    for p in DESIGNABLE_PDB:
        idx = PDB2IDX[p]
        c = changed_count[p]
        bar = "#" * round(20 * c / n) if n else ""
        print(f"  {p:>5} {idx + 1:>5} {native[idx]:>3} {c:>5}/{n:<4} {bar}")

    shown = [r for r in rows if r["n_mutations"] >= args.min_muts]
    shown.sort(key=lambda r: -r["n_mutations"])
    print(f"\nTop designs by mutation count (>= {args.min_muts}):")
    for r in shown[:15]:
        print(f"  sample {r['sample']:>4}  {r['n_mutations']:>2} muts  "
              f"score {r['score']:>8}  {r['mutations']}")

    if not args.no_csv and rows:
        path = args.csv
        if not path:
            base = os.path.splitext(os.path.basename(args.fasta))[0]
            path = os.path.join(os.path.dirname(args.fasta) or ".",
                                base + "_designs.csv")
        rows_out = sorted(rows, key=lambda r: -r["n_mutations"])
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()))
            w.writeheader()
            w.writerows(rows_out)
        print(f"\nwrote {path}  ({len(rows_out)} rows, "
              f"{len(rows_out[0])} columns)")

        # wild-type reference row for the per-position columns
        ref = os.path.join(os.path.dirname(path) or ".", "wildtype_reference.csv")
        with open(ref, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["pdb_position", "mpnn_index", "wildtype", "times_changed",
                        "fraction_changed"])
            for p in DESIGNABLE_PDB:
                idx = PDB2IDX[p]
                w.writerow([p, idx + 1, native[idx], changed_count[p],
                            round(changed_count[p] / n, 3) if n else 0])
        print(f"wrote {ref}")


if __name__ == "__main__":
    main()