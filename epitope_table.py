#!/usr/bin/env python3
"""
epitope_table.py

Requires gemmi and numpy.
"""
import csv, sys
import gemmi
import numpy as np

CUTOFF = 4.5
AA3 = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE "
          "PRO SER THR TRP TYR VAL".split())
TCELL = {"T1": (35, 50), "T2": (94, 110), "T3": (131, 144)}


def chains(path):
    st = gemmi.read_structure(path)
    st.remove_alternative_conformations(); st.remove_hydrogens(); st.remove_waters()
    return {c.name: [r for r in c if r.name in AA3] for c in st[0]}


def ents(path):
    b = gemmi.cif.read(path).sole_block()
    d = {r[0]: r[1].strip("'\"") for r in b.find('_entity.', ['id', 'pdbx_description'])}
    out = {}
    for e, s in zip(b.find_values('_entity_poly.entity_id'),
                    b.find_values('_entity_poly.pdbx_strand_id')):
        out.setdefault(d[e], []).extend(x.strip() for x in s.split(','))
    return out


def pick(ent, *words):
    hits = [c for desc, chs in ent.items()
            if all(w.lower() in desc.lower() for w in words) for c in chs]
    if not hits:
        raise SystemExit(f"no entity matching {words}: {list(ent)}")
    return hits


def xyz(residues):
    pts, owner = [], []
    for i, r in enumerate(residues):
        for a in r:
            pts.append([a.pos.x, a.pos.y, a.pos.z]); owner.append(i)
    return np.asarray(pts), np.asarray(owner)


def contacts(antigen, partners, cutoff=CUTOFF):
    A, owner = xyz(antigen)
    B, _ = xyz([r for ch in partners for r in ch])
    hits = set()
    for s in range(0, len(B), 2000):
        d = np.linalg.norm(A[:, None, :] - B[s:s + 2000][None, :, :], axis=-1)
        for i in np.where((d <= cutoff).any(axis=1))[0]:
            hits.add(antigen[owner[i]].seqid.num)
    return hits


def main(p1, p2, out="arah2_epitopes.csv"):
    g, eg = chains(p1), ents(p1)
    d, ed = chains(p2), ents(p2)
    ag = g[pick(eg, 'ara h 2')[0]]
    aa = {r.seqid.num: gemmi.find_tabulated_residue(r.name).one_letter_code.upper()
          for r in ag}

    epi = {}
    for ab in ('13T1', '13T5'):
        epi[ab] = contacts(ag, [g[c] for c in pick(eg, ab, 'heavy') + pick(eg, ab, 'light')])
    for ab in ('13T1', '22S1'):
        hits = set()
        for h, l in zip(pick(ed, ab, 'heavy'), pick(ed, ab, 'light')):
            for a in pick(ed, 'ara h 2'):
                hits |= contacts(d[a], [d[h], d[l]])
        epi.setdefault(ab, set()).update(hits)

    cys = {n for n, c in aa.items() if c == 'C'}
    rows = []
    for n in sorted(aa):
        mem = [k for k, v in epi.items() if n in v]
        win = next((k for k, (a, b) in TCELL.items() if a <= n <= b), "")
        free = bool(mem) and not win and n not in cys
        if not mem and not win:
            cat = "none"
        elif mem and win:
            cat = "conflict"
        elif mem:
            cat = "designable" if free else "epitope_cys"
        else:
            cat = "tcell_only"
        rows.append({
            "residue": n, "aa": aa[n], "label": f"{aa[n]}{n}",
            "in_13T1": int('13T1' in mem), "in_13T5": int('13T5' in mem),
            "in_22S1": int('22S1' in mem), "n_antibodies": len(mem),
            "tcell_window": win, "is_cysteine": int(n in cys),
            "designable": int(free), "category": cat,
        })

    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

    def seq(ns):
        ns = sorted(ns); segs = []; s = p = ns[0]
        for n in ns[1:]:
            if n == p + 1: p = n
            else: segs.append((s, p)); s = p = n
        segs.append((s, p))
        return ' '.join(f"{a}-{b}:{''.join(aa.get(i,'?') for i in range(a,b+1))}"
                        if a != b else f"{a}:{aa.get(a,'?')}" for a, b in segs)

    print("SEQUENCE VERIFICATION")
    for ab in ('13T1', '13T5', '22S1'):
        print(f"  {ab} ({len(epi[ab])}): {seq(epi[ab])}")
    print("\n  T-cell windows (PDB numbering, Prickett = -3):")
    for k, (a, b) in TCELL.items():
        print(f"    {a}-{b}  {''.join(aa.get(i,'?') for i in range(a,b+1))}"
              f"   (Prickett {a-3}-{b-3})")
    print()
    for cat in ("designable", "conflict", "epitope_cys", "tcell_only", "none"):
        sel = [r["label"] for r in rows if r["category"] == cat]
        print(f"  {cat:12s} {len(sel):3d}  {', '.join(sel) if len(sel)<30 else ''}")
    print(f"\nwrote {out} ({len(rows)} rows)")


if __name__ == "__main__":
    a = sys.argv[1] if len(sys.argv) > 1 else '/mnt/user-data/uploads/f4c4c813-8G4P.cif'
    b = sys.argv[2] if len(sys.argv) > 2 else '/mnt/user-data/uploads/22812d99-8DB4.cif'
    main(a, b)