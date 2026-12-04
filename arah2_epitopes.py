"""
epitope_map2.py -- Ara h 2 conformational epitope map for PyMOL
"""

from pymol import cmd


OBJ  = ""         # "" = auto-detect; or set e.g. "8g4p"
AG   = "chain E"  # Ara h 2 chain
BASE = "grey80"   # colour for everything not in an epitope
LABELS = 0        # 1 = auto-label the patches; 0 = clean, no text

C_13T1, C_13T5, C_22S1 = "blue", "orange", "magenta"
C_SHARED, C_SS, C_TCELL, C_FREE = "red", "yellow", "cyan", "green"


EPITOPES = {
    "e_13T1": ([34, 35, 37, 38, 39, 40, 41, 42, 43, 46,
                111, 112, 114, 115, 118, 119], C_13T1),
    "e_13T5": ([39, 40, 41, 44, 86, 88, 89, 90, 92, 93, 94, 96, 97,
                139, 140, 141, 142], C_13T5),
    "e_22S1": ([100, 102, 109, 131, 134, 138,
                142, 143, 144, 145, 146, 147, 148, 150], C_22S1),
}
TCELL_WINDOWS = [(35, 50), (94, 110), (131, 144)]
CYS = [33, 45, 91, 92, 104, 106, 140, 148]
DESIGNABLE = [34, 86, 88, 89, 90, 93, 111, 112, 114, 115, 118, 119,
              145, 146, 147, 150]

KEY = [("13T1 epitope", C_13T1), ("13T5 epitope", C_13T5),
       ("22S1 epitope", C_22S1), ("shared by two", C_SHARED),
       ("disulfide", C_SS), ("designable", C_FREE)]
PATCHES = [("e_13T1", "13T1", C_13T1), ("e_13T5", "13T5", C_13T5),
           ("e_22S1", "22S1", C_22S1)]

_AG_SEL = None   # set by build(), used by legend()



def _label_style(obj, color, size):
    cmd.hide("everything", obj)
    cmd.show("labels", obj)
    cmd.set("label_color", color, obj)
    cmd.set("label_size", size, obj)
    cmd.set("label_font_id", 7, obj)
    cmd.set("label_outline_color", "white", obj)


def epitope_labels():
    """Label each epitope patch at its centre, coloured to match."""
    cmd.set("float_labels", 1)
    for sel, text, color in PATCHES:
        obj = "lab_" + text
        cmd.delete(obj)
        if cmd.count_atoms(sel) == 0:
            print(f"!! '{sel}' is empty -- run this script first")
            continue
        cmd.pseudoatom(obj, pos=cmd.centerofmass(sel), label=text)
        _label_style(obj, color, 18)


def legend():
    """Colour key in the top-left of the CURRENT view."""
    if _AG_SEL is None:
        print("!! run this script first")
        return
    for i in range(len(KEY)):
        cmd.delete("key_%02d" % i)
    v = cmd.get_view()
    R, origin = v[0:9], v[12:15]
    (x1, y1, z1), (x2, y2, z2) = cmd.get_extent(_AG_SEL)
    span = max(x2 - x1, y2 - y1, z2 - z1)
    dy, x0, y0 = span * 0.11, -span * 0.80, span * 0.55
    for i, (text, color) in enumerate(KEY):
        cx, cy, cz = x0, y0 - i * dy, 0.0          # camera-space offsets
        world = [origin[0] + R[0] * cx + R[3] * cy + R[6] * cz,
                 origin[1] + R[1] * cx + R[4] * cy + R[7] * cz,
                 origin[2] + R[2] * cx + R[5] * cy + R[8] * cz]
        obj = "key_%02d" % i
        cmd.pseudoatom(obj, pos=world, label=text)
        _label_style(obj, color, 15)
    cmd.set("float_labels", 1)
    print("legend placed -- re-run `legend` if you rotate")


def clear_legend():
    for i in range(len(KEY)):
        cmd.delete("key_%02d" % i)
    for _, t, _ in PATCHES:
        cmd.delete("lab_" + t)



def build():
    global _AG_SEL
    obj = OBJ
    if not obj:
        objs = [o for o in cmd.get_object_list()
                if cmd.count_atoms(f"{o} and polymer.protein")]
        if not objs:
            print("!! No protein loaded. Try:  fetch 8g4p, async=0")
            return
        obj = objs[0]
        print(f"[auto] using object '{obj}'")

    ag = f"{obj} and {AG} and polymer.protein"
    if cmd.count_atoms(ag) == 0:
        print(f"!! No atoms in '{ag}'. Chains present: {cmd.get_chains(obj)}")
        print("!! Set AG at the top of this script.")
        return
    _AG_SEL = ag

    def _valid(c):
        try:
            return cmd.get_color_index(c) != -1
        except Exception:
            return False

    for c in [C_13T1, C_13T5, C_22S1, C_SHARED, C_SS, C_TCELL, C_FREE, BASE]:
        if not _valid(c):
            print(f"!! '{c}' is not a PyMOL colour -- edit the knobs above")
            return

    def rsel(nums):
        return f"({ag}) and resi {'+'.join(str(n) for n in nums)}"

    clear_legend()
    for s in list(EPITOPES) + ["tcell", "designable", "ss_cys", "conflict"]:
        cmd.delete(s)

    # base 
    cmd.hide("everything")
    cmd.show("cartoon", ag)
    cmd.color(BASE, ag)
    cmd.set("cartoon_side_chain_helper", 1)
    cmd.set("cartoon_transparency", 0.15, obj)
    cmd.set("float_labels", 1)
    cmd.bg_color("white")

    # selections
    for name, (nums, _) in EPITOPES.items():
        cmd.select(name, rsel(nums))
    tw = [n for a, b in TCELL_WINDOWS for n in range(a, b + 1)]
    cmd.select("tcell", rsel(tw))
    cmd.select("designable", rsel(DESIGNABLE))
    cmd.select("ss_cys", rsel(CYS))
    cmd.select("conflict", "(e_13T1 or e_13T5 or e_22S1) and tcell")

    # three epitopes
    for name, (_, color) in EPITOPES.items():
        cmd.color(color, name)
        cmd.show("sticks", f"{name} and sidechain")
    cmd.color(C_SHARED, "(e_13T1 and e_13T5) or (e_13T5 and e_22S1)"
                        " or (e_13T1 and e_22S1)")
    cmd.show("sticks", "ss_cys and name CA+CB+SG")
    cmd.color(C_SS, "ss_cys and name CB+SG")
    if LABELS:
        epitope_labels()
    cmd.deselect()
    cmd.scene("01_epitopes", "store")

    # epitope / T-cell conflict
    clear_legend()
    cmd.hide("sticks")
    cmd.color(BASE, ag)
    cmd.color(C_TCELL, "tcell")
    cmd.color(C_13T5, "e_13T1 or e_13T5 or e_22S1")
    cmd.color(C_SHARED, "conflict")
    cmd.show("sticks", "conflict and sidechain")
    cmd.deselect()
    cmd.scene("02_conflict", "store")

    # designable positions
    cmd.hide("sticks")
    cmd.color(BASE, ag)
    cmd.color("grey", "tcell")
    cmd.color(C_FREE, "designable")
    cmd.show("sticks", "designable and sidechain")
    cmd.show("spheres", "designable and name CB")
    cmd.set("sphere_scale", 0.3, "designable")
    cmd.deselect()
    cmd.scene("03_designable", "store")

    cmd.scene("01_epitopes", "recall")
    if LABELS:
        epitope_labels()

 
    present = set()
    cmd.iterate(f"({ag}) and name CA", "present.add(resv)",
                space={"present": present})
    union = set().union(*[set(v[0]) for v in EPITOPES.values()])
    print("=" * 62)
    for name, (nums, color) in EPITOPES.items():
        miss = sorted(set(nums) - present)
        print(f"  {name[2:]:5s} {len(nums):3d} residues ({color})"
              + (f"   MISSING from model: {miss}" if miss else ""))
    print(f"  union {len(union):3d} residues of {len(present)} modelled")
    print(f"  conflict with T-cell windows: {len(union & set(tw))}")
    print(f"  DESIGNABLE {len(DESIGNABLE)}: {DESIGNABLE}")
    print("  scenes: 01_epitopes  02_conflict  03_designable")
    print("  commands: epitope_labels | legend | clear_legend")
    print("=" * 62)


cmd.extend("epitope_labels", epitope_labels)
cmd.extend("legend", legend)
cmd.extend("clear_legend", clear_legend)
build()