"""Adds the files in data/cod/ (Crystallography Open Database, public domain) to a copy of the mineral database the other scripts read.

  pip install gemmi
  python cards/add_cod.py amcsd_cif1.db merged.db
then run build_crystals.py and build_layers.py on merged.db. New ids are the COD numbers.
Files are listed in data/cod/list.csv: name on the map, then COD numbers in order of preference. The first one that reads cleanly is used.
"""
import csv, json, math, os, re, shutil, sqlite3, sys
from base64 import b64encode
import gemmi, numpy as np
from build_crystals import corners, composition, SYM
HERE = os.path.dirname(os.path.abspath(__file__)); COD = os.path.join(HERE, "data", "cod")
def val(s):
    """'5.29(1)' -> 5.29; unknown -> None"""
    v = gemmi.cif.as_number(s) if s else math.nan
    return None if math.isnan(v) else v
pack = lambda a: b64encode(np.round(np.array(a, float)*4e6).astype("<i4").tobytes()).decode()
def read(path, name):
    b = gemmi.cif.read(path).sole_block(); q = lambda *k: next((gemmi.cif.as_string(v) for v in map(b.find_value, k) if v and v not in ("?", ".")), "")
    ops = next((o for o in ([gemmi.cif.as_string(x) for x in b.find_values(t)] for t in ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz", "_space_group_symop.operation_xyz")) if o), None)
    if not ops: return None, "no symmetry list"
    F = ["label", "?type_symbol", "fract_x", "fract_y", "fract_z", "?occupancy", "?U_iso_or_equiv", "?B_iso_or_equiv"]; A = []
    for r in b.find("_atom_site_", F):
        g = lambda i: gemmi.cif.as_string(r[i]) if r.has(i) else ""
        e = (re.match(r"[A-Z][a-z]?", g(1).strip().capitalize()) or [""])[0] if g(1) else ""; l = g(0)
        if not e:
            if re.match(r"(Wat|WAT|OW|Ow|OH|Oh|O-H|H2O|H3O)", l): e = "O"
            elif re.match(r"(HOH|H|D)(?![a-z])", l): e = "H"
            else: e = next((s for s in (l[:2].capitalize() if re.match(r"[A-Z][a-z]", l) else "", l[:1]) if s in SYM), "")
        e = "H" if e == "D" else e; p = [val(r[i]) for i in (2, 3, 4)]
        if e not in SYM: return None, "unknown atom "+l
        if None in p: 
            if e == "H": continue
            return None, "position missing"
        o = val(g(5)); u = val(g(6)); bi = val(g(7)); u = u if u is not None else bi/(8*math.pi**2) if bi is not None else 0
        A.append((e, *p, 1 if o is None else o, u if 0 < u < .5 else 0))
    if not A: return None, "no atoms"
    n = {}; lab = [n.__setitem__(a[0], n.get(a[0], 0)+1) or a[0]+str(n[a[0]]) for a in A]
    f = q("_chemical_formula_sum").replace("D", "H") if "Dy" not in q("_chemical_formula_sum") else q("_chemical_formula_sum"); parts = composition(f)
    if not parts or not set(parts) <= SYM: return None, "formula not understood"
    if {a[0] for a in A}-set(parts): return None, "atoms not in the formula: "+" ".join({a[0] for a in A}-set(parts))
    heavy = set(parts)-{"H"}-{a[0] for a in A}
    if heavy: return None, "atoms missing from the file: "+" ".join(heavy)
    t = val(q("_diffrn_ambient_temperature", "_cell_measurement_temperature")); title = re.sub(r"\s+", " ", q("_publ_section_title"))
    cell = {k: val(q("_cell_"+k)) for k in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")}
    if None in cell.values(): return None, "cell missing"
    if t is not None and not 270 <= t <= 310 and not re.search(r"\bT\s*=", title): title += f" T = {t:g} K"
    r = dict(formula=f, pub_title=title, compound="", formula_title="", atoms_sites=json.dumps(lab), symmetry_xyz=json.dumps([o.replace(" ", "") for o in ops]),
        **dict(zip(("a", "b", "c", "alpha", "beta", "gamma"), (f"{v:g}" for v in cell.values()))), atoms_occupancy=pack([a[4] for a in A]), atoms_u_iso=pack([a[5] for a in A]) if any(a[5] for a in A) else "0",
        **{f"atoms_{x}": pack([a[i] for a in A]) for i, x in ((1, "x"), (2, "y"), (3, "z"))}, atoms_aniso_label="[]", **{"atoms_aniso_u"+x: "0" for x in ("11", "22", "33", "12", "13", "23")},
        hm=q("_symmetry_space_group_name_H-M", "_space_group_name_H-M_alt"), journal=q("_journal_name_full") or "Crystallography Open Database", volume=q("_journal_volume"), year=int(val(q("_journal_year")) or 0), page=q("_journal_page_first"))
    try: res, why = corners(r, parts, True)
    except (ValueError, TypeError) as e: return None, "could not be read: "+str(e)
    return (r, "") if res else (None, why or "no angles found")
if __name__ == "__main__":
    src, out = sys.argv[1:3]; shutil.copy(src, out); db = sqlite3.connect(out); have = {n.lower() for n, in db.execute("select name from minerals")}; ok = 0
    nxt = lambda t: db.execute(f"select max(id)+1 from {t}").fetchone()[0]
    for row in csv.DictReader(open(os.path.join(COD, "list.csv"), encoding="utf-8")):
        why = "no files"
        for c in row["cod_ids"].split():
            r, why = read(os.path.join(COD, c+".cif"), row["name"])
            if r: break
            print("  skipped", row["name"], c, why)
        else: continue
        got = db.execute("select id from minerals where lower(name)=?", (row["name"].lower(),)).fetchone(); m = got[0] if got else nxt("minerals")
        if not got: db.execute("insert into minerals values (?,?)", (m, row["name"]))
        s, p = nxt("spacegroups"), nxt("publications")
        db.execute("insert into spacegroups values (?,?,?,?)", (s, f"{r['hm']}%COD{c}", r.pop("symmetry_xyz"), "None"))
        db.execute("insert into publications values (?,?,?,?,?,?)", (p, r.pop("journal"), r.pop("volume"), r.pop("year"), r.pop("page")+f", COD {c}", "")); r.pop("hm")
        r.update(id=int(c), mineral_id=m, spacegroup_id=s, publication_id=p); db.execute(f"insert into cif ({','.join(r)}) values ({','.join('?'*len(r))})", list(r.values())); ok += 1
    db.commit(); print(ok, "crystals added")
