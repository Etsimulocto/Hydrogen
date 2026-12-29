"""Freeze everything the map is made of into plain files that any program can read without touching the web page.

  python cards/make_pack.py amcsd_cif1.db 1.0.0        writes cards/release/v1.0.0/ and cards/release/gods-palette-data-1.0.0.zip

A finished version is never changed: the script stops if that version is already there. Next change, next number.
"""
import sys; VER = sys.argv.pop(2) if len(sys.argv) > 2 else sys.exit("give the database and a version number")
from build_layers import *
import csv, shutil, datetime, zipfile, subprocess
DST = os.path.join(HERE, "release", "v"+VER)
if os.path.exists(DST): sys.exit("version "+VER+" is already frozen")
os.makedirs(os.path.join(DST, "tests")); os.makedirs(os.path.join(DST, "data"))
KIND = {"c": "crystal", "m": "molecule, angles measured", "f": "molecule, shape calculated"}; kd = {i["id"]: KIND[i["kind"]] for i in items}
def placed(n):
    if n["id"] in kd: return "formula"
    if n["kind"] == 4: return "crystal pattern" if n["cloud"] is not None else "average of its parts"
    return "by hand" if n["layer"] < 3 else "waiting ring, no angles" if n["layer"] == 3 and n["cloud"] is None else "seats.json"
six = lambda v: ["" if v is None else f"{x:.6f}" for x in v] if v is not None else ["", "", ""]
D_ = {i["id"]: aim(X[k]) for k, i in enumerate(items)}
with open(os.path.join(DST, "things.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow("id name formula layer kind placed_by dir_x dir_y dir_z radius x y z cloud_x cloud_y cloud_z source".split())
    for n in N_:
        r = float(np.linalg.norm(n["p"])); k = kd.get(n["id"]) or ("mix" if n["kind"] == 4 else ["zero point", "particle", "particle", "element", "corner"][n["layer"]])
        w.writerow([re.sub(r"\s+", " ", str(v)).strip() if isinstance(v, str) else v for v in [n["id"], n["name"], n["f"], n["layer"], k, placed(n), *six(D_.get(n["id"], n["p"]/r if r else n["p"])), f"{r:.6f}", *six(n["p"]), *six(n["cloud"]), n["src"]]])
with open(os.path.join(DST, "fingerprints.csv"), "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow(["id"]+[f"d{int(g)}" for g in GRID])
    for k, i in enumerate(items): w.writerow([i["id"]]+[f"{v:.7f}" for v in X[k]])
with open(os.path.join(DST, "corner_angles.jsonl"), "w", encoding="utf-8") as f:
    for i in items: f.write(json.dumps(dict(id=i["id"], corners=[dict(at=e, neighbors=int(n) or None, bonded_to=nb.split("/") if nb else [], angles_deg=[round(float(a), 4) for a in g]) for e, n, nb, g in i["sh"]]), separators=(",", ":"))+"\n")
json.dump(dict(version=VER, grid_deg=[float(g) for g in GRID], smear_deg=SMEAR, mean=M_.tolist(), axes=A_.tolist(), scale=float(SC), median=MED.tolist(), spread=STD.tolist(), axes_fitted_on=2336, layer_radius=LR, steps=[
    "One corner: for each grid angle t, add exp(-((t-a)/smear)^2/2) + exp(-((360-t-a)/smear)^2/2) over the corner's angles a, then divide by the sum over the grid.",
    "Fingerprint = square root of the average of its corners' curves.",
    "cloud = scale * axes * (fingerprint - mean).",
    "direction (dir) = (cloud - median) / spread, made length 1.",
    "drawn place (x, y, z) = dir nudged by up to about one degree so twins don't hide each other, times radius. The nudge: with h(k) = the first 8 hex digits of md5(id + str(k)) / 2^32, turn = 2*pi*h(1), r = 0.018*sqrt(h(2)), a = unit(dir x (0.3, 1, 0.2)), b = dir x a, new = unit(dir + r*(cos(turn)*a + sin(turn)*b)).",
    "radius: crystals 11 + 0.42*(min(8, number of elements) - 1); molecules 8.2 + 0.22*log2(max(2, atoms in the formula))."]), open(os.path.join(DST, "placing.json"), "w"), indent=1)
shutil.copy(SEATS, os.path.join(DST, "seats.json"))
T_ = "fair_test.csv fair_haze.csv structure_test.csv structure_space_test.csv structure_blur_test.csv crystal_test.csv cube_test.csv reaction_test_locked.json reaction_test.csv energy_test_locked.json energy_test.csv hump_test.csv magnet_rule_locked.json magnet_test.csv magnet_final_test.csv magnet_bridges.csv constellation_test_locked.json constellations_raw.json constellations.csv".split()
F_ = "elements.csv element_spin.csv crystals.csv crystal_corners.csv molecules.csv angles.csv famous.csv famous_shapes.json small_shapes.json small_shapes.csv melting.csv magnets.json reaction_things.csv reactions_known.txt reaction_paths.json structure_paths.csv particles.csv mixes.txt blends.csv links.csv".split()
for d, l in (("tests", T_), ("data", F_)):
    for x in l: shutil.copy(os.path.join(OUT, x), os.path.join(DST, d, x))
for x in ("README.md", "check.py"): shutil.copy(os.path.join(HERE, "release", x), os.path.join(DST, x))
files = {}
for r_, _, fs_ in os.walk(DST):
    for x in sorted(fs_):
        p = os.path.join(r_, x); b = open(p, "rb").read(); files[os.path.relpath(p, DST).replace(os.sep, "/")] = dict(bytes=len(b), lines=b.count(b"\n"), sha256=hashlib.sha256(b).hexdigest())
json.dump(dict(name="God's Palette data", version=VER, made=datetime.date.today().isoformat(), built_from_commit=subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=HERE).stdout.strip(), counts={k: sum(v == k for v in kd.values()) for k in KIND.values()} | {"dots": len(N_)}, files=dict(sorted(files.items()))), open(os.path.join(DST, "MANIFEST.json"), "w"), indent=1)
z = os.path.join(HERE, "release", f"gods-palette-data-{VER}.zip")
with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as f:
    for x in ["MANIFEST.json", *sorted(files)]: f.write(os.path.join(DST, x), f"gods-palette-data-{VER}/{x}")
print("frozen", VER, "|", len(files)+1, "files |", round(sum(v["bytes"] for v in files.values())/1e6, 1), "MB, zipped", round(os.path.getsize(z)/1e6, 1))
