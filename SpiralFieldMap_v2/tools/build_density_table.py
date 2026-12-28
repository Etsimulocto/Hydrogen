"""Build data/density_by_phase.csv and data/density_gaps.csv.

Sources, in order of use:
  1. NIST Chemistry WebBook isobars at 101325 Pa (data/webbook_raw/*.tsv, saved
     raw by fetch_webbook_isobar.py). Rows are copied as-is: temperature,
     density, and the phase label the WebBook prints.
  2. Hand-entered literature points from data/thermal_density.json, for states
     the WebBook does not cover (solid H2, liquid 4He below 2.1768 K). These
     keep their original source and review note.
  3. Solid and liquid aluminum and lead from published equations of state,
     and copper from solid expansion data and a tabulated liquid correlation.
Every element with no row gets an entry in density_gaps.csv. Nothing is
estimated for it.
"""
import csv, json, os
from metal_density import copper_rows, metal_rows

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
RAW = os.path.join(DATA, "webbook_raw")
WEBBOOK = "NIST Chemistry WebBook, SRD 69, Thermophysical Properties of Fluid Systems (isobaric, 0.101325 MPa)"
FIELDS = ["symbol", "species", "phase", "temperature_K", "pressure_Pa", "density_kg_m3", "uncertainty_kg_m3",
          "method", "source", "url", "table_or_page", "retrieved", "review_status", "used", "note"]
PHASE = {"liquid": "liquid", "vapor": "gas", "supercritical": "gas", "solid": "solid"}

rows = []
for name in sorted(os.listdir(RAW)):
    symbol = name[:-4]
    meta, urls, table = {}, [], []
    for line in open(os.path.join(RAW, name), encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith("# url: "):
            urls.append(line[7:])
        elif line.startswith("# "):
            k, v = line[2:].split(": ", 1); meta[k] = v
        elif line.startswith("Temperature"):
            header = line.split("\t")
        elif line:
            table.append(dict(zip(header, line.split("\t"))))
    seen = set()
    for r in table:
        t, d, ph = r["Temperature (K)"], r["Density (kg/m3)"], r["Phase"]
        key = (t, ph)
        if key in seen:  # segment overlap at the joining temperature
            continue
        seen.add(key)
        url = urls[0] if float(t) <= 300 else urls[-1]
        rows.append(dict(symbol=symbol, species=meta["species"], phase=PHASE.get(ph, ph), temperature_K=t,
                         pressure_Pa="101325", density_kg_m3=d, uncertainty_kg_m3="",
                         method="reference equation of state", source=WEBBOOK, url=url,
                         table_or_page="isobar query", retrieved=meta["retrieved"], review_status="verified",
                         used="yes", note="WebBook phase label: " + ph))

webbook_symbols = {r["symbol"] for r in rows}
for r in json.load(open(os.path.join(DATA, "thermal_density.json"), encoding="utf-8")):
    # Hand points are used only where the WebBook has no data for that phase and temperature.
    covered = r["symbol"] in webbook_symbols and r["phase"] != "solid" and r["temperature_K"] > 2.1768
    rows.append(dict(symbol=r["symbol"], species="H2 (normal hydrogen)" if r["symbol"] == "H" else "4He",
                     phase=r["phase"], temperature_K=r["temperature_K"], pressure_Pa=r["pressure_Pa"],
                     density_kg_m3=r["density_kg_m3"], uncertainty_kg_m3="", method="literature value",
                     source=r["source"], url=r["url"], table_or_page="", retrieved="2026-11-29",
                     review_status="ambiguous_scan" if "ambiguous" in r.get("review", "") or "misaligned" in r.get("review", "") else "verified",
                     used="no" if covered else "yes",
                     note=("Superseded by the WebBook isobar. " if covered else "") + r["note"] + " " + r.get("review", "")))

rows.extend(metal_rows("2026-11-29"))
rows.extend(copper_rows("2026-11-30"))
rows.sort(key=lambda r: (r["symbol"], float(r["temperature_K"]), r["phase"]))
with open(os.path.join(DATA, "density_by_phase.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS); w.writeheader(); w.writerows(rows)

elements = json.load(open(os.path.join(HERE, "ELEMENTS7.1", "elements.json"), encoding="utf-8"))
phases = {r["element_id"]: r for r in json.load(open(os.path.join(HERE, "ELEMENTS7.1", "phase_transitions.json"), encoding="utf-8"))}
have = {r["symbol"] for r in rows if r["used"] == "yes"}
with open(os.path.join(DATA, "density_gaps.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["symbol", "z", "status", "elements71_single_density", "what_is_needed"])
    for e in sorted(elements, key=lambda e: e["z"]):
        if e["symbol"] in have:
            continue
        p = phases.get(e["element_id"], {})
        dens = next((p[k] for k in p if "density" in k.lower() and isinstance(p[k], (int, float))), "")
        w.writerow([e["symbol"], e["z"], "no_temperature_dependent_density",
                    dens, "density vs temperature at 1 atm for each phase it passes through (solid expansion, liquid at melt, gas)"])
print(len(rows), "rows;", len(have), "elements with data;", 118 - len(have), "gaps")
