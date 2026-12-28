"""Download 1 atm density curves for the elemental fluids in the NIST Chemistry WebBook.

The WebBook thermophysical-property pages (Lemmon, McLinden & Friend, NIST SRD 69)
return reference equation-of-state values. Each query is saved raw in
data/webbook_raw/<symbol>.tsv together with its URL, so every number in
data/density_by_phase.csv can be traced back to one query.
Only species the WebBook offers are fetched; nothing is filled in for others.
"""
import os, sys, time, urllib.request, datetime

OUT = sys.argv[1]  # folder for raw TSV files
os.makedirs(OUT, exist_ok=True)

# symbol: (WebBook ID, species label)
FLUIDS = {
    "H": ("C1333740", "H2 (normal hydrogen)"),
    "He": ("C7440597", "4He"),
    "N": ("C7727379", "N2"),
    "O": ("C7782447", "O2"),
    "F": ("C7782414", "F2"),
    "Ne": ("C7440019", "Ne"),
    "Ar": ("C7440371", "Ar"),
    "Kr": ("C7439909", "Kr"),
    "Xe": ("C7440633", "Xe"),
}
BASE = ("https://webbook.nist.gov/cgi/fluid.cgi?Action=Data&Wide=on&ID={id}&Type=IsoBar&Digits=6"
        "&P=0.101325&THigh={hi}&TLow={lo}&TInc={inc}&RefState=DEF&TUnit=K&PUnit=MPa&DUnit=kg%2Fm3"
        "&HUnit=kJ%2Fmol&WUnit=m%2Fs&VisUnit=uPa*s&STUnit=N%2Fm")
# Fine steps where phases change, coarse steps at high temperature.
SEGMENTS = [(1, 300, 1), (300, 3000, 20)]

def get(url):
    for attempt in range(6):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (density table script)"})
            return urllib.request.urlopen(req, timeout=60).read().decode("utf-8", "replace")
        except Exception as e:
            print("  retry", attempt + 1, repr(e), flush=True)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(url)

today = datetime.date.today().isoformat()
for symbol, (fid, label) in FLUIDS.items():
    lines, urls = [], []
    for lo, hi, inc in SEGMENTS:
        url = BASE.format(id=fid, lo=lo, hi=hi, inc=inc)
        text = get(url)
        rows = text.strip().split("\n")
        if not rows or not rows[0].startswith("Temperature"):
            print(symbol, "segment", lo, hi, "returned no table:", rows[0][:120] if rows else "", flush=True)
            continue
        urls.append(url)
        header = rows[0]
        lines.extend(rows[1:])
        time.sleep(1.5)
    with open(os.path.join(OUT, symbol + ".tsv"), "w", encoding="utf-8") as f:
        f.write("# species: " + label + "\n# retrieved: " + today + "\n")
        for u in urls:
            f.write("# url: " + u + "\n")
        f.write(header + "\n" + "\n".join(lines) + "\n")
    print(symbol, label, len(lines), "rows", flush=True)
