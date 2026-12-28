"""Download every experimental bond angle listed by NIST CCCBDB (Release 22).

Writes a raw CSV with one row per table row. Nothing is edited or inferred
beyond splitting the CCCBDB descriptor into atoms and bond symbols.
"""
import csv, html, re, sys, time, urllib.request, http.cookiejar, datetime

OUT = sys.argv[1]
BASE = "https://cccbdb.nist.gov/"
cj = http.cookiejar.CookieJar()
op = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(cj))
op.addheaders = [("User-Agent", "Mozilla/5.0 (angle dataset script)")]

def get(url):
    for attempt in range(8):
        try:
            return op.open(BASE + url, timeout=60).read().decode("utf-8", "replace")
        except Exception as e:
            print("  retry", attempt + 1, url, repr(e), flush=True)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError("failed " + url)

index = get("expangle1x.asp")
descs = re.findall(r'descript=(a[^"]+)">', index)
descs = list(dict.fromkeys(descs))
print(len(descs), "descriptors", flush=True)

def cell(s):
    s = re.sub(r"<[^>]+>", "", s)
    return html.unescape(s).strip()

row_re = re.compile(r"(?is)<TR>\s*<TD>(a[^<]*)</TD>\s*<TD>(.*?)</TD>\s*<TD><A HREF=\"expgeom2x\.asp\?casno=(\d+)&charge=(-?\d+)\">(.*?)</a></TD>\s*<TD>([-0-9.]+)</TD>\s*<TD>(.*?)</TD>")
today = datetime.date.today().isoformat()
rows = []
failed = []
for k, d in enumerate(descs):
    try:
        get("expangle1ax.asp?descript=" + d)
        page = get("expangle2x.asp?descript=" + d + "&all=1")
    except RuntimeError as e:
        failed.append(d); print("FAILED", d, flush=True); continue
    found = row_re.findall(page)
    for bondtype, formula, cas, charge, name, angle, comment in found:
        rows.append(dict(descriptor=cell(bondtype), formula=cell(formula), name=cell(name), casno=cas,
                         charge=charge, angle_deg=angle, comment=cell(comment),
                         source=BASE + "expangle2x.asp?descript=" + d + "&all=1", retrieved=today))
    print(k + 1, d, len(found), flush=True)
    time.sleep(1.0)

with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print("wrote", len(rows), "rows; failed descriptors:", failed, flush=True)
