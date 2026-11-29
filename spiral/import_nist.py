"""SPIRAL FIELD MAP | NIST experimental-angle importer v0.1
Python standard library only. Read public index and experimental tables at a
conservative request rate. Never overwrite the seed table. Keep source HTML,
formula, descriptor, comments, and rejected rows for audit.
"""
import argparse, csv, hashlib, json, re, time
from urllib.error import HTTPError, URLError
from pathlib import Path
from html.parser import HTMLParser
from urllib.request import Request, urlopen
from urllib.parse import urlencode

ROOT=Path(__file__).resolve().parent
CACHE=ROOT/"nist_cache"
BASE="https://cccbdb.nist.gov/"
DESC=re.compile(r"a([A-Z][a-z]?)([A-Z][a-z]?)([A-Z][a-z]?)$")
class Tables(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.rows=[]; self.row=None; self.cell=None
    def handle_starttag(self,tag,attrs):
        if tag=="tr": self.row=[]; self.cell=None
        elif tag in ("td","th") and self.row is not None: self.cell=[]
    def handle_data(self,data):
        if self.cell is not None: self.cell.append(data)
    def handle_endtag(self,tag):
        if tag in ("td","th") and self.cell is not None and self.row is not None:
            self.row.append(" ".join("".join(self.cell).split())); self.cell=None
        elif tag=="tr" and self.row is not None:
            self.rows.append(self.row); self.row=None; self.cell=None

def rows(html):
    parser=Tables(); parser.feed(html); return parser.rows

class RateLimitStop(Exception): pass

def fetch(url,key,delay,offline):
    CACHE.mkdir(exist_ok=True)
    path=CACHE/(key+".html")
    if path.exists(): return path.read_text(encoding="utf-8")
    if offline: raise FileNotFoundError(path)
    for attempt in range(3):
        time.sleep(delay)
        try:
            with urlopen(Request(url,headers={"User-Agent":"SpiralFieldMapResearch/0.2 (public NIST geometry import)"}),timeout=30) as f:
                html=f.read().decode(f.headers.get_content_charset() or "utf-8",errors="replace")
            path.write_text(html,encoding="utf-8")
            return html
        except HTTPError as e:
            if e.code==429:
                raise RateLimitStop("HTTP 429: stopping; respect Retry-After: "+str(e.headers.get("Retry-After","not supplied; wait before resuming"))) from e
            if e.code not in (500,502,503,504) or attempt==2: raise
            if e.headers.get("Retry-After"): raise RateLimitStop("Server requested pause: "+e.headers["Retry-After"]) from e
            time.sleep(10*2**attempt)
        except (URLError,TimeoutError):
            if attempt==2: raise
            time.sleep(10*2**attempt)

def clean(s): return s.replace(",",";").replace("\n"," ").strip()
def triple_key(r): return (min(r["a"],r["c"]),r["b"],max(r["a"],r["c"]))
def split_triples(records):
    # Hold out complete triple types, only if every element remains in training.
    groups={}
    for r in records: groups.setdefault(triple_key(r),[]).append(r)
    counts={}
    for key in groups:
        for s in set(key): counts[s]=counts.get(s,0)+1
    hold=set()
    for key in sorted(groups,key=lambda k:hashlib.sha256("|".join(k).encode()).hexdigest()):
        if len(hold)>=max(1,len(groups)//5): break
        if all(counts[s]>1 for s in set(key)):
            hold.add(key)
            for s in set(key): counts[s]-=1
    for r in records: r["split"]="test" if triple_key(r) in hold else "train"
    return hold

def new_export_run():
    base=ROOT/"exports"
    base.mkdir(exist_ok=True)
    ids=[int(m.group(1)) for p in base.iterdir() if (m:=re.fullmatch(r"run_(\d+)",p.name))]
    number=max(ids,default=0)+1
    while True:
        folder=base/f"run_{number:06d}"
        try:
            folder.mkdir()
            return number,folder
        except FileExistsError:
            number+=1

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--limit",type=int,default=25,help="Maximum distinct angle pages this run; 0 means all")
    ap.add_argument("--delay",type=float,default=5.0)
    ap.add_argument("--offline",action="store_true")
    args=ap.parse_args()
    if args.limit<0 or args.delay<5: ap.error("limit >= 0 and delay >= 5 seconds required")
    with (ROOT/"elements6_xyz.csv").open(encoding="utf-8",newline="") as f:
        elements={r["symbol"] for r in csv.DictReader(f)}
    index=fetch(BASE+"expangle1x.asp","index",args.delay,args.offline)
    keys=sorted({cell for row in rows(index) for cell in row if DESC.fullmatch(cell)})
    keys=[k for k in keys if all(s in elements for s in DESC.fullmatch(k).groups())]
    if not keys: raise RuntimeError("No valid angle descriptors parsed; no output written")
    # Prioritize distinct symbols, since repeated atoms cannot be represented by this model.
    keys.sort(key=lambda k:(len(set(DESC.fullmatch(k).groups()))!=3,k))
    if args.limit: keys=keys[:args.limit]
    audit=[]; usable=[]; failures=[]; seen=set(); stopped=False; attempted=0; consecutive_failures=0
    for j,key in enumerate(keys,1):
        attempted+=1
        url=BASE+"expangle2x.asp?"+urlencode({"all":0,"descript":key})
        try:
            table=rows(fetch(url,key,args.delay,args.offline))
        except RateLimitStop as e:
            failures.append({"descriptor":key,"error":str(e)}); print(e); stopped=True; break
        except Exception as e:
            failures.append({"descriptor":key,"error":str(e)}); print(key,e)
            consecutive_failures+=1
            if consecutive_failures>=3:
                print("Three consecutive failed pages; stopping.")
                stopped=True; break
            continue
        consecutive_failures=0
        a,b,c=DESC.fullmatch(key).groups()
        found=0
        for row in table:
            if len(row)<4 or row[0]!=key: continue
            try: val=float(row[3])
            except ValueError: continue
            if not 0<val<=180: continue
            formula,name=row[1:3]; comment=" ".join(row[4:]).strip()
            identity=(key,formula,name,val,comment)
            if identity in seen: continue
            seen.add(identity); found+=1
            reason="qualified source comment" if comment else "repeated element sites" if len({a,b,c})!=3 else ""
            item=dict(a=a,b=b,c=c,angle_deg=val,molecule=clean(name),source=url)
            audit.append(dict(item,formula=formula,descriptor=key,comment=comment,excluded_reason=reason))
            if not reason and name: usable.append(item)
        if not found: failures.append({"descriptor":key,"error":"No matching numeric rows"})
        print(f"{j}/{len(keys)} {key}: {found} records",flush=True)
    # Preserve previously successful rows across partial runs.
    out=ROOT/"angle_imported.csv"
    prior=[]
    if out.exists():
        with out.open(encoding="utf-8-sig",newline="") as f: prior=list(csv.DictReader(f))
    merged={}
    for r in prior+usable:
        key=(r["a"],r["b"],r["c"],float(r["angle_deg"]),r["molecule"],r["source"])
        merged[key]=r
    usable=list(merged.values())
    if not usable: raise RuntimeError("No usable distinct-element angles; previous import preserved")
    hold=split_triples(usable)
    out=ROOT/"angle_imported.csv"
    tmp=out.with_suffix(".tmp")
    with tmp.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=["a","b","c","angle_deg","molecule","split","source"]);w.writeheader()
        w.writerows(usable)
    # Keep the stable input alias for --imported but archive its previous contents
    # before replacing it, including data from older unnumbered importer versions.
    if out.exists():
        old_id,old_folder=new_export_run()
        (old_folder/f"angle_imported_{old_id:06d}.csv").write_bytes(out.read_bytes())
        old_audit=ROOT/"angle_import_audit.json"
        if old_audit.exists():
            (old_folder/f"angle_import_audit_{old_id:06d}.json").write_bytes(old_audit.read_bytes())
    number,folder=new_export_run()
    (folder/f"angle_imported_{number:06d}.csv").write_bytes(tmp.read_bytes())
    tmp.replace(out)
    report=dict(pages_attempted=attempted,stopped_early=stopped,failures=failures,records=audit,heldout_triples=sorted(hold))
    audit_text=json.dumps(report,indent=2,ensure_ascii=False)
    (folder/f"angle_import_audit_{number:06d}.json").write_text(audit_text,encoding="utf-8")
    (ROOT/"angle_import_audit.json").write_text(audit_text,encoding="utf-8")
    print("Numbered import archive:",folder)
    print(f"Saved {len(usable)} eligible rows; {len(hold)} held-out triple types; {len(failures)} failed pages.")
    print(out)
    print("Review angle_import_audit.json before interpreting results. Source comments excluded conservatively.")
if __name__=="__main__": main()
