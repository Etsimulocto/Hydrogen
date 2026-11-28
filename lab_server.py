"""Local-only Hydrogen Laboratory; Python standard library + Julia."""
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from pathlib import Path
import json, subprocess, threading, webbrowser, math
ROOT = Path(__file__).resolve().parent
LOCK = threading.Lock()
class Handler(BaseHTTPRequestHandler):
    def reply(self, status, data, mime):
        self.send_response(status)
        self.send_header("Content-Type", mime)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)
    def json(self, status, obj):
        self.reply(status,json.dumps(obj,allow_nan=False).encode(),"application/json")
    def do_GET(self):
        if self.path == "/":
            self.reply(200,(ROOT/"lab.html").read_bytes(),"text/html; charset=utf-8")
        else:
            self.reply(404,b"Not found","text/plain")
    def do_POST(self):
        if self.path != "/solve":
            return self.json(404,{"error":"Not found"})
        if self.headers.get("Origin") not in (None,"http://127.0.0.1:8766"):
            return self.json(403,{"error":"Local origin required"})
        if not LOCK.acquire(blocking=False):
            return self.json(429,{"error":"Solver busy"})
        try:
            size=int(self.headers.get("Content-Length","0"))
            if not 0<size<=4096: raise ValueError("Invalid request size")
            data=json.loads(self.rfile.read(size))
            vals=[float(data[k]) for k in ("me","mp","qe","qp","hb","ep")]
            n=int(data["n"]); r=float(data["r"])
            if not all(math.isfinite(v) and .1<=v<=10 for v in vals) or not 1000<=n<=50000 or not 30<=r<=200:
                raise ValueError("Parameter outside supported range")
            proc=subprocess.run(["julia","--startup-file=no",str(ROOT/"lab_solver.jl"),*map(str,vals),str(n),str(r)],cwd=ROOT,capture_output=True,text=True,timeout=120,check=True)
            result={"states":[],"radial":[],"source_lines":sum(len((ROOT/f).read_text(encoding="utf-8").splitlines()) for f in ("hydrogen.jl","lab_solver.jl"))}
            for line in proc.stdout.splitlines():
                kind,*v=line.split(",")
                if kind=="META": result["meta"]=list(map(float,v))
                elif kind=="STATE": result["states"].append(list(map(float,v)))
                elif kind=="RAD": result["radial"].append(list(map(float,v)))
            if not result.get("meta") or not result["states"] or not result["radial"]: raise ValueError("Incomplete solver output")
            self.json(200,result)
        except subprocess.CalledProcessError as e:
            self.json(500,{"error":e.stderr[-4000:]})
        except Exception as e:
            self.json(400,{"error":str(e)})
        finally:
            LOCK.release()
if __name__=="__main__":
    server=ThreadingHTTPServer(("127.0.0.1",8766),Handler)
    print("Hydrogen Lab: http://127.0.0.1:8766 (Ctrl+C to stop)",flush=True)
    webbrowser.open("http://127.0.0.1:8766")
    try: server.serve_forever()
    except KeyboardInterrupt: pass
    finally: server.server_close()
