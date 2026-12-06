"""Local-only circuit lab; preserves original hydrogen lab on port 8766."""
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from pathlib import Path
import csv,json,subprocess,math,webbrowser,threading
ROOT=Path(__file__).resolve().parent
DATA=list(csv.DictReader((ROOT/"circuit_data.csv").open(encoding="utf-8")))
LOCK=threading.Lock()
class Handler(BaseHTTPRequestHandler):
    def reply(self,obj,status=200,mime="application/json"):
        body=json.dumps(obj,allow_nan=False).encode() if mime=="application/json" else obj
        self.send_response(status);self.send_header("Content-Type",mime);self.send_header("Content-Length",str(len(body)));self.end_headers();self.wfile.write(body)
    def do_GET(self):
        if self.path=="/": self.reply((ROOT/"circuit.html").read_bytes(),mime="text/html; charset=utf-8")
        elif self.path=="/data": self.reply(DATA)
        else: self.reply({"error":"Not found"},404)
    def do_POST(self):
        if self.path!="/solve" or self.headers.get("Origin")!="http://127.0.0.1:8767": return self.reply({"error":"Local origin required"},403)
        if not LOCK.acquire(False): return self.reply({"error":"Busy"},429)
        try:
            size=int(self.headers.get("Content-Length","0"))
            if not 0<size<=4096: raise ValueError("Request size")
            d=json.loads(self.rfile.read(size));z=int(d["z"])
            if not 1<=z<=10: raise ValueError("Element range")
            vals=[float(d[k]) for k in ("wavelength","temperature","radius","electric","magnetic")]
            for v,(lo,hi) in zip(vals,[(1,100000),(0,1e9),(.1,1e6),(0,1e12),(0,1e6)]):
                if not math.isfinite(v) or not lo<=v<=hi: raise ValueError("Outside supported range")
            p=subprocess.run(["julia","--startup-file=no",str(ROOT/"circuit_solver.jl"),str(z),DATA[z-1]["IE_eV"],*map(str,vals)],capture_output=True,text=True,timeout=60,check=True)
            self.reply(dict(zip(("photon","thermal","potential","electric","stark","zeeman","allowed","excess"),map(float,p.stdout.strip().split(",")))))
        except Exception as e: self.reply({"error":str(e)},400)
        finally: LOCK.release()
if __name__=="__main__":
    server=ThreadingHTTPServer(("127.0.0.1",8767),Handler)
    print("Circuit Lab http://127.0.0.1:8767",flush=True)
    webbrowser.open("http://127.0.0.1:8767")
    try: server.serve_forever()
    except KeyboardInterrupt: pass
    finally: server.server_close()
