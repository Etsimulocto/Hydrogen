"""The quick method (GFN2-xTB) in a helper of its own, on one thread. Sharing threads with the big calculation made it hundreds of times slower."""
import os, pickle, sys
if __name__ == "__main__":
    out = sys.stdout.buffer; sys.stdout = sys.stderr; sys.argv = ["quick", "", "1"]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import numpy as np; from worker import Calculator, xtb
    while True:
        try: Z, x, q, u, acc = pickle.load(sys.stdin.buffer)
        except EOFError: break
        try: r = xtb(Z, x, q, u, acc)
        except Exception:       # it could not settle its electrons: warm them a little and try again
            try: c = Calculator("GFN2-xTB", Z, x.reshape(-1, 3), charge=q, uhf=u); c.set("verbosity", 0); c.set("accuracy", acc); c.set("temperature", 4.75e-3); c.set("mixer-damping", .2); c.set("max-iter", 500); k = c.singlepoint(); r = float(k.get("energy")), np.array(k.get("gradient")).ravel()
            except Exception as e: r = str(e)
        pickle.dump(r, out); out.flush()
