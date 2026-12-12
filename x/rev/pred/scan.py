# RUN: tools/run-limited.sh -m 2 python3 x/rev/pred/scan.py   (real world, dense N; < 50 MB)
import sys, json, os; sys.path.insert(0, os.path.dirname(__file__)); import lib
lib.sieve(262144); out = {}
for name in ("O", "rfb_L", "layer", "rfb_c3"):
    for lo, hi in ((1024, 16384), (16384, 65536), (65536, 262144)):
        viol = []; mg = 9; n = 0
        for N in range(lo, hi, 2 if hi <= 65536 else 14):
            r = lib.PRED[name](lib.ctx(N, "real"))
            if r is None: continue
            n += 1; mg = min(mg, r)
            if not r > 0: viol.append(N)
        out["%s:%d-%d" % (name, lo, hi)] = [n, len(viol), round(float(mg), 4), viol[:12]]
        print(name, lo, hi, out["%s:%d-%d" % (name, lo, hi)], flush=True)
json.dump(out, open(os.path.dirname(__file__) + "/scan-real.json", "w"))
