# x/rev/gen/R2/scan_big.py -- scaled scans of the reverse-tree predicates.  Offload target ([B]); local self-check only at hi<=2^19.
# RUN: python3 x/rev/gen/R2/scan_big.py dense LO HI STEP        real-world dense scan of O, rfb_L, layer, rfb_c3 (every STEP-th even N in [LO,HI))
#      python3 x/rev/gen/R2/scan_big.py worlds LO HI ROWS       all predicates x 8 worlds, ROWS sample points
# Memory: lib.sieve(HI): int32+float64+int8+bool arrays of length HI -> 14*HI bytes (+ rng float64 8*HI): HI=2^26 -> 1.5 GB; per N vectors 8*pi(N)*10.
# OUT: x/rev/gen/R2/scan_big.<mode>.<LO>-<HI>.json
import sys, os, json; D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, "..", "..", "pred")); import lib
mode, lo, hi, k = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); lib.sieve(hi); out = {}
if mode == "dense":
    for name in ("O", "rfb_L", "layer", "rfb_c3"):
        viol = []; mg = 9.0; n = 0; arg = None
        for N in range(lo + (lo & 1), hi, 2 * k):
            r = lib.PRED[name](lib.ctx(N, "real"))
            if r is None: continue
            n += 1
            if r < mg: mg = float(r); arg = N
            if not r > 0: viol.append(N)
        out[name] = [n, len(viol), round(mg, 5), arg, viol[:50]]; print(name, out[name], flush=True)
else:
    lib.ROWS = {}
    for name in lib.PRED:
        out[name] = {W: lib.pred(name, lo, hi, W, rows=k) for W in lib.WORLDS}; print(json.dumps({name: out[name]}), flush=True)
json.dump(dict(mode=mode, lo=lo, hi=hi, k=k, res=out), open(D + "/scan_big.%s.%d-%d.json" % (mode, lo, hi), "w"))
