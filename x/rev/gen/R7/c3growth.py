# x/rev/gen/R7/c3growth.py -- {CNT3,T(th2)} under G1+BV(eps): cap B* and death by N (rows of gen/R4/bv.jsonl incl. [B] job 60; first dead th2 from experiments/M13/front.json and R5 table)
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R7/c3growth.py
import os, json, math, collections
H = os.path.dirname(os.path.abspath(__file__)); G = os.path.normpath(os.path.join(H, "..")); ROOT = os.path.normpath(os.path.join(G, "..", "..", ".."))
rows = [json.loads(l) for l in open(os.path.join(G, "R4", "bv.jsonl"))]; tab = collections.defaultdict(dict)
for r in rows:
    if r.get("cut") in ("CNT3,T.3", "CNT3,T.2", "CNT3,T.0", "T.3", "T.2") and "eps" in r: tab[(r["cut"], r["N"])][round(r["eps"], 5)] = r["Bstar"]
out = {"unit": "B* (None = no world) by cut, N, eps", "rows": [], "fit": {}}
for (c, N), d in sorted(tab.items()): out["rows"].append(dict(cut=c, N=N, inv_log=round(1 / math.log(N), 5), inv_log2=round(1 / math.log(N) ** 2, 5), B={str(e): d[e] for e in sorted(d)}, max_dead_eps=max([e for e in d if d[e] is None], default=None), min_alive_eps=min([e for e in d if d[e] is not None], default=None)))
def at(c, N, e): 
    d = tab.get((c, N), {}); return d.get(round(e, 5))
for c in ("CNT3,T.3", "CNT3,T.2", "T.3"):
    for tag, f in (("eps=.1", lambda N: 0.1), ("eps=.3", lambda N: 0.3), ("1/logN", lambda N: 1 / math.log(N))):
        pts = [(N, at(c, N, f(N))) for N in (16384, 65536, 262144, 1048576)]; pts = [(N, v) for N, v in pts if v]
        if len(pts) >= 2: out["fit"]["%s|%s" % (c, tag)] = dict(points=pts, exponent=round(math.log(pts[-1][1] / pts[0][1]) / math.log(pts[-1][0] / pts[0][0]), 3))
fr = json.load(open(os.path.join(ROOT, "experiments", "M13", "front.json"))); out["first_dead_th2"] = {"%d|%.4g|%s" % (r["N"], r["eps"], r["tag"]): round(r["theta"], 4) for r in fr}
P = os.path.join(H, "c3growth.json"); assert os.path.dirname(os.path.realpath(P)) == os.path.realpath(H); json.dump(out, open(P, "w"), indent=0)
for r in out["rows"]: print(r["cut"], r["N"], "dead<=", r["max_dead_eps"], "alive>=", r["min_alive_eps"], {k: v for k, v in list(r["B"].items())})
print(json.dumps(out["fit"]))
