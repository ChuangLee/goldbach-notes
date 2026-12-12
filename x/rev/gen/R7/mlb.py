# x/rev/gen/R7/mlb.py -- MLB as a mean-budget leaf: eps*(kappa, th1, N) from the vacating law rho_S = rho0 - sl*eps  (rho_S = min rough mass of a prime-free world / real, u=4, all window).
#   inputs: gen/R6/table.json mlb rows (2^14, 2^16), experiments/M13/rough.json (2^18, 2^20; eps = .1, .03, 1/log N, 1/log^2 N), bus 66 (2^16 eps=.03), gen/V3/regions.json rows (m(u) in units of X)
#   out: mlb.json
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R7/mlb.py
import os, json, math, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); G = os.path.normpath(os.path.join(H, "..")); ROOT = os.path.normpath(os.path.join(H, "..", "..", "..", ".."))
t6 = json.load(open(os.path.join(G, "R6", "table.json")))["mlb"]["rows"]; rb = json.load(open(os.path.join(ROOT, "experiments", "M13", "rough.json")))
C2 = 0.9985585; KH = None; pts = {}
for r in t6:
    if r["u"] == 4.0 and r["win"] == "all":
        N = r["N"]; KH = KH or r["thr"]["K/2"] / r["thr"]["1"]
        for th in ("0.5", "0.55", "0.6", "0.65"):
            for k, v in r["rho"].items():
                if k.startswith(th + "|BV") and v is not None: pts.setdefault((N, th), {})[float(k.split("BV")[1])] = v
        pts[(N, "thrK2")] = r["thr"]["K/2"]
pts[(65536, "0.5")][0.03] = 0.826
for r in rb:
    if r["u"] == 4.0 and r["win"] == "all":
        N = r["N"]; pts[(N, "thrK2")] = r["threshold"]
        for k, v in r["rho"].items():
            if k.startswith("BV"): pts.setdefault((N, "0.5"), {})[float(k[2:])] = v
out = {"unit": "rho_S(u=4) = rho0 - sl*eps ; thr(kappa) = 2 kappa J(4) P/M ; eps*(kappa) = (rho0 - thr)/sl ; K/2 = %.4f" % KH, "rows": []}
for (N, th), d in sorted(pts.items(), key=lambda z: (z[0][0], str(z[0][1]))):
    if th == "thrK2" or len(d) < 2: continue
    e = np.array(sorted(d)); v = np.array([d[x] for x in e]); sl, r0 = np.polyfit(e, v, 1); res = float(np.abs(v - (r0 + sl * e)).max()); thr = pts[(N, "thrK2")]
    row = dict(N=N, th1=float(th), eps=[round(float(x), 5) for x in e], rho=[float(x) for x in v], rho0=round(float(r0), 4), slope=round(float(-sl), 3), max_resid=round(res, 4), thr_K2=thr, inv_log=round(1 / math.log(N), 4), inv_log2=round(1 / math.log(N) ** 2, 5))
    row["eps_star"] = {k: round(float((r0 - kap / KH * thr) / (-sl)), 4) for k, kap in (("2", 2.0), ("K/2", KH), ("4", 4.0))}
    row["eps_star_x_logN"] = {k: round(v2 * math.log(N), 3) for k, v2 in row["eps_star"].items()}
    out["rows"].append(row)
main = [r for r in out["rows"] if r["th1"] == 0.5]; lN = np.array([math.log(r["N"]) for r in main])
for k in ("2", "K/2", "4"):
    es = np.array([r["eps_star"][k] for r in main]); a, b = np.polyfit(np.log(lN), np.log(es), 1); out.setdefault("fit", {})[k] = dict(form="eps* ~ C (log N)^a", a=round(float(a), 3), C=round(float(math.exp(b)), 3), eps_star=[float(x) for x in es])
out["fit"]["slope"] = dict(form="sl ~ C (log N)^a", a=round(float(np.polyfit(np.log(lN), np.log([r["slope"] for r in main]), 1)[0]), 3), values=[r["slope"] for r in main])
out["fit"]["rho0"] = [r["rho0"] for r in main]
# V3 in the same unit: lower-bound sieve mass m(u) (units of X ~ P) -> rho = m*P/M -> equivalent budget eps_V3 = (rho0 - rho)/sl
V3 = os.path.join(G, "V3", "regions.json")
if os.path.exists(V3):
    try:
        v3 = {"u=4": {"m(.565) strict": 0.60166, "m(.585) strict": 0.44330, "m(153/256) local": 0.84259, "cap if t1<=25/128 loss waived": 0.93169, "KJ(4)": 0.99856, "4J(4)": 0.58888}}
        tr = {}
        for r in main:
            pm = r["thr_K2"] / C2; tr[str(r["N"])] = {k: dict(rho=round(m * pm, 4), eps_equiv=round((r["rho0"] - m * pm) / r["slope"], 4)) for k, m in v3["u=4"].items()}
        out["V3"] = dict(source="x/rev/gen/V3/logs/V3-lower-sieve-level.md (partial receipt, table row u=4)", m=v3, translated=tr, kappa_reached={k: round(m / 0.58888 * 4 / 2, 3) for k, m in v3["u=4"].items()}, note="kappa_reached = m/(2J(4)); needed K/2 = %.3f" % KH)
    except Exception as ex: out["V3"] = str(ex)
P = os.path.join(H, "mlb.json"); assert os.path.dirname(os.path.realpath(P)) == os.path.realpath(H); json.dump(out, open(P, "w"), indent=0)
for r in main: print(r["N"], r["eps"], r["rho"], "rho0", r["rho0"], "sl", r["slope"], "res", r["max_resid"], "thr", r["thr_K2"], "eps*", r["eps_star"], "1/log", r["inv_log"], "eps*logN", r["eps_star_x_logN"])
for r in out["rows"]:
    if r["th1"] != 0.5: print(r["N"], r["th1"], r["rho0"], r["slope"], r["eps_star"])
print(json.dumps(out["fit"])); print(json.dumps(out.get("V3"))[:1500])
