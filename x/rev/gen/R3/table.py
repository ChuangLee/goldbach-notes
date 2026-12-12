# x/rev/gen/R3/table.py -- price.jsonl -> table.json (constraint family x shift), price.json (leaf prices for build.py), nodes.jsonl (LP-found cuts as tree nodes)
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R3/table.py      (reads only; < 50 MB)
import json, os, math, collections
H = os.path.dirname(os.path.abspath(__file__)); R = [json.loads(l) for l in open(H + "/price.jsonl")]
def last(rows, key):
    d = collections.OrderedDict()
    for r in rows: d[key(r)] = r
    return list(d.values())
fam = last([r for r in R if r["mode"] == "fam"], lambda r: (r["N"], r["fam"])); T = {}
for N in sorted({r["N"] for r in fam}):
    base = next(r for r in fam if r["N"] == N and r["fam"] == "base")["Bstar"]; rows = {}
    for r in fam:
        if r["N"] != N: continue
        B = r["Bstar"]; ths = sorted(B, key=float)
        rows[r["fam"]] = dict(rows=r["rows"], Bstar=B, shift_log2={t: (None if B[t] is None else round(math.log2(B[t] / base[t]), 3)) for t in ths},   # None = +inf: no prime-free world
                              div=[max([float(t) for t in ths if B[t] is not None], default=None), min([float(t) for t in ths if B[t] is None], default=None)],
                              pi=None if B["0.0"] is None else round(1 - base["0.0"] / B["0.0"], 4), taustar=r["taustar"], delta=r["delta"])
        if B["0.0"] is None: rows[r["fam"]]["pi"] = 1.0
    T[str(N)] = rows
combo = last([r for r in R if r["mode"] == "combo" and ("cut" in r or "pair" in r)], lambda r: (r["N"], tuple(sorted(r.get("cut") or r["pair"]))))
pi16 = [r for r in R if r["mode"] == "combo" and "pi" in r]; PI = {}
for r in pi16: PI.update({k: max(v, 0.0) for k, v in r["pi"].items()})
cuts = sorted([dict(N=r["N"], cut=sorted(r["cut"]), bottleneck=max(r["bottleneck"], 0.0), sum=r["sum"]) for r in combo if "cut" in r], key=lambda r: (r["bottleneck"], r["sum"], len(r["cut"])))
syn = sorted([dict(N=r["N"], pair=r["pair"], Bstar=r["Bstar"], pi_joint=r["pi_joint"], gain=round(r["pi_joint"] - max(r["pi_max"], 0), 4)) for r in combo if "pair" in r], key=lambda r: -r["gain"])[:12]
leaf = last([r for r in R if r["mode"] == "leaf" and "leaf" in r and "base" in r], lambda r: (r["N"], r["base"], r["leaf"], r["th2"], r["cap"]))
hard = last([r for r in R if r["mode"] == "leaf" and "hard" in r and "base" in r], lambda r: (r["N"], r["base"], r["hard"], r["th2"]))
phase = last([r for r in R if r["mode"] == "phase"], lambda r: (r["N"], r["th1"], r["th2"])); ph = collections.defaultdict(dict)
for r in phase: ph[str(r["th1"])][str(r["th2"])] = r["Bstar"]
line = {t1: min([float(t2) for t2, b in v.items() if b is None], default=None) for t1, v in ph.items()}
for N in T:                      # coarse points of the same line from the family table (I.6, I.7 against T grid)
    for f, t1 in (("base", "0.5"), ("I.6", "0.6"), ("I.7", "0.7")): T[N][f]["first_dead_th2"] = T[N][f]["div"][1]
share = last([r for r in R if r["mode"] == "share"], lambda r: (r["N"], r["set"], len(r["Ns"]), r["th2"]))      # r4 fix: key carried neither N nor the size of the set
dual = last([r for r in R if r["mode"] == "dual"], lambda r: (r["N"], r["th2"])); fib = [r for r in R if r["mode"] in ("fib", "fib2")]
out = dict(unit="pi(X)=1-B*(I(1/2))/B*(I(1/2)+X), B*=min cap of a prime-free selector world, data tolerance sqrt(sum f^2) (tau=1); pi=1: X alone leaves no prime-free world; shift_log2=log2(B*(th2,+X)/B*(th2)), None=+inf",
           fam=T, pi_16384=PI, lp_cuts=cuts, synergy=syn, phase_16384=ph, phase_first_dead_th2=line,
           leaf=[{k: r[k] for k in ("N", "base", "leaf", "th2", "cap", "fake_min", "real", "gap")} for r in leaf], hard=[{k: r[k] for k in ("N", "base", "hard", "th2", "Bstar")} for r in hard],
           share=[dict(N=r["N"], set=r["set"], th2=r["th2"], n=len(r["Ns"]), Ns=r["Ns"], joint=r["Bstar_joint"], each=r["Bstar_each"], each_max=(None if (not r["Bstar_each"] or any(v is None for v in r["Bstar_each"])) else max(r["Bstar_each"])), member_dead=[n_ for n_, v in zip(r["Ns"], r["Bstar_each"]) if v is None],
                      shift_log2=(None if (r["Bstar_joint"] is None or not r["Bstar_each"] or any(v is None for v in r["Bstar_each"])) else round(math.log2(r["Bstar_joint"] / max(r["Bstar_each"])), 4))) for r in share],
           dual=[{k: r.get(k) for k in ("N", "th2", "Bstar", "nI", "nT", "corr_I_mulog", "corr_lamT_mu", "corr_lamT_mulog", "T_mass_above_half", "top_T", "top_I")} for r in dual], fib=fib)
json.dump(out, open(H + "/table.json", "w"), indent=0)
# ---- leaf prices: pm = which LP shadow; pi None = world-blind (statement about the prime tape on both ends, or an edge using two-sidedness: no selector shadow)
F16 = T.get("65536", T["16384"]); g = lambda f: F16[f]["pi"]
def gapcap1(name): return next((r["gap"] for r in leaf if r["N"] == 16384 and r["base"] == "I" and r["leaf"] == name and r["th2"] == 0.0 and r["cap"] == 1), None)
L = {"OLd": dict(pi=PI["OL"], pm="hard:OL", d=gapcap1("OL")), "OLa": dict(pi=PI["OL"], pm="hard:OL", d=gapcap1("OL")), "RLd": dict(pi=PI["RLd"], pm="hard:RLd", d=gapcap1("RLd")),
     "LAY": dict(pi=1.0, pm="root:strict P-bound", d=gapcap1("LAY")), "MGCr": dict(pi=PI["T.0"], pm="fam:T.0"), "TWd": dict(pi=g("T.5"), pm="fam:T.5"),
     "FIR": dict(pi=g("I.7"), pm="fam:I.7"), "FIB": dict(pi=0.0, pm="fib:C=1,3 scales,kappa>=.5 (log-power saving has no finite shadow at N=2^14)"),
     
     "TW0": dict(pi=PI["T.0"], pm="fam:T.0"), "TW2": dict(pi=g("T.2"), pm="fam:T.2"), "TW3": dict(pi=g("T.3"), pm="fam:T.3"), "TW4": dict(pi=g("T.4"), pm="fam:T.4"),
     "I3w": dict(pi=g("I3"), pm="fam:I3"), "CN3": dict(pi=g("CNT3"), pm="fam:CNT3"), "CN2": dict(pi=g("CNT2"), pm="fam:CNT2"), "I6": dict(pi=g("I.6"), pm="fam:I.6"), "I7": dict(pi=g("I.7"), pm="fam:I.7"), "TAUc": dict(pi=g("TAU4"), pm="fam:TAU4")}
for a in "abcd": L["RC3" + a] = dict(pi=PI["RC3"], pm="hard:RC3", d=gapcap1("RC3"))
for i in ("Bq", "EHs"): L[i] = dict(pi=None, pm="blind:max over shift = prime tape, edge uses both ends")
json.dump(dict(unit=out["unit"], leaf=L), open(H + "/price.json", "w"), indent=0)
# ---- LP-found cuts as nodes (edges grade n at N=16384 / 65536; the line th1+th2>=1 is [d]: Lambda=-lam(m) sum_{e|m} lam(e) mu^2 log(m/e), split e<=N^th2 | m/e<N^(1-th2))
W0 = [1, 0, 0, 0, 0, 0, 0, 0]; NO = [None] * 8; nd = []
def node(i, kind, par, stmt, st, gr, **kw): nd.append(dict(id=i, kind=kind, parents=par, stmt=stmt, pred=None, src="gen:3/R3 price.py", st=st, worlds=NO, g=gr, **kw))
node("CAP", "O", ["R0"], "capacity: data D on the reflected end with B*(D,N)=inf (no prime-free selector world matches D) for all large even N => root; unit pi in gen/R3/table.json", "o", "p")
defs = {"I3w": ("Type-I of {N-p} in the windows p<N/3, N/3<p<2N/3, p>2N/3, odd d<=N^(1/2), error tau*sqrt(A_d) (Montgomery scale; GRH gives sqrt(N)log^2 per modulus)", "o", 4), "I6": ("Type-I of {N-p}, d<=N^0.6, error tau*sqrt(A_d)", "o", 9), "I7": ("Type-I of {N-p}, d<=N^0.7, error tau*sqrt(A_d)", "o", 9),
        "TW0": ("T_1(N)=sum_p lam(N-p) to error tau*sqrt(pi(N))", "o", 7), "TW2": ("T_d(N), odd d<=N^0.2, each to tau*sqrt(A_d)", "o", 7), "TW3": ("T_d(N), odd d<=N^0.3, each to tau*sqrt(A_d)", "o", 8), "TW4": ("T_d(N), odd d<=N^0.4, each to tau*sqrt(A_d)", "o", 8),
        "CN3": ("#{p<N: Omega(N-p)=3} = main(N) to error tau*sqrt(count)", "o", 8), "CN2": ("#{p<N: Omega(N-p)=2} = main(N) to error tau*sqrt(count)", "o", 6), "TAUc": ("#{p<N: tau(N-p)=2 mod 4} to error tau*sqrt(count) (bus 26 closed form)", "o", 9)}
sel = [("G3_1", ["I3w", "CN3", "TW0"]), ("G3_2", ["I7", "CN2", "CN3"]), ("G3_3", ["I3w", "CN3", "TW2"]), ("G3_4", ["CN3", "TW3"]), ("G3_5", ["I7", "TW4"]), ("G3_6", ["I3w", "I7", "TW3"])]
par = collections.defaultdict(list)
for i, ls in sel:
    c = next((c for c in cuts if c["cut"] == sorted({"I3w": "I3", "I7": "I.7", "I6": "I.6", "TW0": "T.0", "TW2": "T.2", "TW3": "T.3", "TW4": "T.4", "CN3": "CNT3", "CN2": "CNT2"}[x] for x in ls)), None)
    node(i, "A", ["CAP"], "AND(" + ",".join(ls) + ") => B*=inf at N=16384" + ("" if c else " (pair/family table)"), "c", "n")
    for x in ls: par[x].append(i)
for x, ps in par.items(): node(x, "L", ps, defs[x][0], defs[x][1], "n", c=defs[x][2])
open(H + "/nodes.jsonl", "w").write("".join(json.dumps(n) + "\n" for n in nd))
print(json.dumps(dict(cuts=cuts[:10], syn=syn[:6], line=line, share=out["share"])))
