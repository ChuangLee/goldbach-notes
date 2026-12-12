# x/rev/gen/R7/table.py -- R7 raw rows (ii.jsonl, iidiag.jsonl, energy.jsonl, axis.jsonl, pbit.jsonl, alg.json, mlb.json, c3growth.json, [B] gen/R4/spec.jsonl, experiments/M13/pressure.json, gen/V3)
#   -> table.json, nodes.jsonl, over.json, price.json (R5 prices + SPEC)
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R7/table.py      (reads only)
import json, os, math
H = os.path.dirname(os.path.abspath(__file__)); G = os.path.normpath(os.path.join(H, "..")); ROOT = os.path.normpath(os.path.join(G, "..", "..", ".."))
rd = lambda f: [json.loads(l) for l in open(os.path.join(H, f))] if os.path.exists(os.path.join(H, f)) else []
ld = lambda f: json.load(open(os.path.join(H, f))) if os.path.exists(os.path.join(H, f)) else None
T = {"round": 7}
# --- II-type operator-norm leaf
spec = [json.loads(l) for l in open(os.path.join(G, "R4", "spec.jsonl"))]; dr = [r for r in spec if r.get("method") == "spectral_bundle_DR" and "c" in r]
bl = {}
for r in spec:
    if "block" in r: bl.setdefault(str(r["N"]), {})[str(r["block"])] = dict(s_real=r["s_real"], real_over_random=r["ratio"])
ii = rd("ii.jsonl"); named = {str(r["th2"]): dict(B0=r["B0"], Bstar_all_named=r["Bstar_all_named"], max_abs_ratio=max(abs(v) for p in r["pairs"].values() for v in p["base_world_ratio"]), pairs=len(r["pairs"]), any_pair_moves_Bstar=any(p["Bstar"] != r["B0"] for p in r["pairs"].values())) for r in ii if r["mode"] == "named"}
kl = [dict(id=r["id"], eps=r["eps"], holds=r["holds"], spec_ratio=r["spec_ratio"]) for r in ii if r["mode"] == "kill" and r["id"].startswith("led_")]
dg = rd("iidiag.jsonl"); en = rd("energy.jsonl"); fl = [r for r in en if r["mode"] == "floor"]; eT = [r for r in en if r["mode"] == "T"]; eL = [r for r in en if r["mode"] == "leaf"]
rho = lambda N: None
def cE(E2, dens, kap=1.0): return round(kap * math.sqrt(max(0.0, (E2 - dens) / (1 - dens))), 3)
dens = {}
for r in fl: dens[r["N"]] = r["C"] / (r["N"] / 4 * 1.0)          # density of C among odd m<N (coprimality to N=2^k is oddness)
c0 = {r["N"]: cE(r["E2"], dens[r["N"]]) for r in eT if r["th2"] == 0.0}
T["spec"] = dict(
    leaf="SPEC(c): ||R_W||_op <= c s_K on blocks K=N^(1/2)/2,/4,/8; R_W[k,l]=w(kl)1_C(kl)-rho(kl), C={N-p}; s_K = norm of the real matrix (gen/R4/spec.py)",
    B_bus75=dict(rows=[dict(N=r["N"], th2=r["th2"], c=r["c"], Bstar=r["Bstar"], status=r["status"]) for r in dr], blocks=bl),
    named_rows=dict(alpha=["1", "lam", "1_P", "mu"], beta=["1", "lam", "1_P", "1[Om=2]", "1[Om=2,rough]", "1_P rough"], by_th2=named, reading="every named arithmetic direction of the T(th2) min-cap world stays below .53 of the allowed size and no named row moves B*"),
    diag=[dict(N=r["N"], th2=r["th2"], B0=r["B0"], w2_over_w1=r["w2_over_w1"], by_layer_w2_over_w1={k: v["m2_over_m1"] for k, v in r["by_layer"].items()}, blocks=[dict(K=b["K"], spec=b["spec"], frob=b["frob"], sv_over_s=b["sv_over_s"], real_frob_over_s=b["real_frob_over_s"], maxrow_over_s=b["maxrow_over_s"]) for b in r["blocks"]]) for r in dg],
    energy=dict(floor=fl, T=eT, leaf=eL, c_from_E2={str(r["th2"]): dict(E2=r["E2"], c_E=cE(r["E2"], dens[r["N"]]), c_E_calibrated=round(cE(r["E2"], dens[r["N"]]) / c0[r["N"]], 3)) for r in eT},
                c_from_E2_leaf={r["leaf"]: dict(E2=r.get("E2"), c_E_calibrated=None if r.get("E2") is None else round(cE(r["E2"], dens[r["N"]]) / c0[r["N"]], 3)) for r in eL},
                calibration="c_E = sqrt((E2*-dens)/(1-dens)), dens=|C|/#odd m; calibrated so that c(th2=0)=1 ([B]: SPEC(1) binds at th2=0, N=2^14: B* .4726 -> .5021)"),
    stored_worlds=kl,
    law="SPEC is a degree-2 statement in w: ||R_W||_op tracks ||R_W||_F (flat singular spectrum), ||R_W||_F^2 ~ sum w^2; T(th2) worlds are lumpy (E2* grows with th2), SPEC(c) caps the lumpiness. Outside the ledger family (which is linear in w); its kill row is a threshold on the depth l and on holding OL4; no new world coordinate at eps<=.1")
# --- axis
ax = {}
for r in rd("axis.jsonl"):
    k = "%d|%g" % (r["N"], r["eps"]); d = ax.setdefault(k, {}); old = d.get(str(r["th2"]))
    if old is None or len(r) >= len(old): d[str(r["th2"])] = {a: b for a, b in r.items() if a not in ("N", "eps", "leaves")}
T["axis"] = dict(rows=ax, leaves_order="HLmu TSF T1P ODDc T1s W635 CN3s T5q OL4 WZ3 MLB", law="hidden layer by th2: Omega=2 at th2=0; Omega=3 from th2>=.1, rough (all factors >N^th2) only while th2<=.15, afterwards Omega=3 with a factor <=N^th2; with CN3s pinned: Omega=2 to th2=.2, Omega=5 at .25-.3, dead at .35; with W635 or ODDc pinned: dead from th2=.1")
T["pbit"] = dict(rows=rd("pbit.jsonl"), law="parity factor = triple {OL_u, WZ3_u, MLB_u} minus the point 111 (ledger identity on S_u, Omega<=3 or 4); it is one bit (OL xor WZ3) exactly when MLB_u is automatic: eps=.1 and u<=4; three-state for u>=4.5 or eps=.3; at u=5 MLB(K/2) asks for more than the real rough mass")
T["alg"] = ld("alg.json"); T["mlb"] = ld("mlb.json"); T["c3"] = ld("c3growth.json")
v3 = os.path.join(G, "V3", "regions.json")
if os.path.exists(v3):
    o = json.load(open(v3)); T["V3"] = dict(g=o["g"], outcome=o["outcome"], uniform=o["uniform"], certificate=o["numerics"]["crossing_certificate"], scope=o["scope"], next=o["next"], receipt="x/rev/gen/V3/logs/V3-lower-sieve-level.md")
pr = os.path.join(ROOT, "experiments", "M13", "pressure.json")
if os.path.exists(pr): T["B_bus76"] = [dict(N=r["N"], c=r["c"], pressure=r["pressure"], ranks=r["ranks"], truncate=r["truncate"]) for r in json.load(open(pr)) if isinstance(r, dict) and "pressure" in r]
P = os.path.join(H, "table.json"); assert os.path.dirname(os.path.realpath(P)) == os.path.realpath(H); json.dump(T, open(P, "w"), ensure_ascii=False, indent=0)
# --- nodes / over / price
W8 = [None] * 8; nd = lambda i, k, p, s, src, st, g, c=None: dict(id=i, kind=k, parents=p, stmt=s, pred=None, src=src, st=st, worlds=W8, g=g, **({"c": c} if c else {}))
e14 = {str(r["th2"]): r["E2"] for r in eT if r["N"] == 16384}
nodes = [
 nd("S7", "A", ["HLp"], "I(1/2) + T(th2) + operator-norm II on K in (N^(1/2)/8, N^(1/2)]: no prime-free world at th2=.3, c=1, N=2^14, 2^16, 2^18 ([B] bus 75); Vaughan-type completion (lambda-twisted Type I below N^th2, bilinear above)", "experiments/M13/RESULTS.md; gen/R4/spec.jsonl; gen/R7/ii.py", "c", "n"),
 nd("SPEC", "L", ["S7"], "for all alpha, beta: |sum_{k~K,l} alpha_k beta_l (1_P(N-kl) - rho(kl))| <= c s_K |alpha||beta| with s_K at the random-matrix edge: spectral gap of the bipartite graph {(k,l): N-kl prime}, K in (N^th2, N^(1/2)]; finite price: with T(.3) dead for c<=1.2 (2^14, 2^18), c<1.2 (2^16), alive at c=1.5; Frobenius (trivial) c = 3.2, 2.8, 2.2 at 2^14", "gen/R4/spec.py; [B] bus 75", "o", "n", 9),
 nd("SPe", "L", ["SPEC"], "near (mechanism): SPEC(c) => (1/r) sum_{k~K} sum_l (w 1_C - rho)^2(kl) <= c^2 s_K^2 (||.||_F^2 <= r ||.||_op^2): mean-square Type-I datum for w^2; real world w^2=w. E2*(th2) = min sum w^2/|C| under I(1/2)+T(th2), R tolerance, N=2^14: " + ", ".join("%s:%s" % (k, v) for k, v in e14.items()) + "; ledger leaves: odd pins and WZ3 cost no energy, T1P 1.23, T1s 1.26, OL4 1.94, T5q 2.13, TSF 3.15", "gen/R7/energy.py, iidiag.py", "n", "d"),
 nd("SPf", "L", ["SPEC"], "near (known): Frobenius bound c<=||R||_F/s_K ~ sqrt(rows); mean over N of |alpha^T R_N beta|^2 by the minor-arc bound (exceptional-set form): SPEC for almost all N", "Montgomery-Vaughan 1975 (exceptional set); large sieve", "n", "i"),
 nd("SPt", "L", ["SPEC"], "near: operator norm of a Type-II matrix by high trace moments <u,(AA*)^R u>, R ~ sqrt(log x), loss exp(O(sqrt(log x))): done for the fixed shift p+2 with mu; not for the reflected class a=N with 1_P [dep preprint: Lu-Wang-Wu 2610.20242]", "Lu-Wang-Wu arXiv:2610.20242 (as recorded in round 4)", "n", "i"),
 nd("E2r", "L", ["R0"], "sum_{m in C} w(m)^2 <= (1+delta) sum w, delta < P/(|C|-P) ~ S(N)/log N, with the d=1 Type-I row: no prime-free world (Cauchy-Schwarz); E2 floor 1.135 (sqrt tolerance), 1.189 (exact mass) at N=2^14; the degree-2 Boolean lift w^2=w of the selector polytope forces w<=1 and empties it", "gen/R7/energy.py floor", "e", "p"),
]
open(os.path.join(H, "nodes.jsonl"), "w").write("".join(json.dumps(n, ensure_ascii=False) + "\n" for n in nodes))
m = T["mlb"]; es = {str(r["N"]): r["eps_star"]["K/2"] for r in m["rows"] if r["th1"] == 0.5}
over = {
 "TW3": {"parents": ["G3_4", "G3_6", "S7"]},
 "L6x1": {"st": "n", "stmt": "dominated: {ODDc,T1s} follows from {ODDc,T1P} since T1s => T1P (K7h); kept as record of the enumeration"},
 "L6x2": {"st": "n", "stmt": "dominated: {ODDc,T5q} follows from {ODDc,T1P} since T5q => T1s => T1P (K7h)"},
 "L6x3": {"st": "n", "stmt": "dominated: {T5q,W635} follows from {T1s,W635} since T5q => T1s (K7h)"},
 "MLB": {"stmt": "M_S >= 2 kappa J(u) X on S_u (u=4): budget form rho0(th1,N) - sl*eps >= 2 kappa J(4) P/M with sl = .353 log N (N=2^14..2^20), rho0 = .938,.942,.907,.852; eps*(K/2) = " + ", ".join("%s:%s" % kv for kv in es.items()) + " against 1/log N = .103,.090,.080,.072: crossed between 2^18 and 2^20; asymptotic form: lower-bound linear sieve for a=N at level th1>=.585 (kappa=K/2), .60 (kappa=4), .505 (kappa=2)"},
 "MLBv": {"st": "n", "g": "d", "src": "x/rev/gen/V3/logs/V3-lower-sieve-level.md, x/rev/gen/V3/regions.json", "stmt": "near: V3 outcome B: inside BV + triply well-factorable (Lichtman Thm 1.7) + (6.3), the full lower-bound weight is covered up to th^-(u)=max(57/112, 57/64-3/(2u)) <= 33/64 (u=4); failing region t_1>25/128 (first prime too large for three factors); m(4) = .6017 (strict .565/.5), .8426 (local level at 153/256), cap .9317 if the t_1<=25/128 loss is waived, against KJ(4)=.9986: kappa reached 2.04 [d, rational certificate m>=.5928>4J(4)], 2.86 [n], needed K/2=3.39"},
}
json.dump(over, open(os.path.join(H, "over.json"), "w"), ensure_ascii=False, indent=0)
P5 = json.load(open(os.path.join(G, "R5", "price.json"))); b14 = [r for r in dr if r["N"] == 16384 and r["th2"] == 0.0 and r["c"] == 1.0]
P5["leaf"]["SPEC"] = dict(pi=b14[0]["pi"] if b14 else 0.0, pm="r7:II op-norm (degree 2)", tol="c=1 relative to the real s_K; with T(.3): pi=1 at 2^14..2^18")
P5["unit"] += " | r7: SPEC priced by [B] job 59 (spectral bundle)"; json.dump(P5, open(os.path.join(H, "price.json"), "w"), indent=0)
print(json.dumps({k: (len(v) if hasattr(v, "__len__") else v) for k, v in T.items()})); print(json.dumps(T["spec"]["energy"]["c_from_E2"])); print(json.dumps(T["spec"]["energy"]["c_from_E2_leaf"]))
