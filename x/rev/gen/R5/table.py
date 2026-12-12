# x/rev/gen/R5/table.py -- R5 raw rows (near.jsonl, chen.json) -> table.json, nodes.jsonl (ledger subtree), over.json (corrections of earlier nodes), price.json (R4 prices + R5 leaves)
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R5/table.py      (reads only)
import json, os, collections
H = os.path.dirname(os.path.abspath(__file__)); R4 = os.path.join(H, "..", "R4")
rows = [json.loads(l) for l in open(H + "/near.jsonl")]; chen = json.load(open(H + "/chen.json"))
def last(rs, key):
    d = collections.OrderedDict()
    for r in rs: d[key(r)] = r
    return list(d.values())
slim = lambda p: None if not p else {**{o: [p[o]["share"], p[o]["by_pmin"]] for o in p if o in "234567"}, "edges": p["edges"], "zero": p["zero"], "pos8": p["pos8"], "mod3": p["mod3"]}
T5 = {}; C3 = {}; RG = {}; LG = {}
for r in rows:
    N = str(r["N"]); m = r["mode"]
    if m == "t5":
        d = T5.setdefault(N, {})
        if "scan" in r: d.setdefault("scan", {})[str(r["eps"])] = r["Bstar"]
        elif "world" in r and not r.get("dead"): d.setdefault("world", {})[str(r["eps"])] = dict(tha=r["tha"], cap=r["cap"], n_viol=r["n_viol"], n_top=len(r["top_res_sigma"]), max_viol=r["max_viol"], profile=slim(r["profile"]), dual_T_top=r["dual_T_top"])
        elif "relax" in r and r.get("capmax") is None and not r.get("dead"): d.setdefault("relax", {})[str(r["eps"])] = dict(sigma=r["sigma"], n_bind=r["n_bind"], n_top=r["n_top"], binding=r["binding"][:12])
        elif "sub" in r: d.setdefault("sub", {}).setdefault(str(r["eps"]), {})[r["sub"]] = r["Bstar"]
    elif m == "c3":
        d = C3.setdefault(N, {})
        if "scan" in r: d.setdefault("scan", {}).setdefault(str(r["eps"]), {})[r["scan"]] = r["Bstar"]
        elif "world" in r: d.setdefault("world", {}).setdefault(str(r["eps"]), {})[r["world"]] = dict(cap=r["cap"], profile=slim(r["profile"]), **({"cnt3_dev_rel": r["cnt3_dev_rel"]} if "cnt3_dev_rel" in r else {}))
        elif "relax" in r and not r.get("dead"): d.setdefault("relax", {}).setdefault(str(r["eps"]), {})[r["relax"]] = dict(sigma=r["sigma"], cap=r["cap"], n_bind=r["n_bind"], n_rows=r["n_rows"], binding=r["binding"][:9])
        elif "sub" in r: d.setdefault("sub", {}).setdefault(str(r["eps"]), {})[r["sub"]] = r["Bstar"]
    elif m == "rough":
        d = RG.setdefault(N, {})
        if "u" in r and "rho" in r: d.setdefault("rho", {})["%g|%s" % (r["u"], r["win"])] = dict(real=r["real"], rho=r["rho"], **({"vacating": slim(r["vacating_world"]), "vacating_cap": r["vacating_cap"]} if "vacating_world" in r else {}))
        elif "axis" in r: d.setdefault("axis", {})["%g|%s|c=%g" % (r["u"], r["win"], r["c"])] = r["val"]
        elif "base" in r: d["base_I3_T"] = r["Bstar"]
    elif m == "ledger":
        d = LG.setdefault(N, {})
        if "kap" in r: d.setdefault("frontier", {}).setdefault(str(r["eps"]), {})["%g|%g" % (r["kap"], r["e"])] = r["Bstar"]
        elif "cut" in r: d.setdefault("drop", {}).setdefault(str(r["eps"]), {})[r["cut"]] = [r["Bstar"], r.get("shares")]
        elif "ledger" in r: d["ledger"] = r["ledger"]
# corrected {OL,WZS}: W3_S <= c X, X=P_real,S ; with OL (L<=0): dead iff rho_S > 2c P/M
thr = {}
for N, d in RG.items():
    for k, v in d.get("rho", {}).items():
        if k.startswith("4|"): thr.setdefault(N, {})[k] = dict(need=round(2 * 0.49927925 * v["real"]["P"] / v["real"]["M"], 4), rho=v["rho"], dead={t: (x is not None and x > 2 * 0.49927925 * v["real"]["P"] / v["real"]["M"]) for t, x in v["rho"].items()})
first_dead = {N: {e: min((float(t) for t, v in s.items() if v is None), default=None) for e, s in d.get("scan", {}).items()} for N, d in T5.items()}
laws = ["ledger [p]: on any support S of the reflected end, P_S=(M_S-L_S)/2-sum_{j>=1}W_{2j+1,S}; the four theorem-tolerance cuts and [B] bus 65 are this identity with different pins of (M,L,W_odd)",
        "T rows [n]: d=1 pins L, d>1 pin the odd layers>=5 and the T-invisible even reservoir p1p2 with both factors in (N^th2,N^(1-th2)]; squarefree d suffice, prime d alone or d>N^.25 alone leave worlds",
        "odd-layer ladder [d+n]: {CNT_3..CNT_(2j+1), T(th2)} needs th2>1/(2j+3) ([B] job 52: growth exponent 0 for th2<=.2 after CNT3); limit = {T_1, all odd-layer counts} with tolerances kap/2+sum e<1 in units of P",
        "phase diagram [d]: LED(u;th1,kappa,delta) closes iff (1-delta) e^-gamma u f(u th1)/2 > kappa J(u); at th1=1/2 the parity-limit loss kappa=2 misses by .0015 at u=5; kappa=K/2=3.391 needs th1>=.585 for delta=0",
        "two-sided [p]: a tape-linear datum sees the k=1 world only through g(p)-g(N-p) on G_N at sqrt scale; every one-sided row is constant on G_N; V2 (partial, grade d): worlds with cap 2+O(sqrt(k)/log N) pass AP+interval+variance+Fourier data for k up to log^2 N"]
json.dump(dict(t5=T5, first_dead_th2=first_dead, c3=C3, rough=RG, olwzs_corrected=thr, ledger=LG, chen=chen, laws=laws), open(H + "/table.json", "w"), indent=0)
NO = [None] * 8; nd = []
def node(i, kind, par, stmt, st, gr, src="gen:5/R5", **kw): nd.append(dict(id=i, kind=kind, parents=par, stmt=stmt, pred=None, src=src, st=st, worlds=NO, g=gr, **kw))
node("LED", "O", ["R0"], "ledger on a support S of the reflected end: P_S=(M_S-L_S)/2-sum_{j>=1}W_{2j+1,S}; M: Type-I (sieve), L: Liouville sum, W_odd: odd-layer masses; gen/R5/table.json", "o", "p")
node("L5a", "O", ["LED"], "S=all, T rows pin L and every odd layer: {T(1/2+)} (phase line th1+th2>=1)", "o", "d")
node("HLmu", "L", ["L5a"], "EH_mu(N^th'), th'>1/2: sum_{q<=N^th'} max_y max_a |sum_{n<=y,n=a(q)} Lambda(n)mu(N-n) - phi(q)^-1 sum_{n<=y} Lambda(n)mu(N-n)| << N/log^A N  (with BV => every large even N is p+q)", "o", "p", src="Huang-Li arXiv:2005.03811 Thm 1.1, Cor 1", c=8)
node("TSF", "L", ["L5a"], "T_d(N)=sum_{p<N,d|N-p} lam((N-p)/d) for squarefree odd d<=N^th2*, each to sqrt(A_d): finite shadow th2*=.45,.46 (eps=.1), .42,.40 (eps=.03) at N=2^14,2^16 under G1+BV; .45 at 2^18,2^20 under R ([B] job 50)", "o", "n", c=7)
node("TAX", "L", ["HLmu", "TSF", "T1P"], "near (T axis, pointwise in N): no theorem at th2=0, unconditional or under GRH; fixed shift sum_{p<=x}mu(p+2)=o(pi(x)) no rate [dep preprint: Lu-Wang-Wu 2610.20242 Thm 1; Remark 3: h~x under quasi-RH stated without proof; Remark 1: lambda not done; Remark 2: (loglog x)^-A expected]; average over shifts h<=H, H>=(log x)^(1+eps) (Lichtman-Teravainen 2111.08912); GRH: each sign pattern of (lam(n),lam(N-n)) occurs >> N exp(-C(loglog N)^6) times (Mangerel 2412.17199)", "n", "p", src="agent scan 2026-12-12")
node("L5b", "A", ["LED"], "S=all, unsifted: M by I row d=1, L by T_1 to +-kap P, every odd layer W_(2j+1) to +-e P, kap/2+sum e+slack(M)<1 (LP frontier N=16384: dead at (kap,e)=(1,.1),(.5,.2); alive at (1,.2),(.75,.2))", "c", "d")
node("T1P", "L", ["L5b"], "T_1(N)=sum_{p<N} lam(N-p) = O(kap pi(N)/log N), kap<2 (rate one log beyond o(pi(N)))", "o", "n", c=7)
node("ODDc", "L", ["L5b"], "sum over odd k>=3 of #{p<N: Omega(N-p)=k} to +-e pi(N)/log N (each layer; relative accuracy (loglog N)^-(k-1) suffices)", "o", "n", c=7)
node("L5p", "A", ["LED"], "[B] bus 65: I(1/2) at R tau=1 + {T_1, row 1[Om=6]-1[Om=3]-1[Om=5]} has no prime-free world at N=2^19,2^20,1048618,1048748; each row alone pi=0", "c", "n", src="experiments/M11/pulse.json")
node("T1s", "L", ["L5p"], "T_1(N) to sqrt(pi(N))", "o", "n", c=7)
node("W635", "L", ["L5p"], "sum_p (1[Om=6]-1[Om=3]-1[Om=5])(N-p) to sqrt of its square mass", "o", "n", c=7, src="experiments/M11/pulse.json")
node("L5c", "A", ["LED"], "odd-layer ladder: {CNT_3..CNT_(2j+1) at <=10% relative, T(th2), th2>1/(2j+3)}; j=1: finite shadow first dead th2=.3 (eps=.1), .2 (eps=.03) at N=16384 (sqrt tol); .35/.25 at 10%; alive worlds carry .59-.78 of the prime mass on Omega=5", "c", "n")
node("CN3s", "L", ["L5c"], "#{p<N: Omega(N-p)=3} to 10% relative", "o", "n", c=7)
node("T5q", "L", ["L5c"], "T_d(N), odd d<=N^th2, th2>1/5 (wall after CNT3: [B] job 52 growth exponent g(.20)=-.04, g(.22)=.08, g(.24)=.16)", "o", "n", c=8)
node("L5d", "A", ["LED"], "S=S_u={P^-(N-p)>N^(1/u)}, 3<u<=5: (1-delta) M_S/2 > W3_S; closes iff (1-delta) e^-gamma u f(u th1)/2 > kappa J(u) (gen/R5/chen.json)", "c", "d")
node("OL4", "L", ["L5d"], "L_S <= delta M_S on S_u (delta=0 at u=4: OL); truth m(u)/omega(u)=-.0216 (u=4), -.0018 (u=5)", "o", "n", c=6)
node("WZ3", "L", ["L5d"], "W3_S <= (K/2) J(u) X, X=S(N)H/log N, K=6.78273257; u=4: KJ/2<0.49927925 (the value is proofs/T11, the preprint states K)", "c", "p", src="proofs/T11-three-primes.md [dep preprint: Wang-Zhu-Song arXiv:2612.04863, K]")
node("MLB", "L", ["L5d"], "M_S >= m X with m>2 kappa J(u)/(1-delta): linear sieve lower bound for the class a=N at level th1>=.585 (kappa=K/2, delta=0, u=3.95); th1>=.60 with kappa=4 (T11 first bound); th1>=.505 at the parity-limit kappa=2; finite shadow under BV(eps): rho_S(u=4)=.59,.55 (eps=.1), .83,.83 (eps=.03) at N=2^14,2^16 vs need .55,.51", "o", "d", c=7)
node("MLBn", "L", ["MLB", "EH7"], "near: level 153/256=.5977 uniformly in |a|<x^(1+eps) (Goldbach class), triply well-factorable weights, used through Iwaniec's modified upper-bound linear sieve weights (Lichtman arXiv:2309.08522 Thm 1.7 second part, sec 6.1); 66/107 only for |a|<x^eps (Cor 1.5); 3/5 triply well-factorable and 7/12 upper-bound linear sieve weights, fixed a (Maynard arXiv:2006.07088 Thm 1.1, 1.2); 5/8 triply well-factorable (Pascadi arXiv:2505.00653); lower-bound linear sieve weights beyond 1/2 for a=N: none", "n", "p", src="agent scan 2026-12-12")
node("RC3n", "L", ["RC3"], "near: RC3 (ratio to the actual rough mass) fails in the odd world; in sieve units W3<=kappa J(5) X=1.377X (kappa=K/2) against .40 M_S needs M_S>=3.44X > true 2.81X; reachable only with kappa<=2.77 and M asymptotic", "n", "d")
node("K1q", "L", ["K1"], "near: Goldbach average over a window H with relative error <k/H: cumulative sum under RH has error O(X log^3 X) => k>log^3; variance => k>=C log^2; V2 (partial, grade d): worlds of cap 2+O(sqrt(k)/log N) pass AP+interval+variance(H=1)+Fourier data for every k=log^a N, 1<a<2, k* ~ log^2 N + log N sqrt(H)", "n", "d", src="x/rev/gen/V2/law.json (V2 running)")
open(H + "/nodes.jsonl", "w").write("".join(json.dumps(n) + "\n" for n in nd))
over = {"EH7n": dict(stmt="near: Goldbach class a=N: level 153/256 uniformly in |a|<x^(1+eps), triply well-factorable weights (Lichtman 2309.08522 Thm 1.7); 66/107 holds for |a|<x^eps only; 3/5 triply well-factorable, 7/12 upper-bound linear sieve weights, fixed a (Maynard 2006.07088); 5/8 (Pascadi 2505.00653); BV 1/2 all weights", src="arXiv:2309.08522; arXiv:2006.07088; arXiv:2505.00653"),
        "BAS": dict(stmt="Bombieri asymptotic sieve: R(nu) for all nu<1 => sum a_n Lambda_k(n) ~ k H A(x) log^(k-1) x for every k>=2 (no free parameter); the parameter delta in [-1,1] lives in the sums over exactly k primes: factor (1+(-1)^k delta), extremes a_n=1+-lam(n); for fixed nu<1 the asymptotic fails for every k (Ford Thm 1)", src="Bombieri 1976 via Ford arXiv:math/0401215 (1.3), Thm 1; Friedlander-Iwaniec Annals 148 (1998)"),
        "LWW": dict(stmt="near: sum_{p<=x} mu(p+2)=o(pi(x)), no rate (Thm 1); Remark 2: (loglog x)^-A expected; Remark 3: shift h~x under quasi-RH for Dirichlet L, stated without proof; Remark 1: lambda not carried out; sec 5 = major arcs (Montgomery-Vaughan mean value, sparse large-value set via Matomaki-Radziwill Lemma 8); distance to T_1 leaf: the shift, lambda, and a rate pi(N)/log N", src="Lu-Wang-Wu arXiv:2610.20242 v2 [depends on preprint]"),
        "WZS": dict(src="proofs/T11-three-primes.md (2) [dep preprint: Wang-Zhu-Song arXiv:2612.04863, constant K=6.78273257]; M=S(N)H/log N (Hardy-Littlewood main term, central window)"),
        "WZSw": dict(stmt="ratio form: #{p: Omega(N-p)=3, P^-(N-p)>N^(1/4)} <= 0.49927925 * #{p: P^-(N-p)>N^(1/4)} (parity-sensitive: false in the odd world; not the T11 bound, which is relative to the main term X: see WZ3, MLB)"),
        "K1": dict(stmt="datum resolving the reflection-antisymmetric part f(p)-f(N-p) of the tape on G_N={p: N-p prime}: tape-linear data see it only at sqrt(|G_N|) scale, one-sided rows not at all; quadratic kernel on p+q in a window H needs relative error <k/H")}
json.dump(over, open(H + "/over.json", "w"), indent=0)
P4 = json.load(open(R4 + "/price.json")); L = P4["leaf"]
L.update(HLmu=dict(pi=1.0, pm="r5:fam:T.5", tol="BV-mean log^-A"), TSF=dict(pi=1.0, pm="r5:fam:T.5", tol="leaf+G1/BV(I rows)"), T1P=dict(pi=0.0, pm="r5:fam:T.0", tol="kap*P", piG=0.1617), ODDc=dict(pi=0.0, pm="r5:odd layers", tol="e*P"),
         T1s=dict(pi=0.0, pm="r5:fam:T.0", tol="leaf+R(I rows)"), W635=dict(pi=0.0, pm="r5:odd layers", tol="leaf+R(I rows)"), CN3s=dict(pi=0.0, pm="r5:fam:CNT3", tol="leaf:10% relative"), T5q=dict(pi=0.6097, pm="r5:fam:T.2", tol="leaf+G1/BV(I rows)"),
         OL4=dict(pi=0.9319, pm="r5:hard:OL", tol="hard", piG=0.8125), MLB=dict(pi=0.0, pm="r5:I beyond 1/2 (lower-bound sieve weights)", tol="BV-mean"))
P4["unit"] += " | r5: ledger leaves priced by their R3/R4 family"; json.dump(P4, open(H + "/price.json", "w"), indent=0)
print(len(nd), "nodes;", len(over), "overrides; first dead th2:", first_dead, "; OL/WZS corrected:", json.dumps(thr))
