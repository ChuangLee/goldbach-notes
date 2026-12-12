# x/rev/gen/R8/final.py -- round 8 (final inventory): frozen machine objects of the reverse run.
#   x/rev/final.json   7 reduced cuts (units, need, known, gap, survival by N and tolerance, nearest world), hand-off leaves, graveyard, scale ledger, pending
#   x/rev/kill.json    kill matrices K[leaf][world] (three tables) + world coordinates (l, odd pins, parity triple) + minimal cuts + staircase
#   x/rev/worlds.json  catalogue of world programs (pred/worlds/*.json) with coordinates, cap, kind, spectral ratio / E2 where measured
#   x/rev/laws.jsonl   K7* (17, from gen/R7/alg.py) + K8* (appended here, idempotent)
# RUN (after gen/R7/alg.py and gen/R8/{target,t1var,olgrade}.py): tools/run-limited.sh -m 1 python3 x/rev/gen/R8/final.py
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.normpath(os.path.join(H, "..", ".."))
J = lambda p: json.load(open(os.path.join(R, p)))
t6 = J("gen/R6/table.json"); t7 = J("gen/R7/table.json"); tg = J("gen/R8/target.json"); tv = J("gen/R8/t1var.json")
og = [json.loads(l) for l in open(os.path.join(H, "olgrade.jsonl"))]
sys.path.insert(0, os.path.join(R, "pred", "worlds")); import led
K = t6["kill"]; A = t7["alg"]["tables"]; mlb = [r for r in t7["mlb"]["rows"] if r["th1"] == 0.5]
# ---------------- kill.json
kill = dict(round=8, leaves=K["K"]["65536|0.1"]["rows"], leaves_def=K["leaves_def"], tables={})
for tb in K["K"]:
    kill["tables"][tb] = dict(cols=K["K"][tb]["cols"], K=K["K"][tb]["K"], coords=A[tb]["world_coords"], cuts=A[tb]["cuts_from_K"], cuts_match_enum=A[tb]["cuts_match_enum"],
                              gf2_rank=A[tb]["gf2_rank"], distinct_rows=A[tb]["distinct_rows"], staircase_dead=A[tb]["staircase_dead"], lp_calls=K["enum"][tb].get("lps") if isinstance(K["enum"][tb], dict) else None)
kill["form"] = dict(chains=dict(L="T1P<T1s<T5q<TSF=HLmu (depth 1..4)", odd="ODDc<W635<CN3s (height 3,2,1)"), rule="world of depth l holds L-pins of depth<=l and odd pins of height<=3-l; {L_i,O_j} dead iff depth+height>3",
                    parity="for each u: no world holds OL_u, WZ3_u, MLB_u together; any two can be held; eps<=.1, u<=4: MLB automatic", energy="third axis E2=sum w^2/|C|, read by SPEC(c)", checked=list(K["K"]))
json.dump(kill, open(os.path.join(R, "kill.json"), "w"), ensure_ascii=False, indent=0)
# ---------------- worlds.json
co = {w["id"]: w for tb in A for w in A[tb]["world_coords"]}; sr = {w["id"]: w["spec_ratio"] for w in t7["spec"]["stored_worlds"]}
tr = {}
for r in tg["transport"]: tr.setdefault(r["world"], []).append({k: r[k] for k in ("N", "cells_hit", "mass_ratio", "rho_S", "L_w_over_M_w", "C2_w_over_C2", "E2", "T1_w_kappa")})
cat = []
for w in led.catalog():
    c = co.get(w["id"], {}); cat.append(dict(w, file="x/rev/pred/worlds/%s.json" % w["id"], l=c.get("l"), odd=c.get("odd"), parity=c.get("parity"), spec_ratio=sr.get(w["id"]), transport=tr.get(w["id"])))
cells = sorted(f[:-5] for f in os.listdir(os.path.join(R, "pred", "worlds")) if f.startswith("cell_") and f.endswith(".json"))
json.dump(dict(round=8, loader="x/rev/pred/worlds/led.py:selector(name,N,m,isp,mf) ; cell.py:selector(N,th2,m,isp,mf), p3", coords="l = deepest L-pin held; parity = (OL4,WZ3,MLB) held bits; kind cell = N-portable program on prime-factor cells (G=10 log-cells), pt = pointwise at its own N",
               led=cat, cell=cells, two_sided=dict(programs="x/rev/gen/R4/two.py, two_sa.py (vertex-cover and stripe worlds), x/rev/gen/V2/ (window k=(log N)^a, cap 2+O(sqrt(k)/log N))", law="x/rev/gen/V2/law.json"),
               named=dict(file="x/rev/pred/lib.py", worlds=["real", "liouville", "random", "rough", "hole", "odd", "rough100", "rough300"])), open(os.path.join(R, "worlds.json"), "w"), ensure_ascii=False, indent=0)
# ---------------- laws: K8*
dst = {r["N"]: dict(inv_log=round(1 - r["thr_K2"] / (r["rho0"] - r["slope"] * r["inv_log"]), 4), e10=round(1 - r["thr_K2"] / (r["rho0"] - r["slope"] * 0.1), 4), e03=round(1 - r["thr_K2"] / (r["rho0"] - r["slope"] * 0.03), 4)) for r in mlb}
k8 = [
 dict(id="K8a", kind="cut closure", law=dict(form="{OL4(delta), MLB-budget(eps), WZ3(kappa)} has no prime-free world  <=>  (1-delta)*(rho0(N) - .353*eps*log N) > 2*kappa*J(4)*P/M_S", units=["delta", "eps*log N", "kappa"],
      delta_star_K2=dst, lp_check=[dict(N=r["N"], eps=r["eps"], pred=r["delta_pred"], dead_up_to=r["delta_star_grid"], first_alive=min([x["delta"] for x in r["rows"] if x["B_OL_WZ3"] is not None and (r["delta_star_grid"] is None or x["delta"] > r["delta_star_grid"])], default=None)) for r in og]),
      tables=["gen/R8/olgrade.jsonl", "gen/R7/table.json:mlb"], g="d"),
 dict(id="K8b", kind="centre", law=dict(form="T_1(N)=sum_{p<N} lam(N-p) = -c(N) sqrt(pi(N)) + unit-variance noise; c ordered by the singular series", by_class=tv["by_class"], corr_z_S=tv["corr_z_S"], top=tv["top"]), tables=["gen/R8/t1var.json"], g="n"),
 dict(id="K8c", kind="transport", law=dict(form="the min-cap prime-free world (l=0, parity 011) is an N-portable cell program: on S_4 it is 95-98% rough semiprimes with C2_w/C2 constant in N", rows=[r for r in tr.get("cheap_65536_0.1_OL4-MLB-WZ3", [])]), tables=["gen/R8/target.json"], g="n"),
]
lp = os.path.join(R, "laws.jsonl"); keep = [l for l in open(lp) if not json.loads(l)["id"].startswith("K8")]
open(lp, "w").write("".join(keep) + "".join(json.dumps(x, ensure_ascii=False) + "\n" for x in k8))
# ---------------- final.json
ch = {tuple(sorted(c["cut"])): c for c in K["cheapest"]["65536|0.1"]}; sv = t6["survival"]["by_N"]
def near(cut):
    c = ch.get(tuple(sorted(cut)))
    return None if c is None else dict(program=c["cheapest"][2], drop=c["cheapest"][0], cap=c["cheapest"][1], coords=dict(l=0, parity="011", E2=1.19), N=65536, eps=0.1)
sc = tg["scan"]
cuts = [
 dict(id="C1", leaves=["TSF"], l=4, cls="ledger/asym", unit="th2", need="finite shadow th2* = .45, .46 (eps=.1), .42, .40 (eps=.03) at 2^14, 2^16; .448, .446 (1/log N), .373, .387 (1/log^2 N) at 2^18, 2^20; asymptotic 1/2+ (phase line th1+th2>=1)",
      known="no theorem for T_d at any d pointwise in N with the rate; d=1 qualitative: upstream gp MoebiusGoldbachComplement (GRH => o(pi(N))) recorded in round 2, literature scan of round 5 found no published statement; fixed shift p+2 without rate [dep preprint: Lu-Wang-Wu]",
      gap="the whole axis: th2 from (nothing at the rate) to .45-.5", dead="eps<=.1 at 2^14, 2^16 ; 1/log N and 1/log^2 N at 2^18, 2^20 ([B] job 60, as {T.5})", alive="G1: 1.73 ; eps=.3: 2.34", nearest=near(["TSF"]), checked=["2^14", "2^16", "2^18,2^20 as {T.5} ([B] 50, 60)"], g="n"),
 dict(id="C2", leaves=["HLmu"], l=4, cls="ledger/asym", unit="th' (mean form, saving log^-A)", need="th' > 1/2 with BV (Huang-Li arXiv:2005.03811 Thm 1.1, Cor 1: theorem that the leaf implies root)",
      known="as C1", gap="th' from nothing to 1/2+", dead="eps<=.1 at 2^14, 2^16", alive="eps=.3: .31, .27", nearest=near(["HLmu"]), checked=["2^14", "2^16"], g="p (implication cited), n (shadow)"),
 dict(id="C3", leaves=["T1P", "ODDc"], l=1, cls="ledger", unit="kappa (|T_1| <= kappa*pi(N)/log N), e (each odd layer to +-e*pi(N)/log N); closure kappa/2 + sum e < 1",
      need="kappa<2 with e=.1 (LP leaf: kappa=.5, e=.1)", known="T_1: no rate beyond o(pi(N)) (see C1); real kappa max 1.28, .66, .47 on [2^14,2^16), [2^16,2^18), [2^18,2^20); odd layers: upper bounds by switching only (loss >= 2), no asymptotic at relative precision (loglog N)^-(k-1)",
      gap="two leaves at rate one log; both parity-type", dead="every tolerance (identity level, consumes no Type-I data) at 2^14, 2^16", alive=None, nearest=near(["T1P", "ODDc"]), checked=["2^14", "2^16"], g="n"),
 dict(id="C4", leaves=["T1s", "W635"], l=2, cls="ledger", unit="sigma (sqrt tolerance on T_1 around its true value and on the row 1[Om=6]-1[Om=3]-1[Om=5])", need="both at 1 sigma",
      known="none; T_1 has a centre -c(N)sqrt(pi) (K8b), so the leaf includes knowing that centre", gap="sqrt-level asymptotics of two parity-type sums", dead="eps<=.1 at 2^14, 2^16 ; R tolerance to 2^20 ([B] bus 65)", alive="2^16: G1 and eps=.3: 11.6",
      nearest=near(["T1s", "W635"]), checked=["2^14", "2^16", "2^18,2^20 (R tolerance, [B] 65)"], g="n"),
 dict(id="C5", leaves=["T5q", "CN3s"], l=3, cls="ledger", unit="th2 (with the Omega=3 count pinned to 10% relative)", need="first dead th2 with CNT3 (sqrt, eps=.1): .30, .30, .32, .34 at 2^14..2^20; LP leaf th2=.35",
      known="T axis empty (C1); Omega=3 count: no asymptotic", gap="th2 from nothing to .30-.35 plus a 10% count", dead="eps<=.03 at every N to 2^20 ; eps=.1 at 2^14, 2^16", alive="eps=.1 at 2^18, 2^20 (cap 65, 81) ; 1/log N: 119, 128 ; G1 5.46, 3.71 ; eps=.3 21.0, 12.2",
      nearest=near(["CN3s", "T5q"]), checked=["2^14", "2^16", "2^18,2^20 ([B] 60, 67)"], g="n"),
 dict(id="C6", leaves=["OL4", "MLB"], conditional_known=["WZ3 [dep preprint: Wang-Zhu-Song arXiv:2612.04863]"], l="parity triple", cls="ledger/sign", unit="delta (L_S<=delta*M_S on S_4), eps*log N (budget), kappa (switching loss)",
      need="(1-delta)(rho0 - .353 eps log N) > 2 kappa J(4) P/M (K8a); delta=0, kappa=K/2=3.39: eps*log N < 1.09, 1.22, 1.17, .97 at 2^14..2^20; asymptotic: lower-bound linear sieve at level .585 for a=N",
      known="OL4: no theorem; truth L/M -> -.0216, equivalently C2/M -> .4884 <= 1/2, real margin min .035, .042, .054 on the three windows, zero violations to 2^24 ([B] job 41); MLB(kappa): 2.04 [d], 2.86 [n], cap 3.16 inside BV + triply well-factorable weights (V3); WZ3(kappa) for kappa>=3.39; switching parity limit kappa=2",
      gap="kappa: 2.86 -> 3.39 (ratio 1.19) or K: 6.78 -> 5.72 ; delta: one-sided sign with 2.2% limiting margin; upper-bound constant for rough semiprimes N-p=q1q2 needed 1.024 (limit) against the switching limit 2",
      dead="every tolerance at 2^14, 2^16 (identity level) ; BV at 2^18", alive="G1 at 2^18, 2^20 (2.06, 1.53) ; {OL4,WZ3} at 2^20 with eps=1/log N (MLB becomes the active leaf)", nearest=near(["OL4", "MLB", "WZ3"]), checked=["2^14", "2^16", "2^18,2^20 ([B] 60, 67)", "OL4 real scan to 2^24"], g="d (closure law), n (values)"),
 dict(id="C7", leaves=["TW3", "SPEC"], l="l>=l(c) and OL4 threshold", cls="cap+deg2/asym", unit="th2=.3 and c (operator norm relative to the real s_K)", need="c <= 1.0-1.2 at th2=.3 (dead for c<=1.2 at 2^14, 2^18; c<1.2 at 2^16; alive at c=1.5)",
      known="Frobenius c = 3.2, 2.8, 2.2 (2^14, growing with sqrt(rows)); mean over N (exceptional-set form); trace-moment method for the fixed shift p+2 with mu [dep preprint: Lu-Wang-Wu]", gap="c: 2.2-3.2 -> 1.2 pointwise in N, plus th2: nothing -> .3",
      dead="2^14, 2^16, 2^18 at c=1 ([B] bus 75)", alive="SPEC alone at c=1 (.47 -> .50)", nearest=dict(program="min-cap world of I(1/2)+T(.3) (gen/R7/ii.py; spectral ratio 2.10, 2.05, 2.01; E2 1.85)", coords=dict(l=3, E2=1.85), N=16384), checked=["2^14", "2^16", "2^18 ([B] 75)"], g="n"),
]
cand = [
 dict(cut="C6 {OL4, MLB | WZ3}", parity_leaves=1, open_leaves=2, cls="sign (weaker than the asymptotic)", tolerance_free=True, numeric_gap="kappa 1.19x ; sieve constant 2 -> 1.024 on one count", real_margin="OL4 min .035-.054, 0 violations to 2^24", world_portable=True, pick=True),
 dict(cut="C3 {T1P, ODDc}", parity_leaves=2, open_leaves=2, cls="ledger at rate one log (odd layers: every k)", tolerance_free=True, numeric_gap="none: no theorem at d=1 with any rate; unbounded family of layers", real_margin="kappa .47-1.28 against 2", world_portable=True, pick=False),
 dict(cut="two-sided TWO/K1", parity_leaves=None, open_leaves=1, cls="quadratic datum on the tape", tolerance_free=None, numeric_gap="window k: log^2 N -> 1", real_margin=None, world_portable="V2 worlds, cap 2+O(sqrt(k)/log N)", pick=False,
      note="kept as tool direction: the only universe where the degree-2 lift has content; no single leaf with a finite predicate"),
]
tw = [r for r in tg["transport"] if r["world"] == "cheap_65536_0.1_OL4-MLB-WZ3"]
hand = [
 dict(id="H1", leaf="OL4", stmt="for every large even N: sum_{p<N, P^-(N-p)>N^(1/4)} lam(N-p) <= 0  <=>  #{p<N: N-p=q1*q2, q1,q2>N^(1/4)} <= #{p<N: N-p prime} + #{p<N: N-p=q1*q2*q3, q_i>N^(1/4)}",
      coords=dict(cut="C6", axis="parity triple (OL4,WZ3,MLB)", held_by="worlds of parity 1xx", broken_by="l=0, parity 011"),
      target=dict(program="x/rev/pred/worlds/cheap_65536_0.1_OL4-MLB-WZ3.json", kind="cell (208 cells, N-portable)", cap=0.4248, transport=[{k: r[k] for k in ("N", "mass_ratio", "rho_S", "L_w_over_M_w", "C2_w_over_M_w", "C2_w_over_C2", "E2", "T1_w_kappa")} for r in tw],
                  separating="C2_w/C2 = 1.42 at every N from 2^14 to 2^20 (rough semiprimes inflated by cap+1); L_w/M_w = +.90..+.92 against real -.08..-.18"),
      known="none (parity leaf); nearest: Chen-type switching upper bound for the rough-semiprime count, loss >= 2; limit law L/M -> m(4)/omega(4) = -.0216 for integers (Alladi)",
      gap=dict(unit="c2 = upper-bound constant for C2_S relative to truth", need_limit=1.024, need_finite=dict(zip(["2^14-2^16", "2^16-2^18", "2^18-2^20"], [round(0.5 / s["C2_over_M"]["max"], 3) for s in sc])), kills_target_world=1.42, known=2.0,
               graded="OL4(delta) suffices with delta < delta*(eps,N) = 1 - thr/rho_S: .067 (eps=.1), .339 (eps=.03) at 2^14 (K8a)"),
      first_experiment="capacity curve of the graded leaf at 2^18, 2^20: x/rev/gen/R8/olgrade.py N eps (sparse engine), then the dual certificate of the dead LP at delta just below delta*: the Farkas vector is the cheapest linear combination of Type-I rows that upper-bounds C2_S - C3_S; read its d-profile against the Chen switching weights (Lambda_R type, as in round 3), and search rows outside the Type-I family (bilinear rows on q1*q2) that lower c2 for the target program below 1.42", g="n"),
 dict(id="H2", leaf="MLB", stmt="M_S = #{p<N: P^-(N-p)>N^(1/4)} >= 2*kappa*J(4)*S(N)N/log^2 N with kappa = K/2 = 3.39 (or any kappa at which WZ3(kappa) is known); budget form rho0(N) - .353*eps*log N >= 2 kappa J(4) P/M",
      coords=dict(cut="C6", axis="parity triple", held_by="every world at eps<=.1, u<=4 (automatic)", broken_by="vacating worlds at eps >= eps*(kappa): 1.46-1.65 P moved from S_4 onto semiprimes with a small factor, cap 299, 1530 (round 5)"),
      target=dict(program="min rough mass LP of gen/R6/rough6.py mlb (pt world per N); rho_S = rho0 - sl*eps", kind="pt", law="vacated mass = budget, slope .353 log N"),
      known="kappa 2.04 [d, rational certificate m>=.5928>4J(4)], 2.86 [n], cap 3.16 in the class BV + triply well-factorable + (6.3) (V3; th^- <= 33/64 at u=4, failing shell t_1>25/128)",
      gap=dict(unit="kappa", need=3.391, known=[2.04, 2.86], cap_in_class=3.16, ratio=round(3.391 / 2.86, 3), eps_log=dict(zip(["2^14", "2^16", "2^18", "2^20"], [r["eps_star_x_logN"]["K/2"] for r in mlb]))),
      first_experiment="V4 (running): Buchstab re-cut of the failing shell, kappa* = sup m(u)/(2J(u)); in parallel the joint LP over u in [3.5,4.5] of min over (kappa_MLB(u) reached, kappa_WZ3(u) needed) with the V3 region table (x/rev/gen/V3/regions.json): the cut closes at any u where the two kappa intervals meet", g="d/n"),
]
grave = [
 dict(item="ladder law depth <-> odd layer 1/(2j+3) (rounds 3, 5)", cause="hidden mass is not rough: from th2>=.2 the Omega=3 reservoir carries a factor <= N^th2 (rough share .37 -> 0); T_d rows do not push factors above N^th2 (round 7 axis)", kept="first dead th2 with CNT3: .30-.34"),
 dict(item="round-5 window values rho_S(u=4, centre+3 windows) = .46, .35", cause="window Type-I rows shared the BV budget of the plain rows; with their own budgets .597, .561 (round 6)", kept="c6.W6.base"),
 dict(item="cut {I3w, CN3, TW0} (rounds 3-4: G3_1, G3_3)", cause="prime-free world at 2^16, 2^18 down to 1% tolerance, B*=3.49 ([B] job 51)", kept="dead nodes"),
 dict(item="divergence point of B*(th2) moves down with N (round 2)", cause="first dead th2 at tau=1: .5, .45, .45, .425, .45 for 2^14..2^22; what moves is B* at fixed th2 ([B] job 40)", kept="growth exponents .14, .33, .44 at th2=.3, .35, .4"),
 dict(item="WZSw as the WZS leaf (round 4)", cause="T11 bound is in Hardy-Littlewood main-term units; the count form is a different, parity-sensitive leaf (round 5)", kept="WZ3 in units of X"),
 dict(item="{CNT3, T.3} as a theorem-tolerance cut at eps = 1/log N", cause="worlds from 2^18 (cap 119, 128)", kept="eps<=.03"),
 dict(item="{T1P, W635} as a cut", cause="world of cap 54-67 at 2^16", kept="l=1 world"),
 dict(item="L6x1-3 as independent cuts", cause="implied by the chain T5q => T1s => T1P (K7h)", kept="near nodes"),
 dict(item="FI node with beta(n), (n, m Pi)=1 (round 2)", cause="statement checked against the source in round 3", kept="FIR, FIB as in Ann. Math. 148 Thm 1"),
 dict(item="Lichtman 66/107 as the Goldbach-class level (round 4)", cause="66/107 holds for |a|<x^eps; the class a=N has 153/256 (round 5 source check)", kept="MLBn"),
 dict(item="FI (B) / log-power savings as LP leaves", cause="no finite shadow at 2^14 ((log x)^(-2^22))", kept="{FIR, FIB} listed unpriced"),
 dict(item="named arithmetic II directions (alpha, beta from 1, lam, 1_P, mu, layers) as the content of SPEC", cause="24 pairs all <= .53 of the allowance on the T(th2) worlds, none moves B*", kept="SPEC reads energy (degree 2)"),
 dict(item="T1s read as T_1 = 0 +- sqrt(pi(N))", cause="real |T_1|/sqrt(pi) reaches 7.8; centre ordered by S(N) (K8b)", kept="leaf centred at the true value; T1c"),
]
scale = dict(local_2_14_only=["E2*(th2) table and leaf energy prices", "SPEC named rows and Frobenius tracking", "parity triple by u (pbit)", "delta_max(u,th2)", "skeleton search (X<=4096)", "two-sided convolution null space (N<=1200)", "two-sided worlds (N0 = 4096, 16384; V2 to 65536)"],
             to_2_16=["kill matrix (3 tables), world lattice, 17 K7 laws", "survival table", "L-pin axis and hidden layer", "cheapest counterexample programs", "graded leaf OL4(delta) and closure law K8a (LP)", "MLB finite shadow in th1"],
             to_2_18=["SPEC + T(.3) dead at c=1 ([B] 75)", "{I.7, CNT2, CNT3} critical tolerance 9.82% ([B] 61)"],
             to_2_20=["budget law rho = rho0 - .353 eps log N", "eps*(kappa)", "{T.5} dead at 1/log N", "{CNT3, T.3} caps", "{OL4, WZ3} alive at 1/log N (MLB active)", "phase line first dead th2 ([B] 50)", "T_1 centre law and target-world transport (round 8)", "{T1s, W635} dead at R tolerance ([B] 65)"],
             to_2_22=["B*(th2) curve and growth exponents ([B] 40)"], to_2_24=["real scans of OL, RLd, LAY, RC3: zero violations ([B] 41)"], to_2_30=["[B] M12 copy-period scan of the program [I1, I3, T1, F]"])
pend = dict(codex=["V4-mlb-kappa-exchange: running (started 04:38, receipt x/rev/gen/V4/receipt.md holds the claim line only)"], B_jobs_open=[58, 78, 79, 81, 82, 84], local_running=None)
json.dump(dict(round=8, cuts=cuts, coords=dict(world="(l, parity triple, E2)", l="deepest L-pin held, 0..3 (4 = no world)", parity="(OL_u, WZ3_u, MLB_u), 111 excluded", E2="sum w^2/|C|: floor 1.135/1.189, flat l=0 world 1.19, hold OL4 1.94, hold T5q 2.13, hold TSF 3.15"),
               candidates=cand, selection="order by (number of parity-type open leaves, statement class, existence of a finite numeric gap in the leaf's own unit); C6 is the only cut with one parity leaf, class sign, and a non-parity companion whose gap is a ratio 1.19",
               handoff=hand, direction=dict(id="D", name="two-sided quadratic (TWO/K1)", stmt="the selector polytope is the degree-1 relaxation; its Boolean lift is empty for a trivial reason; quadratic content lives on the tape: data resolving the reflection-antisymmetric part on G_N, window price log^2 N -> 1", worlds="V2: k=(log N)^a, cap 2+O(sqrt(k)/log N)", g="i"),
               graveyard=grave, scale=scale, pending=pend, laws="x/rev/laws.jsonl (K7: 17, K8: 3)"), open(os.path.join(R, "final.json"), "w"), ensure_ascii=False, indent=0)
print("final.json cuts", len(cuts), "worlds", len(cat), "laws", len(keep) + len(k8))
