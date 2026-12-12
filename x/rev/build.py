# x/rev/build.py -- emits tree.jsonl, cuts.jsonl from the node table below + pred/worlds.json.
# RUN: tools/run-limited.sh -m 1 python3 x/rev/build.py <round>
import json, sys, itertools, os, collections
D = os.path.dirname(os.path.abspath(__file__)); rnd = int(sys.argv[1]) if len(sys.argv) > 1 else 1
W = json.load(open(D + "/pred/worlds.json")); res = W["res"]; WN = W["worlds"]
GP = "gp@94eb6c4:"   # CGandGameEngineLearner/goldbach-proofs, x/goldbach-proofs.json
# id, kind, parents, stmt, pred, src, st, g, cost(open leaves; 1..9, grade i)
T = [
("R0","R",[],"A N even>=N0: #{p+q=N}>0","root","root","o","i",0),
# --- Li-Liu spectral
("LL","A",["R0"],"GRH(N) & ||T_N|| bound => G(N)=c_phi S(N)(1+o(1)); c S-G=<T_N v_N,v_N>",None,"refs/li-liu-conditional-goldbach.txt:Thm1.1,1.2","c","p",0),
("GRH","L",["LL","RAT","DEEP"],"GRH all Dirichlet L",None,"alpoge-claude-2026-11-21:lean","k","p",0),
("LLn","O",["LL"],"spectral input giving <T_N v,v> <= (1-eps) c S(N)",None,"li-liu:sec2","o","i",0),
("HSs","L",["LLn"],"E h->inf (slow): X_N(q)!=0 on Re q>1-h^2 L^3/(N S(N)), all large even N",None,"li-liu:HypS; "+GP+"tracks/li-liu-spectral 'slower function remains open'","o","i",8),
("HR","L",["LLn"],"all zeros of X_N on Re q=1/2",None,"li-liu:HypR; "+GP+"tracks/li-liu-spectral audit: real zeros in strip 1/(4 log N) for arbitrarily large even N","x","i",0),
("LLC","L",["LLn"],"candidate C: two fixed central smooth weights, real direction with small positive spectral excess of full operator",None,GP+"tracks/li-liu-spectral","o","i",7),
("LLq","L",["LLn"],"<T_N v_N,v_N> < c_phi S(N) (one-sided, exact restatement)",None,"li-liu:(identity)","e","p",0),
# --- pointwise Hardy-Littlewood
("HLp","O",["R0","PI"],"r(N)/(S(N) N/L^2) in (1/2,2) pointwise","hl","HL1923","o","i",0),
("HuLi","A",["HLp"],"BV & pointwise CK endpoint & (8) => asymptotic",None,"notes/08-mixed-level.md:3.1 (R2 reviewed)","c","p",0),
("BV","L",["HuLi"],"Bombieri-Vinogradov",None,"BV1965","k","p",0),
("CKp","L",["HuLi"],"pointwise binary Corradi-Katai endpoint",None,"[dep preprint: pointwise CK Lean]","c","p",0),
("B","O",["HuLi"],"mixed level beyond 1/2 with max over shift",None,"notes/08:(8)","o","i",0),
("Bq","L",["B"],"E beta>1/2: sum_{q<=N^beta} mu^2(q) max_y |Delta_q(y)| = o(N/L)",None,"notes/08:(8)","o","i",8),
("EHs","L",["B"],"strong Elliott-Halberstam, all moduli, max over y (Huang-Li original hypothesis)",None,"Huang-Li2021 via notes/08","o","i",9),
("RAT","A",["HLp"],"GRH & Ratios(Dirichlet) => Lambda*Lambda(N) pointwise, power saving",None,GP+"tracks/ratios-conditional; Gou-Wang-Xu cited in Aquila 2026-12 (web scan r1)","c","i",0),
("RATc","L",["RAT"],"Ratios conjecture (CFZ recipe) for primitive Dirichlet L, uniform in conductor <= N",None,"CFZ2008","o","i",7),
("CIRC","A",["HLp"],"major floor & one-sided minor saving => eventual positivity",None,GP+"L-goldbach-arc-budget-transfer (verified)","c","p",0),
("MAJ","L",["CIRC"],"positive linear major-arc floor",None,GP+"L-goldbach-arc-major-floor (verified)","k","p",0),
("MIN","O",["CIRC"],"signed minor-arc real part >= -(1-eps) major, at each even N","hl",GP+"L-goldbach-arc-minor-saving","o","i",0),
("T2M","L",["MIN"],"ten-cell dyadic TypeII x TypeII matrix; after B22: weighted reciprocal sum over distant factor pairs minus wide-arc integral, error O(n^(125/128)) verified",None,GP+"tracks/frontier-type2-dyadic-matrix","o","i",8),
("M4","L",["MIN"],"deep fourth-moment bound",None,GP+"tracks/deep-moment-refutation (#2508)","x","i",0),
("M34","L",["MIN"],"3/4 power saving + second-moment anti-spike transfer",None,GP+"tracks/frontier-moment-antispike","o","i",8),
("SINC","L",["MIN"],"minor = diagonal - 3 Ramanujan-sinc spatial regimes; bound the 3 regimes one-sidedly",None,GP+"tracks/frontier-spatial-sinc-conjectures","o","i",8),
("DEEP","A",["MIN"],"GRH clears medium arcs; deepMinor remains",None,GP+"tracks/frontier-grh-and-zero-chains","c","i",0),
("DM","L",["DEEP"],"deepMinor one-sided bound at each even N",None,GP+"tracks/frontier-grh-and-zero-chains","o","i",8),
("SZ","L",["HLp"],"Siegel zero mod q => HL-Goldbach for N in a q-window (Matomaki-Merikoski); converse FGIS: weak HL-Goldbach => no Siegel zeros",None,"Matomaki-Merikoski2021; FGIS2022","x","p",0),
# --- central proportion and the project's gap forms
("W","O",["R0"],"z*=(N/4)^(1/3): r_I(N) > C(T,T)",None,"notes/14-long-quotient.md; [dep preprint: Cheng Huang]; R4","o","p",0),
("Wd","L",["W"],"W directly (win by one integer)",None,"notes/00-status.md:1","o","i",8),
("PI","O",["W"],"central pairs r_I(N) >= c S(N) N/L^2","PI","notes/00-status.md:1","o","p",0),
("Z","L",["PI"],"fixed weight w: Z_w(N) >= -I_w^2+eps (zero margin)",None,"notes/00-status.md:1","o","i",8),
("Dg","L",["PI"],"E qualified fixed bin b: D_b <= M*/2",None,"notes/00-status.md:1; T12","o","i",8),
("Oq","A",["PI"],"z=N^(1/4): odd mass >= half & B3/M<0.4993 => positive proportion",None,"notes/00-status.md:1","c","p",0),
("OL","L",["Oq","LIO"],"sum_{p<N, P^-(N-p)>N^(1/4)} lambda(N-p) <= 0","O","notes/00-status.md:1 (O)","o","n",6),
("WZS","L",["Oq"],"B_3/M < 0.49927925","c3_4","[dep preprint: WZS 4.1]","c","p",0),
("OCI","L",["PI"],"odd-character truncated cross term <= K phi(N) - 2 kappa uniformly in even N",None,GP+"ROADMAP 2026-11-25; tracks/odd-character-interference","o","i",8),
("THETA","L",["PI"],"theta reflection: common normalized realization of both reflected vectors + strict spectral gap after errors",None,GP+"ROADMAP 2026-11-25; tracks/theta-reflection","o","i",9),
("E","L",["R0"],"a=1_{I cap P}: sum_chi chi(-1)|A_chi|^2 > 0","root_central","proofs/P2; notes/00-status.md:1","e","p",0),
("L0","L",["R0"],"r_{J0}(N) >> S(N) N/L^2 (wide window, long divisors)","PI","notes/14; notes/00-status.md:1","o","p",8),
("T17","A",["R0"],"N-p=m q, P^-(m)>=N^eta lower bound & m=1 occurs",None,"notes/20-direct-assault.md; proofs/T17-*.md (R7)","c","p",0),
("T17m1","L",["T17"],"m=1 occurs at least once","root","notes/20:10","e","p",0),
# --- parity / Liouville one-sided
("LIO","O",["R0"],"one-sided Liouville sign on a rough reflected support (object shared by OL, RLd, LAY)",None,"gen:1","o","n",0),
("RFB","A",["LIO"],"central N^(1/5)-rough support: 2P = M - L - 2 C3","rfb_id",GP+"lean/Conjectures/Goldbach/RoughFifthBridge.lean@5e4ba05","c","p",0),
("RM","L",["RFB"],"M>0: central rough count lower bound",None,GP+"tracks/rough-fifth-parity","k","p",0),
("RC3","L",["RFB"],"C3 <= 0.40 M (triple-product proportion)","rfb_c3",GP+"tracks/rough-fifth-parity","o","n",3),
("RL","O",["RFB"],"L <= 0.18 M on the same support","rfb_L",GP+"tracks/rough-fifth-parity","o","n",0),
("RLd","L",["RL"],"L <= 0.18 M directly","rfb_L","gen:1","o","n",6),
("GCH","L",["RL"],"single-point Goldbach-Chowla C_lambda(N) << N/(log N)^(1-eps) (3 verified reductions; open: rough-strip Type I, fiber-locked major bilinear, 4 H-adic minor engines)","gc",GP+"tracks/liouville-dilation","o","n",0),
("LAY","L",["LIO","GEN"],"t=1/2: S(t)=sum (-t)^Omega(N-p) < t^2 C2 - t^3 C3odd on fifth-root support (<=> P > C4/8)","layer",GP+"research/checkpoint/LiouvillePrimeExtraction.lean:prime_of_signed_budget; experiments/M04","o","n",7),
("NEG","L",["LIO","GEN"],"t=1/2: S(t) < -t^3 M","neg",GP+"LiouvillePrimeExtraction.lean:prime_of_negative_sum; experiments/M04","o","n",0),
("GEN","O",["R0"],"machine minorants: phi<=1_P pointwise on support, sum_p phi(N-p)>0",None,"gen:1","o","i",0),
# --- sigma_1 identity
("CLS","A",["R0"],"cover all even classes mod 16 by exact quadratic-form pair identities",None,"gen:1","o","i",0),
("S14","O",["CLS"],"N=14 mod 16: G_{3,11}=S-C3*B-A*C11+C3*C11>0, S=sigma1(N/2)/8","sig14",GP+"BinaryQuadraticPairCount@c16c29f; experiments/M05,M06; bus:26","o","p",0),
("S14e","L",["S14"],"sign of the full expression (identity = pair count)","sig14","bus:26","e","p",0),
("S14n","L",["S14"],"cross term dropped: S-C3*B-A*C11>0","sig14_nocross","experiments/M05","o","n",0),
("S14p","L",["S14"],"E estimator of C3*C11 from Type-I data of tau with error < G_{3,11}",None,"bus:27","o","i",7),
("SOTH","L",["CLS"],"analogous identities (or a reduction to class 14) for the other 7 even classes mod 16",None,"gen:1","o","i",6),
# --- insufficient / near-miss ladder
("TY1","L",["R0"],"level N^0.4 Type-I equidistribution of {N-p} (BV-type data alone)","typeI","BV1965","o","n",0),
("GEH","L",["R0"],"GEH => twin primes or every large even N within 2 of p+q (parity)","typeI","Polymath8b","n","p",0),
("LNK","L",["R0"],"GRH & EH => N=p1+p2+2^a+2^b+2^c (K=3); root is K=0",None,GP+"research/checkpoint/2026-12-07-linnik-k3-grh-eh","n","p",0),
("T19","L",["R0"],"GRH => N=p+u, Omega(u)=1+k ceil(loglog N/k), 2<=k<=A loglog N",None,"proofs/T19-*.md (R6)","n","p",0),
("CHEN","L",["R0"],"N=p+P2; GRH: explicit 1+3, 1+4 for all N",None,"Chen1973; "+GP+"checkpoint/2026-11-26,27","n","p",0),
("EXC","L",["R0"],"E(X) << X^(7/12+eps); GRH: X^(69/200+eps)",None,"arXiv:2610.15559; Aquila 2026-12 (web scan r1)","n","i",0),
("EXC1","L",["R0"],"E(2X)-E(X) < 1 for all large X",None,GP+"tracks/exceptions","e","p",0),
("ABCr","L",["R0"],"ABC: constrains only high-power/small-radical configurations [uses ABC]",None,"notes/07-abc-leverage.md","x","p",0),
]
ids = [t[0] for t in T]; assert len(set(ids)) == len(ids)
N = {t[0]: dict(id=t[0], kind=t[1], parents=t[2], stmt=t[3], pred=("x/rev/pred/lib.py:" + t[4]) if t[4] else None, src=t[5], st=t[6],
                worlds=[None] * 5, g=t[7]) for t in T}
cost = {t[0]: t[8] for t in T}; pn = {t[0]: t[4] for t in T}
for i, n in N.items():
    if pn[i]: n["worlds"] = [int(res[pn[i]][w][1] == 0) for w in WN]
ch = collections.defaultdict(list)
for i, n in N.items():
    for p in n["parents"]: ch[p].append(i)
# --- automatic world kill (spec rule): open leaf that fails in real, or holds in a root-false world with no sibling breaking it
kills = []
for i, n in N.items():
    if n["kind"] != "L" or n["st"] != "o" or not pn[i]: continue
    w = n["worlds"]
    if w[0] == 0: n["st"] = "x"; kills.append([i, "real", res[pn[i]]["real"]]); continue
    for k in range(1, 5):
        if w[k] != 1: continue
        ok = all(N[p]["kind"] == "A" and any(N[s]["worlds"][k] == 0 for s in ch[p] if s != i) for p in n["parents"])
        if not ok: n["st"] = "x"; kills.append([i, WN[k], res[pn[i]][WN[k]]]); break
# --- minimal open-leaf cuts
def cuts(i, seen=()):
    n = N[i]
    if i in seen: return []
    if n["kind"] == "L": return {"k": [frozenset()], "c": [frozenset()], "o": [frozenset([i])]}.get(n["st"], [])
    if n["st"] == "x": return []
    cs = [cuts(c, seen + (i,)) for c in ch[i]]
    if n["kind"] == "A":
        if not cs or any(not c for c in cs): return []
        out = [frozenset().union(*combo) for combo in itertools.product(*cs)]
    else: out = [c for sub in cs for c in sub]
    out = set(out); return [c for c in out if not any(d < c for d in out)]
C = sorted(cuts("R0"), key=lambda c: (sum(cost[x] for x in c), sorted(c)))
freq = collections.Counter(x for c in C for x in c)
sig = collections.Counter(); obj = {}
for c in C:
    for x in c: obj.setdefault(pn[x] or "none", set()).add(x)
with open(D + "/tree.jsonl", "w") as f:
    for i in ids: f.write(json.dumps(N[i], ensure_ascii=False) + "\n")
old = [l for l in open(D + "/cuts.jsonl")] if os.path.exists(D + "/cuts.jsonl") else []
old = [l for l in old if json.loads(l)[0] != rnd]
with open(D + "/cuts.jsonl", "w") as f:
    f.writelines(old)
    for c in C: f.write(json.dumps([rnd, sorted(c), sum(cost[x] for x in c), "auto"]) + "\n")
CLSMAP = dict(asym="HSs LLC Bq EHs RATc T2M M34 SINC DM", prop="Z Dg OCI THETA L0 Wd", sign="OL LAY RC3 RLd", exact="S14p SOTH")
cls = {x: k for k, v in CLSMAP.items() for x in v.split()}
cut_cls = collections.Counter("+".join(sorted({cls.get(x, "?") for x in c})) for c in C)
scan = json.load(open(D + "/pred/scan-real.json")) if os.path.exists(D + "/pred/scan-real.json") else None
st = collections.Counter(n["st"] for n in N.values() if n["kind"] == "L")
summ = dict(round=rnd, nodes=len(N), leaves=sum(n["kind"] == "L" for n in N.values()), leaf_st=dict(st), kills=kills, cuts=len(C),
            leaf_freq=freq.most_common(), pred_classes={k: sorted(v) for k, v in obj.items()}, window=W["window"], worlds=WN, cut_classes=dict(cut_cls), class_def=dict(asym="implies full HL asymptotic (strictly more than root)", prop="implies central positive proportion", sign="one-sided Liouville sign on rough reflected support", exact="exact quadratic-form identity + sign"), scan_real=scan)
json.dump(summ, open(D + "/summary.json", "w"), ensure_ascii=False, indent=0); print(json.dumps(summ, ensure_ascii=False))
