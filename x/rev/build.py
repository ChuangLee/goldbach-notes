# x/rev/build.py -- emits tree.jsonl, cuts.jsonl from the node table below + pred/worlds.json.
# RUN: tools/run-limited.sh -m 1 python3 x/rev/build.py <round>
import json, sys, itertools, os, collections
D = os.path.dirname(os.path.abspath(__file__)); rnd = int(sys.argv[1]) if len(sys.argv) > 1 else 1
W = json.load(open(D + "/pred/worlds.json")); res = W["res"]; WN = W["worlds"]
if rnd >= 3 and os.path.exists(D + "/gen/R2/scan_big.worlds.262144-16777216.json"):          # r3: [B] job 42, 2000 rows per predicate on [2^18,2^24) overrides the 96-row window
    for k, v in json.load(open(D + "/gen/R2/scan_big.worlds.262144-16777216.json"))["res"].items():
        if k in res: res[k] = {w: (r if r[0] > 0 else res[k][w]) for w, r in v.items()}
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
("OL","O",["Oq"],"sum_{p<N, P^-(N-p)>N^(1/4)} lambda(N-p) <= 0","O","notes/00-status.md:1 (O)","o","n",6),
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
# --- round 2: one layer under the one-sided Liouville object (gen:2; x/rev/gen/R2/alladi.json, lp_cap.jsonl)
("OLd","L",["OL"],"L_4(N) <= 0 directly","O","gen:2","o","n",0),
("OLa","L",["OL"],"lambda-sifted law on complements at u=4: L_z/M_z = m(4)/omega(4)+o(1) = -0.0216 (Alladi m: (um)'=-m(u-1)); tolerance 0.0216","O","Alladi1982 (integers); gen:2 alladi.json","o","d",0),
("OLc","L",["OL"],"C2 <= M/2 at u=4 (semiprime share upper bound within 2.4% of its limit 0.4884)","O","gen:2 (exact restatement of OL: Omega<=3 on the support)","e","p",0),
("LSV","A",["RL"],"lambda-sieve: twisted Type-I level th2 on A={N-p} => linear sieve on classes lambda=+-1: E<=F(s)/2, O>=f(s)/2, s=u*th2 => L<=aM with (1+a)/(1-a)=F(s)/f(s); u=5: a=0.18 needs th2>=0.60, a=0.4 needs th2>0.507","rfb_L","Jurkat-Richert linear sieve (cited); gen:2 alladi.json","c","d",0),
("MGCr","L",["LSV"],"T_1(N)=sum_p lambda(N-p) << pi(N)/(log N)^(1+delta) at each large even N (upstream MGC is o(pi(N)): rate missing by one log)","t1","gen:2; gp@b4cb6fc:moebius-goldbach-complement","o","n",0),
("TWBV","O",["LSV"],"sum_{1<d<=N^th2} |T_d(N)| << pi(N)/(log N)^A, T_d=sum_{p=N mod d} lambda((N-p)/d)","tw","gen:2","o","n",0),
("TWd","L",["TWBV"],"TWBV(th2) directly, th2 in (0.5,0.6]","tw","gen:2","o","n",7),
("FI","A",["HLp"],"asymptotic sieve: a_n>=0 on squarefree n<=x, density g with (1.9); (R)&(B) => sum_{p<=x} a_p log p = H A(x)(1+O(log delta/log Delta)); here a_n=[n=N-p], x=N","hl","Friedlander-Iwaniec 1998 Ann.Math.148:1041-1065 Thm 1 (arXiv:math/9811186; text checked r3)","c","p",0),
("FIR","L",["FI"],"(R): sum_{d<=D} mu^2(d)|r_d(t)| <= A(x)(log x)^(-2^22) for all t<=x, some D with x^(2/3)<D<x (R1); for a_n=[n=N-p]: Type-I level D>N^(2/3) on {N-p}",None,"FI1998 (R),(R1)","o","i",9),
("FIB","L",["FI"],"(B): sum_m |sum_{N'<n<=2N', mn<=x} gamma(n,C) mu(mn) a_mn| <= A(x)(log x)^(-2^22) for every N' in (Delta^-1 sqrt(D), delta^-1 sqrt(x)) (B1), gamma(n,C)=sum_{d|n,d<=C} mu(d) (B2), every 1<=C<=x/D (B3); Delta>=delta>=2; D=x^(1-eps) leaves N' in (x^(1/2-eps'),x^(1/2-eps))",None,"FI1998 (B),(B1)-(B3); Selberg example a_n=(1+lambda(n))/2 satisfies (R) at D=x^(1-eps), fails (B)","o","i",8),
("ABCr","L",["R0"],"ABC: constrains only high-power/small-radical configurations [uses ABC]",None,"notes/07-abc-leverage.md","x","p",0),
]
# --- round 2: generated nodes (upstream gaps.json + arXiv:2306.17769 table via gen/R2/ingest.py; V1 leaves when present)
EX = [json.loads(l) for f in ("/gen/R2/nodes.jsonl", "/gen/V1/leaves.jsonl", "/gen/R3/nodes.jsonl") + (("/gen/R4/nodes.jsonl",) if rnd >= 4 else ()) + (("/gen/R5/nodes.jsonl",) if rnd >= 5 else ()) + (("/gen/R6/nodes.jsonl",) if rnd >= 6 else ()) + (("/gen/R7/nodes.jsonl",) if rnd >= 7 else ()) + (("/gen/R8/nodes.jsonl",) if rnd >= 8 else ()) + (("/gen/R14/nodes.jsonl",) if rnd >= 9 else ()) + (("/gen/R15/nodes.jsonl",) if rnd >= 10 else ()) + (("/gen/R16/nodes.jsonl",) if rnd >= 11 else ()) + (("/gen/R18/nodes.jsonl",) if rnd >= 13 else ()) + (("/gen/R18/nodes15.jsonl",) if rnd >= 15 else ()) if os.path.exists(D + f) for l in open(D + f)]
ST4 = {"G3_1": "x", "G3_3": "x"} if rnd >= 4 else {}     # r4: LP cuts found at N=16384 that have a prime-free world at N=65536 / 262144 ([B] job 51, gen/R4/relax.jsonl)
for n in EX: n["st"] = ST4.get(n["id"], n["st"])
OV5 = json.load(open(D + "/gen/R5/over.json")) if rnd >= 5 and os.path.exists(D + "/gen/R5/over.json") else {}     # r5: corrected statements / sources of earlier nodes (citations checked against the sources)
for n in EX: n.update({k: v for k, v in OV5.get(n["id"], {}).items()})
OV6 = json.load(open(D + "/gen/R6/over.json")) if rnd >= 6 and os.path.exists(D + "/gen/R6/over.json") else {}     # r6: added parents (cross cuts of the LED enumeration), pred + named-world rows of the ledger leaves, V2 merge
for n in EX: n.update({k: v for k, v in OV6.get(n["id"], {}).items()})
OV7 = json.load(open(D + "/gen/R7/over.json")) if rnd >= 7 and os.path.exists(D + "/gen/R7/over.json") else {}     # r7: dominated cross cuts set aside (kill-matrix implications), TW3 under the II-type node, MLB budget form, V3 merge
for n in EX: n.update({k: v for k, v in OV7.get(n["id"], {}).items()})
OV8 = json.load(open(D + "/gen/R8/over.json")) if rnd >= 8 and os.path.exists(D + "/gen/R8/over.json") else {}     # r8: final inventory: hand-off leaves (OL4, MLB), T1 centre, graded parity leaf, V4 status
for n in EX: n.update({k: v for k, v in OV8.get(n["id"], {}).items()})
T = [(t[0], t[1], t[2], OV5.get(t[0], {}).get("stmt", t[3]), t[4], OV5.get(t[0], {}).get("src", t[5])) + tuple(t[6:]) for t in T]
if rnd >= 12:
    with open(D + "/gen/X16/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
if rnd >= 14:
    with open(D + "/gen/X17/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
if rnd >= 16:
    with open(D + "/gen/X18/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
if rnd >= 17:
    with open(D + "/gen/X19/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
if rnd >= 18:
    with open(D + "/gen/X20/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
    # R19 arrived with a second RAT identifier. Import as diagnostics only.
    with open(D + "/gen/X20/r19.json", encoding="utf-8") as fh:
        annotations = json.load(fh)
    with open(D + "/gen/R19/nodes.jsonl", encoding="utf-8") as fh:
        for row in map(json.loads, filter(str.strip, fh)):
            if row["id"] in annotations:
                EX.append(dict(annotations[row["id"]], kind="L", parents=row["parents"],
                               st="n", g="d"))
if rnd >= 19:
    with open(D + "/gen/M50/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
if rnd >= 20:
    with open(D + "/gen/X21/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
if rnd >= 21:
    with open(D + "/gen/M53/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
if rnd >= 22:
    with open(D + "/gen/X22/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
if rnd >= 23:
    with open(D + "/gen/M57/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
    next(row for row in EX if row["id"] == "MNthree")["parents"].append("MR57")
if rnd >= 24:
    with open(D + "/gen/X25/nodes.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
if rnd >= 26:
    with open(D + "/gen/X25/graph.jsonl", encoding="utf-8") as fh:
        EX.extend(json.loads(line) for line in fh if line.strip())
# r25 admission: every gen/*/nodes.jsonl row not imported above enters as a proposed node (st "n", src prefixed "proposed;"),
# parents restricted to ids already present, so either machine can cite rev:<id> at once. A hand import above still wins.
# Each row may carry adv in {"kills","passes","blind"}: its reading against the standard adversary x/rev/adversary.json.
PROP = []; NOADV = []
if rnd >= 25:
    import glob
    have = {t[0] for t in T} | {n["id"] for n in EX}
    for path in sorted(glob.glob(D + "/gen/*/nodes.jsonl")):
        rd = os.path.basename(os.path.dirname(path))
        with open(path, encoding="utf-8") as fh:
            for row in (json.loads(line) for line in fh if line.strip()):
                if row["id"] in have:
                    continue
                row = dict(row, st="n", src="proposed; " + row.get("src", ""), pred=None, worlds=[None] * 8)
                PROP.append(dict(id=row["id"], round=rd, adv=row.get("adv"), dropped_parents=[x for x in row["parents"] if x not in have]))
                row["parents"] = [x for x in row["parents"] if x in have]
                have.add(row["id"]); EX.append(row)
    ADV0 = json.load(open(D + "/adversary.json", encoding="utf-8"))["since"]
    for path in sorted(glob.glob(D + "/gen/*/nodes.jsonl")):
        rd = os.path.basename(os.path.dirname(path))
        if rd in ADV0:
            with open(path, encoding="utf-8") as fh:
                NOADV += [json.loads(line)["id"] for line in fh if line.strip() and "adv" not in json.loads(line)]
    json.dump(dict(round=rnd, proposed=PROP, no_adv=NOADV), open(D + "/proposed.json", "w"), ensure_ascii=False, indent=0)
XW = {n["id"]: (n["pred"], n["worlds"]) for n in EX if n.get("pred") and "/" in n["pred"]}     # r3: nodes carrying their own predicate file and world row (V1, R3)
T += [(n["id"], n["kind"], n["parents"], n["stmt"], None if n["id"] in XW else n.get("pred"), n["src"], n["st"], n["g"], n.get("c", 6)) for n in EX]
RK = dict(T2M="A", M34="A", SINC="A", RC3="A")                       # anchors re-kinded: bridge proved upstream (T2M, M34, SINC) / case split (RC3, edge grade i)
AP = dict(HuLi=["PAN"], Bq=["TWBV"], Oq=["LIO"])                                             # added parents: Huang-Li => Pan's condition; (8) => TWBV (class-0 slice)
NP = dict(DM="t2", M34a="t2", Bq="tw55", EHs="tw55", RC3a="rfb_c3", RC3b="rfb_c3", RC3c="rfb_c3", RC3d="rfb_c3")
NEC = {"tw", "tw55", "t1"}                                          # necessary-only finite proxies: a world can fail them, holding grants nothing                 # predicates attached in round 2
WHY = {"HSs": "spectral: X_N zero-free region, not a per-N finite check below N~1e6", "LLC": "spectral plane; needs Li-Liu operator code", "RATc": "world-independent (L-function hypothesis)",
       "OCI": "needs zero data of odd characters mod N", "THETA": "automorphic normalisation", "S14p": "existential over estimators", "SOTH": "existential over identities",
       "Z": "needs T11 weight code", "Dg": "needs T12 bin code", "Wd": "needs T11 certificate code", "T2M": "now A-node", "SINC": "now A-node", "M34": "now A-node"}
T = [(t[0], RK.get(t[0], t[1]), t[2] + AP.get(t[0], []), t[3], NP.get(t[0], t[4]), t[5], t[6], t[7], t[8]) for t in T]
ids = [t[0] for t in T]; assert len(set(ids)) == len(ids)
NW = len(WN)
N = {t[0]: dict(id=t[0], kind=t[1], parents=t[2], stmt=t[3], pred=("x/rev/pred/lib.py:" + t[4]) if t[4] else None, src=t[5], st=t[6],
                worlds=[None] * NW, g=t[7]) for t in T}
# A thematic link is useful for retrieval, but is not an implication.
# Keep source records intact and apply edge-specific corrections on export.
if rnd >= 9:
    with open(D + "/related.json", encoding="utf-8") as fh:
        related = json.load(fh)
    for i, reasons in related.items():
        if i in N:
            parents = N[i]["parents"]
            if any(p not in parents for p in reasons):
                raise ValueError("stale related edge " + i)
            N[i]["related"] = reasons
            N[i]["parents"] = [p for p in parents if p not in reasons]
for i in WHY:
    if i in N and not N[i]["pred"]: N[i]["np"] = WHY[i]
cost = {t[0]: t[8] for t in T}; pn = {t[0]: t[4] for t in T}
# cost = -log(delta*) where a one-sided tolerance is available [d: limit densities alladi.json; n: window margin]; V1 frontier overrides when present
AL = {r["u"]: r for r in json.load(open(D + "/gen/R2/alladi.json"))["rows"]} if os.path.exists(D + "/gen/R2/alladi.json") else {}
import math
TOL = {}
if AL:
    TOL = dict(OLd=-AL[4]["L_over_M"], OLa=-AL[4]["L_over_M"], RLd=0.18 - AL[5]["L_over_M"], RC3=0.40 - AL[5]["oddcomp_over_M"], LAY=0.1009, MGCr=0.5)
    for a in "abcd": TOL["RC3" + a] = 0.30 - AL[5]["oddcomp_over_M"]
for i, d in TOL.items():
    if i in cost: cost[i] = round(-math.log(d), 3)
for i, n in N.items():
    if pn[i]: n["worlds"] = [int(res[pn[i]][w][1] == 0) for w in WN]
for i, (pf, ww) in XW.items(): N[i]["pred"] = pf; N[i]["worlds"] = (list(ww) + [None] * NW)[:NW]
# --- r3 unified price: pi = exclusion power on the prime-free selector polytope (gen/R3/price.json), same unit for every leaf; None = world-blind
PRF = "/gen/R7/price.json" if rnd >= 7 and os.path.exists(D + "/gen/R7/price.json") else "/gen/R5/price.json" if rnd >= 5 and os.path.exists(D + "/gen/R5/price.json") else "/gen/R4/price.json" if rnd >= 4 and os.path.exists(D + "/gen/R4/price.json") else "/gen/R3/price.json"
PR = json.load(open(D + PRF)) if rnd >= 3 and os.path.exists(D + PRF) else None
def price(i):
    n = N[i]
    if PR is None: return None
    if i in PR["leaf"]: return PR["leaf"][i]
    w = n["worlds"]
    fk = [v for v in w[1:] if v is not None]
    if w[0] is not None and fk and (pn[i] or i in XW) and pn[i] not in NEC: return dict(pi=round(1 - sum(1 for v in fk if v == 1) / len(fk), 3), pm="w%d" % len(fk))
    return dict(pi=None, pm="blind")
ch = collections.defaultdict(list)
for i, n in N.items():
    for p in n["parents"]: ch[p].append(i)
# --- world kill, V1.2: open leaf failing in real is dead; a cut is dead if the tree evaluates to true in a root-false world when exactly the cut's
#     leaves (those holding there) and the k/c leaves (holding unless their pred fails there) are granted
kills = []
for i, n in N.items():
    if n["kind"] == "L" and n["st"] == "o" and pn[i] and n["worlds"][0] == 0: n["st"] = "x"; kills.append([i, "real", res[pn[i]]["real"]])
def ev(i, k, cut, seen=()):
    n = N[i]
    if i in seen or n["st"] in ("x", "n", "e"): return False
    if n["kind"] == "L":
        if n["st"] in ("k", "c"): return n["worlds"][k] != 0
        return i in cut and n["worlds"][k] == 1 and pn[i] not in NEC
    cs = [ev(c, k, cut, seen + (i,)) for c in ch[i] if N[c]["st"] not in ("n",)]
    cs = [v for c, v in zip([c for c in ch[i] if N[c]["st"] not in ("n",)], cs) if not (N[c]["st"] in ("x", "e") and n["kind"] == "O")]
    return (all(cs) and bool(cs)) if n["kind"] == "A" else any(cs)
# --- minimal open-leaf cuts
def cuts(i, seen=()):
    n = N[i]
    if i in seen: return []
    if n["kind"] == "L": return {"k": [frozenset()], "c": [frozenset()], "o": [frozenset([i])]}.get(n["st"], [])
    if n["st"] == "x": return []
    cs = [cuts(c, seen + (i,)) for c in ch[i] if N[c]["st"] != "n"]
    if n["kind"] == "A":
        if not cs or any(not c for c in cs): return []
        out = [frozenset().union(*combo) for combo in itertools.product(*cs)]
    else: out = [c for sub in cs for c in sub]
    out = set(out); return [c for c in out if not any(d < c for d in out)]
C0 = cuts("R0"); C = []; ckill = []
for c in sorted(C0, key=lambda cut: (len(cut), sorted(cut))):
    kw = [WN[k] for k in range(1, NW) if ev("R0", k, c)]
    if kw: ckill.append([sorted(c), kw])
    else: C.append(c)
alive = set(x for c in C for x in c)
for c, kw in ckill:
    for x in sorted(c):
        if x not in alive and N[x]["st"] == "o" and len(c) == 1: N[x]["st"] = "x"; kills.append([x, kw[0], res[pn[x]][kw[0]]])
PL = {i: price(i) for i, n in N.items() if n["kind"] == "L" and n["st"] == "o"} if PR else {}
def ckey(c):
    if not PR: return (sum(cost[x] for x in c),)
    ps = [PL[x]["pi"] for x in sorted(c)]; nb = sum(v is None for v in ps); pv = [v for v in ps if v is not None]
    return (nb > 0, max(pv, default=1.0), round(sum(pv), 3), nb)
C = sorted(C, key=lambda c: (ckey(c), sorted(c)))
freq = collections.Counter(x for c in C for x in sorted(c))
sig = collections.Counter(); obj = {}
for c in C:
    for x in sorted(c): obj.setdefault(pn[x] or "none", set()).add(x)
with open(D + "/tree.jsonl", "w") as f:
    for i in ids: f.write(json.dumps(dict(N[i], pk="nec" if pn[i] in NEC else None, c=cost[i] if N[i]["kind"] == "L" and N[i]["st"] == "o" else None, **({"pi": PL[i]["pi"], "pm": PL[i]["pm"], **({"d": PL[i]["d"]} if PL[i].get("d") is not None else {}), **({k_: PL[i][k_] for k_ in ("tol", "piG", "kav", "B2") if PL[i].get(k_) is not None})} if i in PL else {})), ensure_ascii=False) + "\n")
old = [l for l in open(D + "/cuts.jsonl")] if os.path.exists(D + "/cuts.jsonl") else []
old = [l for l in old if json.loads(l)[0] != rnd]
with open(D + "/cuts.jsonl", "w") as f:
    f.writelines(old)
    for c in (C if PR else []): f.write(json.dumps([rnd, sorted(c), dict(zip(("blind", "bottleneck", "sum_pi", "n_blind"), ckey(c))), "auto; pi=exclusion power (%s); tol=%s; piG=%s" % (PRF[1:], sorted({str(PL[x].get("tol")) for x in c}), [PL[x].get("piG") for x in sorted(c)])]) + "\n")
    for c in ([] if PR else C): f.write(json.dumps([rnd, sorted(c), round(sum(cost[x] for x in c), 3), "auto; cost=-log(delta*) on " + ",".join(sorted(set(c) & set(TOL))) if set(c) & set(TOL) else "auto; hand cost"]) + "\n")
CLSMAP = dict(asym="HSs LLC Bq EHs RATc T2M M34 SINC DM T2c11 T2c12 T2c13 T2c22 T2c23 T2c33 M34a SNc MB41 BM44 HUAd NA46 PANd FIR FIB", prop="Z Dg OCI THETA L0 Wd",
              sign="OL OLd OLa LAY RC3 RC3a RC3b RC3c RC3d RLd MGCr TWd", exact="S14p SOTH", comb="ZHa ZHb",
              cap="TW0 TW2 TW3 TW4 CN3 CN2 I6 I7 TAUc", ledger="HLmu TSF T1P ODDc T1s W635 CN3s T5q OL4 MLB", deg2="SPEC", minor="G1_03 G1_04 G1_07 G1_08 G1_11")
cls = {x: k for k, v in CLSMAP.items() for x in v.split()}
cut_cls = collections.Counter("+".join(sorted({cls.get(x, "?") for x in c})) for c in C)
scan = json.load(open(D + "/pred/scan-real.json")) if os.path.exists(D + "/pred/scan-real.json") else None
st = collections.Counter(n["st"] for n in N.values() if n["kind"] == "L")
def dep(i, seen=()):
    return 0 if i in seen else 1 + max([dep(c, seen + (i,)) for c in ch[i]], default=0)
multi = {i: n["parents"] for i, n in N.items() if len(n["parents"]) > 1}
summ = dict(round=rnd, depth=dep("R0"), multi_parent=multi, cut_sizes=dict(collections.Counter(len(c) for c in C)), cut_kills=ckill, cheapest=[[sorted(c), list(ckey(c)) if PR else round(sum(cost[x] for x in c), 3)] for c in C[:8]], price=(dict(unit=PR["unit"], classes=dict(collections.Counter(v["pm"] for v in PL.values())), priced_cuts=sum(1 for c in C if not ckey(c)[0]), blind_cuts=sum(1 for c in C if ckey(c)[0])) if PR else None), tol=TOL, nodes=len(N), leaves=sum(n["kind"] == "L" for n in N.values()), leaf_st=dict(st), kills=kills, cuts=len(C),
            leaf_freq=freq.most_common(), pred_classes={k: sorted(v) for k, v in obj.items()}, window=W["window"], worlds=WN, cut_classes=dict(cut_cls), class_def=dict(asym="implies full HL asymptotic (strictly more than root)", prop="implies central positive proportion", sign="one-sided Liouville sign on rough reflected support", exact="exact quadratic-form identity + sign"), scan_real=scan)
json.dump(summ, open(D + "/summary.json", "w"), ensure_ascii=False, indent=0); print(json.dumps(summ, ensure_ascii=False))
