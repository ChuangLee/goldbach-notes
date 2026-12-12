# x/rev/gen/R4/table.py -- R4 raw rows -> table.json (per-tolerance tables), price.json (leaf prices with tolerance tag + two-sided price of blind leaves), nodes.jsonl (R4 subtree)
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R4/table.py      (reads only)
import json, os, collections
H = os.path.dirname(os.path.abspath(__file__)); R3 = os.path.join(H, "..", "R3")
def rows(f): return [json.loads(l) for l in open(os.path.join(H, f))] if os.path.exists(os.path.join(H, f)) else []
def last(rs, key):
    d = collections.OrderedDict()
    for r in rs: d[key(r)] = r
    return list(d.values())
grh = rows("grh.jsonl"); bv = rows("bv.jsonl"); spec = rows("spec.jsonl"); wall = rows("wall.jsonl"); two = rows("two.jsonl"); relax = rows("relax.jsonl"); corner = rows("corner.jsonl")
G = {}
for r in grh:
    k = "fam:" + r["fam"] + ("@k%g" % r["kappa"] if "kappa" in r else "") if "fam" in r else "cut:" + r["cut"] if "cut" in r else "hard:" + r["hard"] if "hard" in r else "info"
    G.setdefault(str(r["N"]), {})[k] = {x: r[x] for x in ("Bstar", "pi", "shift_log2", "dead", "rows", "info") if x in r}
BV = {}
for r in bv:
    k = "info" if "info" in r else ("base" if "fam" in r else "cut:" + r["cut"])
    BV.setdefault(str(r["N"]), {}).setdefault(k, {})[str(r.get("eps", ""))] = r.get("Bstar", r.get("info"))
SP = last([r for r in spec], lambda r: (r["N"], r.get("block"), r.get("th2"), r.get("c")))
WL = last([r for r in wall if "th2" in r], lambda r: (r["N"], r["th2"], r["tag"])); WI = last([r for r in wall if "c3_lim" in r], lambda r: r["N"])
TW = dict(table=[r for r in two if "k" in r and "mode" not in r], sa=last([r for r in two if r.get("mode") == "sa"], lambda r: (r["N0"], r["D"], r["k"], r["B"])), stripe=last([r for r in two if r.get("mode") == "stripe"], lambda r: (r["N0"], r["D"], r["k"], r["B"])))
R3c = [json.loads(l) for l in open(os.path.join(R3, "price.jsonl"))]; pers = collections.defaultdict(list)
for r in R3c:
    if r["mode"] == "combo" and "cut" in r: pers[",".join(sorted(r["cut"]))].append(r["N"])
pers = {k: sorted(set(v)) for k, v in pers.items()}
tol = dict(R="tau*sqrt(sum f^2) per row, tau=1 (random/Montgomery scale; per-modulus this is beyond GRH)", G1="sqrt(N)log(N)/(8 pi) per row (GRH, explicit-constant shape; theorem)", G2="sqrt(N)log(N)^2 per row: exceeds pi(N) for N<~3e7, no finite shadow in reach",
           BV="G1 per row AND sum_d |E_d| <= eps*pi(N) (th1<=1/2: Bombieri-Vinogradov, theorem with eps=(log N)^-A; th1>1/2: EH(th1), open)", leaf="open-leaf rows keep their own stated tolerance")
out = dict(tol=tol, grh=G, bv=BV, spec=SP, wall=dict(info=WI, rows=WL), two=TW, relax=relax, corner=corner, persist_R=pers,
           laws=["two-sided: linear GRH data admit stripe worlds on windows k<=L(1/4-1/(2B)), L<~sqrt(N)log^2(N)/(8pi) [d+n]; vertex-cover worlds cap~exp(c k/log N) under any sqrt-scale linear data [d+n]; RH variance kills k>=C log^2 N [known]",
                 "spectral II at c=1 (as bilinearly random as the real complements): shift_log2 >= 1.53 at th2=.3, N=16384 (cutting planes, lower bound) vs 0.01 for 256 random-coefficient rows [n]",
                 "under I(1/2)+T(th2) the prime mass sits on Omega=3 numbers WITH a factor <= N^th2 (share .94..1.16), rough-P3 share .21,.17,.03,0,0 at th2=.2..4 (N=65536); with CNT3 pinned: rough P3 + smooth Omega=5 [n]",
                 "theorem-tolerance G1 alone: no cut with I/T/CNT rows is dead at N=65536; only {OL,WZS}. G1 + BV-mean eps<=.1 (1/log N=.09), N=65536: dead = {T.5}, {CNT3,T.3}, {OL,WZS}, {RC3,RLd,I3}; at eps=.03 also {CNT2,CNT3,T.2}; with EH(.6) in mean: {CNT2,CNT3}; EH(.7): {CNT2,CNT3 at 10%}, {OL}, {T.4} [n]"])
json.dump(out, open(H + "/table.json", "w"), indent=0)
# ---- prices
P3 = json.load(open(os.path.join(R3, "price.json"))); L = P3["leaf"]; g65 = G.get("65536", {}); gf = lambda k: (g65.get(k) or {}).get("pi")
TG = dict(OLd="hard:OL", OLa="hard:OL", RLd="hard:RLd", LAY="hard:LAY", CN2="fam:CNT2", CN3="fam:CNT3", TW0="fam:T.0", MGCr="fam:T.0", I3w="fam:I3g")
for a in "abcd": TG["RC3" + a] = "hard:RC3"
for i, v in L.items():
    v["tol"] = "hard" if v["pm"].startswith("hard") else ("R" if i in ("I3w", "I6", "I7", "FIR") else "leaf+R(I rows)"); v["piG"] = max(gf(TG[i]) or 0.0, 0.0) if i in TG and gf(TG[i]) is not None else None
for i in ("I3w", "I6", "I7"): L[i]["note"] = "at tolerance G1 this row family is a GRH theorem with pi=0 (rows with A_d<G1 vacuous: effective level N^.39 at 65536)"
F = "two:F per-N Fourier statement; with matched major arcs it is root-equivalent in every two-sided world"
for i in ("BM44", "MB41", "HUAd", "PANd", "NA46", "SNc", "T2c11", "T2c12", "T2c13", "T2c22", "T2c23", "T2c33"):
    L[i] = dict(pi=1.0, pm=F, tol="two", kav="averaged over N in windows: X^(8/33+eps) asymptotic (MRT 2019), X^(7/108+eps) existence (Jia); GRH: log^(6+eps) asymptotic (KPP 1993), C log^2 existence")
for i in ("Bq", "EHs"): L[i] = dict(pi=None, pm="blind2:tape-linear AP data of any level; stripe worlds of cap 2/(1-4k/L) pass it for L<N/log^2: the edge to root uses f in {0,1}", tol="two", B2=2.0)
for i, src, tl in (("OLw", "OLa", "hard"), ("WZSw", None, "hard"), ("CN2r", "CN2", "leaf:10% relative"), ("CN3r", "CN3", "leaf:10% relative"), ("EH7", "I7", "BV-mean eps<=.1 + G1 per row")):
    L[i] = dict(pi=L[src]["pi"] if src else 0.0, pm="r4:" + (L[src]["pm"] if src else "hard:WZS"), tol=tl, piG=(L[src].get("piG") if src else max(gf("hard:WZS") or 0.0, 0.0)))
L["K1"] = dict(pi=None, pm="blind2:two-sided only; window price k in [1, C log^2 N)", tol="two")
json.dump(dict(unit=P3["unit"] + " | r4: tol = tolerance class of the leaf's rows, piG = price with Type-I rows at G1; two-sided unit for tape statements: (cap B2*, window k)", leaf=L,
               cutsG={k[4:]: v for k, v in g65.items() if k.startswith("cut:") or k.startswith("hard:")}, persist_R=pers), open(H + "/price.json", "w"), indent=0)
# ---- nodes
NO = [None] * 8; nd = []
def node(i, kind, par, stmt, st, gr, src="gen:4/R4", **kw): nd.append(dict(id=i, kind=kind, parents=par, stmt=stmt, pred=None, src=src, st=st, worlds=NO, g=gr, **kw))
node("TWO", "O", ["R0"], "two-sided capacity: tape data D with B2*(k=1|D)=inf (no weighted prime tape f>=0 with sum f(a)f(N-a)=0 matches D) for all large even N => root; gen/R4/two*.py", "o", "p")
node("TWv", "A", ["TWO"], "AND(VARh, K1): RH variance kills windows k>=C log^2 N [known]; K1 closes k from C log^2 N down to 1", "c", "d")
node("VARh", "L", ["TWv"], "Selberg variance of primes in intervals of every length h>=1 under RH => consecutive non-Goldbach evens <= C log^2 N", "k", "p", src="Selberg 1943; Goldbach numbers in short intervals under RH (Katai; Montgomery-Vaughan 1975; Goldston 1990; Languasco-Perelli)")
node("K1", "L", ["TWv"], "datum on the prime tape resolving a relative 1/log N perturbation correlated with N: kills vertex-cover worlds (cap 1+c k/log N) for 1<=k<C log^2 N", "o", "i", c=9)
node("G4_1", "A", ["CAP"], "AND(OLw,WZSw) => B*=inf under GRH tolerance G1 at N=16384,65536; under R at 16384,65536,262144", "c", "n")
node("OLw", "L", ["G4_1"], "sum_{P^-(N-p)>N^(1/4)} lam(N-p) <= 0", "o", "n", c=3)
node("WZSw", "L", ["G4_1"], "#{p: Omega(N-p)=3, P^-(N-p)>N^(1/4)} <= 0.49927925 * #{p: P^-(N-p)>N^(1/4)}", "o", "n", c=5)
node("G4_2", "A", ["CAP"], "AND(EH7,CN2r,CN3r) => B*=inf: EH(0.7) in mean (sum_{d<=N^.7}|E_d|<=eps pi(N), eps<=.1, each |E_d|<=G1) + Omega=2 and Omega=3 counts to 10% relative; dead at N=16384 (eps<=.1); with EH(0.6) dead at eps<=.1", "c", "n")
node("EH7", "L", ["G4_2"], "Elliott-Halberstam in mean for the Goldbach class a=N, moduli d<=N^0.7 (0.6 suffices at N=16384): sum_d |pi(N;d,N)-pi(N)/phi(d)| <= eps*pi(N)", "o", "n", c=8)
node("EH7n", "L", ["EH7"], "near: level 66/107 for the Goldbach class with well-factorable weights (Lichtman 2023, Goldbach beyond the square-root barrier); 3/5 triply well-factorable fixed a (Maynard 2020); BV level 1/2 all weights", "n", "p", src="arXiv:2309.08522; Maynard Mem. AMS primes in APs to large moduli II")
node("CN2r", "L", ["G4_2"], "#{p<N: Omega(N-p)=2} = main(N)(1+-0.1)", "o", "n", c=7)
node("CN3r", "L", ["G4_2"], "#{p<N: Omega(N-p)=3} = main(N)(1+-0.1)", "o", "n", c=7)
node("BAS", "L", ["CN2r", "CN3r"], "Bombieri asymptotic sieve: level of distribution 1 => every rough-weighted layer count = (1+(-1)^k delta) main with one delta; any single layer count to o(1) is then equivalent to the asymptotic root", "n", "p", src="Bombieri 1976 The asymptotic sieve; Friedlander-Iwaniec Opera de Cribro ch.16")
node("LWW", "L", ["TW0", "MGCr"], "near: sum_{p<=x} mu(p+2) = o(pi(x)) unconditionally [preprint]; shift h~x under quasi-RH (their Remark 3, not written out), lambda for mu (Remark 1); gives T_1 at relative o(1), leaf needs <=2% at N=16384 and the cut {I3w,CN3,TW0} is lost at N>=65536", "n", "p", src="Lu-Wang-Wu arXiv:2610.20242 [depends on preprint]")
open(H + "/nodes.jsonl", "w").write("".join(json.dumps(n) + "\n" for n in nd))
print(len(nd), "nodes;", {k: v for k, v in pers.items() if len(v) == 3})
