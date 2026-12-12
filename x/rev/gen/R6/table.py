# x/rev/gen/R6/table.py -- R6 raw rows (surv.jsonl, kill.jsonl, rough6.jsonl, skel.jsonl, twos.json, gen/V2/law.json) -> table.json, nodes.jsonl, over.json
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R6/table.py      (reads only)
import json, os, collections
H = os.path.dirname(os.path.abspath(__file__)); rd = lambda f: [json.loads(l) for l in open(os.path.join(H, f))] if os.path.exists(os.path.join(H, f)) else []
surv = {}
for r in rd("surv.jsonl"): surv.setdefault(str(r["N"]), {}).update(r["tab"])
kill = rd("kill.jsonl"); named = {}; enum = {}; worlds = {}; K = {}; cheap = {}; transport = {}
for r in kill:
    k = "%d|%g" % (r["N"], r["eps"])
    if r["mode"] == "named": named[str(r["N"])] = dict(leaves=r["leaves"], eps=r["eps"], cols={w: dict(base_bv_use=v["base_bv_use"], holds="".join(str(int(v["holds"][l])) for l in r["leaves"]), resid=v["resid"]) for w, v in r["worlds"].items()})
    elif r["mode"] == "enum": enum[k] = dict(lps=r["lps"], alive=r["alive"], n_max=r["n_max"], minimal_dead=r["minimal_dead"])
    elif r["mode"] == "worlds": worlds[k] = [dict(id=w["id"], kind=w["kind"], cap=w["cap"], cap_cell=w["cap_cell"], breaks=w["breaks"], shares=w["shares"], zero=w["zero"], miss={b: w["resid"][b] for b in w["breaks"]}) for w in r["worlds"]]
    elif r["mode"] == "K": K[k] = dict(rows=r["rows"], cols=r["cols"], K=r["K"], led_cut_hit=r["led_cut_hit"])
    elif r["mode"] == "cheap": cheap.setdefault(k, []).append(dict(cut=r["cut"], dead=r["dead"], Bstar_full=r["Bstar_full"], drops=[[z["drop"], z["Bstar"], z.get("Bstar_cell"), z.get("miss"), z.get("kind")] for z in r["drops"]], cheapest=r["cheapest"]))
    elif r["mode"] == "transport": transport["%d<-%d|%g" % (r["N"], r["N0"], r["eps"])] = r["rows"]
# factor structure of the minimal dead sets: L-pins x odd-pins
LP = ["T1P", "T1s", "T5q", "TSF", "HLmu"]; OP = ["ODDc", "W635", "CN3s"]; fac = {}
for k, e in enum.items():
    two = [c for c in e["minimal_dead"] if len(c) == 2]; fac[k] = dict(product_cuts=[c for c in two if (c[0] in LP) != (c[1] in LP) and set(c) & set(OP)], other=[c for c in e["minimal_dead"] if not (len(c) == 2 and (c[0] in LP) != (c[1] in LP) and set(c) & set(OP))])
rg = rd("rough6.jsonl"); mlb = [r for r in rg if r["mode"] == "mlb"]; fix = [r for r in rg if r["mode"] == "fix"]; dl = [r for r in rg if r["mode"] == "delta"]; me = [r for r in rg if r["mode"] == "mlbeps"]
sk = rd("skel.jsonl"); skel = [dict(X=r["X"], tag=r["tag"], th2=r.get("th2"), cost=r.get("cost"), open_atoms=r.get("open_atoms"), support=r.get("support"), exact=r.get("exact"), top={k: v[2][:4] for k, v in r["by_class"].items()} if "by_class" in r else r.get("atoms")) for r in sk]
tw = json.load(open(H + "/twos.json")) if os.path.exists(H + "/twos.json") else None
V2 = json.load(open(os.path.join(H, "..", "V2", "law.json")))
T = dict(round=6,
    survival=dict(unit="None = dead (no prime-free world holds the cut); number = B* of a world holding it; tolerance G1+BV(eps), eps='log' = 1/log N, 'G1' = per-row only", by_N=surv),
    kill=dict(leaves_def="x/rev/gen/R6/c6.py W6.leaves: HLmu=T(.5) rows in mean budget eps*M; TSF=squarefree T rows d<=N^.5 at sqrt; T1P=L to .5P; ODDc=each odd layer to .1P; T1s=T_1 at sqrt; W635 at sqrt; CN3s=Omega3 count to 10%; T5q=T(.35) at sqrt; OL4=L_S<=0 (u=4); WZ3=W3_S<=.49927925 P; MLB=M_S>=P",
              named=named, enum=enum, factor=fac, worlds=worlds, K=K, cheapest=cheap, transport=transport),
    mlb=dict(rows=[dict(N=r["N"], u=r["u"], win=r["win"], M=r["M"], P=r["P"], thr=r["thr"], rho=r["rho"]) for r in mlb], eps_grid=[dict(N=r["N"], thr=r["thr"], rho=r["rho"]) for r in me],
             law="rho_S = rho0(th1) - eps*M/M_S on the BV-active range (N=2^14: rho0=.938,.978,.978,.998 at th1=.5,.55,.6,.65): each unit of mean budget vacates one unit of rough mass; eps*(kappa,th1)=(rho0-thr_kappa)*M_S/M = .112/.129 (K/2), .084/.101 (kappa=4), .177/.194 (kappa=2) at th1=.5/.65 [n]"),
    fix=dict(model="c6.W6.base: plain Type-I rows budget eps*M, each window family its own budget eps*(window count), per-row G1/sqrt(3)", rows=[{k: v for k, v in r.items() if k != "mode"} for r in fix]),
    delta=[{k: v for k, v in r.items() if k != "mode"} for r in dl],
    skeleton=dict(question="exact pointwise identities 1_P = sum a_i f_i on odd m in (sqrt X, X) over the statistic dictionary, min sum cost|a| (x/rev/gen/R6/skel.py)", rows=skel,
                  two_sided=None if tw is None else dict(columns=tw["columns"], rank=tw["rank"], nullity=tw["nullity"], relations=[r["rel"] for r in tw["relations"]], with_prime_column=[r["rel"] for r in tw["with_prime"]])),
    V2=dict(grade=V2["grade"], results=V2["results"]))
json.dump(T, open(H + "/table.json", "w"), indent=0)
# ---- nodes and overrides
nm = named.get("65536") or named.get("16384"); order = ["liouville", "random", "rough", "hole", "odd", "rough100", "rough300"]; over = {}
if nm:
    for i, l in enumerate(nm["leaves"]): over[l] = dict(pred="x/rev/gen/R6/c6.py:W6.leaves", worlds=[1] + [int(nm["cols"][w]["holds"][i]) for w in order])
e1 = enum.get("65536|0.1") or enum.get("16384|0.1"); par = collections.defaultdict(list); nodes = []
have = {("ODDc", "T1P"): "L5b", ("T1s", "W635"): "L5p", ("CN3s", "T5q"): "L5c"}; j = 0
if e1:
    for c in e1["minimal_dead"]:
        if len(c) != 2 or tuple(c) in have or "WZ3" in c or "MLB" in c or "OL4" in c: continue
        j += 1; i = "L6x%d" % j; nodes.append(dict(id=i, kind="A", parents=["LED"], stmt="minimal dead set of the LED leaf enumeration (kill.py enum, eps=.1): {%s}: one L-pin x one odd-layer pin" % ",".join(c), pred=None, src="gen:6/R6", st="c", worlds=[None] * 8, g="n")); [par[x].append(i) for x in c]
nodes.append(dict(id="L6i", kind="A", parents=["LED"], stmt="P = (1/2) sum_{d|P(z)} (mu(d) I_d - T_d) on m with Omega<=2 after sifting (z>=N^(1/3)): M_S = sum_{d|P(z)} mu(d) I_d, L_S = sum_{d|P(z)} T_d (unsigned); L5a and L5d at u<=3 are the same identity; found by skel.py as the min-cost representation", pred=None, src="gen:6/R6/skel.py", st="c", worlds=[None] * 8, g="p")); par["TSF"].append("L6i")
old = {l["id"]: l for l in (json.loads(x) for x in open(os.path.join(H, "..", "R5", "nodes.jsonl")))}
for l, ps in par.items(): over.setdefault(l, {})["parents"] = old[l]["parents"] + ps
me0 = me[0] if me else None
over.setdefault("MLB", {})["stmt"] = old["MLB"]["stmt"] + "; r6 finite shadow (u=4, eps=.1): rho=.591,.631,.631,.651 (2^14), .555,.576,.586,.598 (2^16) at th1=.5,.55,.6,.65 vs thr K/2 .549,.514 and kappa=4 .648,.607; rho is linear in eps with slope -M/M_S (depletion = budget)"
over["K1q"] = dict(stmt="near: Goldbach average over a window; V2 (grade d + n): for every fixed 1<a<2 two-sided worlds with window k=(log N)^a and cap 2+O(sqrt(k)/log N) pass AP x interval, variance (all h) and Fourier data; k*(H0) ~ log^2 N + log N sqrt(H0) when the variance datum holds only for h>=H0; with RH variance => k<C log^2 N the two-sided window price is log^2 N exactly", src="logs/V2-two-sided-window.md, x/rev/gen/V2/law.json")
nodes.append(dict(id="MLBv", kind="L", parents=["MLB"], stmt="near: V3 (Codex, running): support regions of the lower-bound beta-sieve weights that are triply well-factorable at level in (1/2,153/256] for a=N, u in (3.4,4]", pred=None, src="codex-tasks/V3-lower-sieve-level.md", st="n", worlds=[None] * 8, g="i"))
open(H + "/nodes.jsonl", "w").write("".join(json.dumps(n) + "\n" for n in nodes)); json.dump(over, open(H + "/over.json", "w"), indent=0)
print(len(nodes), "nodes;", len(over), "overrides; survival N:", list(surv), "; enum:", {k: (v["n_max"], len(v["minimal_dead"])) for k, v in enum.items()})
