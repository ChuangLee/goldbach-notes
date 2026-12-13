# [A] R14: 图谱完整性审计。RUN: python3 x/rev/gen/R14/holes.py -> x/kg/holes.json
import json, os, re, collections
R = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))
J = lambda p: [json.loads(l) for l in open(os.path.join(R, p), encoding="utf-8") if l.strip()]
cards = {c["id"]: c for c in J("x/ideas/index.jsonl")}; coords = {c["id"]: c for c in J("x/kg/coords.jsonl")}; tree = {t["id"]: t for t in J("x/rev/tree.jsonl")}
forks = json.load(open(os.path.join(R, "x/ideas/forks.json"))); infork = {c for f in forks for c in f["cards"]}
G = [i for i in cards if i[0] == "G"]; Nn = [i for i in cards if i[0] == "N"]
rel = lambda a, b: any(e["to"] == b for e in cards[a]["edges"]) or any(e["to"] == a for e in cards[b]["edges"])
suff = [i for i in cards if any(e["relation"] == "足以" and e["to"] == "G00" for e in cards[i]["edges"])]
unread = lambda c: c is None or (not c.get("same")) and (c.get("real") in (None, "unread") or c.get("fake") in (None, "unread"))
notes = " ".join(open(os.path.join(R, "notes", f), encoding="utf-8").read() for f in os.listdir(os.path.join(R, "notes")) if f.endswith(".md") and f != "log.md")
treetxt = " ".join(t["stmt"] + " " + str(t["src"]) for t in tree.values()); srctxt = open(os.path.join(R, "x/ideas/SOURCES.md"), encoding="utf-8").read()
routes = {"Ford-Maynard prime-producing sieves": "2407.14368|prime.producing", "Li-Liu (1+a) axis": "2606.05224|1\\+1\\.9", "Siegel zeros <-> Goldbach": "Siegel", "Granville refinements (GRH equivalents)": "Granville",
          "exceptional set": "exceptional set|例外集|E\\(X\\)", "function field analogue": "function field|函数域", "Linnik powers of two": "Linnik", "density / Schnirelmann / Ramare": "Schnirelmann|Ramar",
          "transference (Green-Tao, Shao)": "transference|Green.Tao|Shao", "random models (Cramer, Hawkins)": "Cram|Hawkins", "pair correlation": "pair correlation|Montgomery", "zero density": "zero.density|零点密度",
          "Heath-Brown identity / Vaughan": "Heath.Brown|Vaughan", "ternary (Helfgott)": "Helfgott|ternary|三元", "Bombieri asymptotic sieve": "asymptotic sieve|渐近筛", "Chen / switching": "Chen|switching|切换",
          "Elliott-Halberstam": "Elliott|EH", "Chowla / Liouville": "Chowla|Liouville", "Li-Liu spectral": "li-liu|Li.Liu", "Kloosterman / dispersion": "Kloosterman|dispersion", "ABC route": "abc|ABC"}
cov = {k: dict(tree=len(re.findall(p, treetxt, re.I)), cards=len(re.findall(p, srctxt, re.I)), notes=len(re.findall(p, notes, re.I))) for k, p in routes.items()}
st = collections.Counter(t["st"] for t in tree.values())
out = dict(
  sufficient=dict(n=len(suff), no_coords=[i for i in suff if i not in coords], unread_reading=[i for i in suff if unread(coords.get(i))], not_in_fork=[i for i in suff if i not in infork]),
  pairing=dict(G_without_countermodel=[g for g in G if not any(rel(g, n) for n in Nn)], N_without_condition=[n for n in Nn if not any(rel(n, g) for g in G)]),
  worlds=dict(ledger_worlds=len(json.load(open(os.path.join(R, "x/rev/worlds.json")))["led"]), two_sided_worlds_for_cards=0, cards_side_models=Nn, note="x/ideas 的判据是双侧统计量，x/rev 的世界是单侧权；没有提升，G 卡在假世界上的读数全空"),
  tree=dict(nodes=len(tree), st=dict(st), open_without_pred=sum(1 for t in tree.values() if t["st"] == "o" and not t["pred"]), open=st["o"]),
  routes=dict(coverage=cov, tree_missing=[k for k, v in cov.items() if v["tree"] == 0], nowhere=[k for k, v in cov.items() if not any(v.values())]),
  upstream=(lambda u: dict(gaps=u["gaps"], tracks=len(u["tracks"]), sinks=u["sinks"], tracks_not_in_tree=u["not_in_tree"]))(json.load(open(os.path.join(R, "x/kg/gp/tracks.json")))) if os.path.exists(os.path.join(R, "x/kg/gp/tracks.json")) else None,
  findings=(lambda fr: dict(n=len(fr), cls=dict(collections.Counter(r["cls"] for r in fr)), without_tree_node=[r["id"] for r in fr if r["cls"] in ("new", "near", "dead") and not r["id"].startswith("gp:") and r.get("node") not in tree]))(J("x/kg/findings.jsonl")) if os.path.exists(os.path.join(R, "x/kg/findings.jsonl")) else None,
  necessary_side=dict(nodes=[i for i in coords if coords[i].get("cls") == "necessary-side"], note="无解侧另见 N 卡。N:CVoff 使用同一母体的碰撞预算，输入估计尚缺。"))
json.dump(out, open(os.path.join(R, "x/kg/holes.json"), "w"), ensure_ascii=False, indent=0)
print(json.dumps({k: (v if k != "routes" else {"tree_missing": v["tree_missing"], "nowhere": v["nowhere"]}) for k, v in out.items()}, ensure_ascii=False, indent=0))
