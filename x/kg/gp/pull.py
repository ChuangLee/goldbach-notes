"""[A] 上游协作库 CGandGameEngineLearner/goldbach-proofs 的 research/gaps.json -> 紧凑图。
RUN: python3 x/kg/gp/pull.py [本地 gaps.json]   不给路径则用 gh api 拉取（公开只读）。
出: x/kg/gp/tracks.json（轨道、feeds、角色计数、我方树里的引用数、终点距离）  x/kg/gp/gaps.jsonl（每缺口一行）"""
import json, sys, subprocess, pathlib, collections
D = pathlib.Path(__file__).resolve().parent; ROOT = D.parents[2]; REPO = "CGandGameEngineLearner/goldbach-proofs"
if len(sys.argv) > 1: raw = open(sys.argv[1], encoding="utf-8").read(); sha = "local"
else:
    raw = subprocess.run(["gh", "api", f"repos/{REPO}/contents/research/gaps.json", "-H", "Accept: application/vnd.github.raw"], capture_output=True, text=True, check=True).stdout
    sha = subprocess.run(["gh", "api", f"repos/{REPO}/commits/main", "--jq", ".sha"], capture_output=True, text=True).stdout.strip()
d = json.loads(raw); G = d["gaps"]; T = d["tracks"]; tree = (ROOT / "x/rev/tree.jsonl").read_text(encoding="utf-8")
by = collections.defaultdict(list)
for g in G: by[g.get("track")].append(g)
feeds = {t["id"]: t.get("feeds", []) for t in T}; sinks = [t for t, f in feeds.items() if not f]
def dist(t, seen=()):   # 到汇点的最短 feeds 步数
    if not feeds.get(t): return 0
    return 1 + min((dist(f, seen + (t,)) for f in feeds[t] if f not in seen), default=99)
tracks = []
for t in T:
    gs = by[t["id"]]; role = collections.Counter(g.get("role") for g in gs)
    tracks.append(dict(id=t["id"], feeds=t.get("feeds", []), title=t["title"].get("en", ""), n=len(gs), role=dict(role), closed=sum(1 for g in gs if g.get("claims_closed")),
                       challenge=sum(1 for g in gs if g.get("challenge_only")), refuted=sum(1 for g in gs if g.get("refutation")), cond=sum(1 for g in gs if g.get("assumptions")),
                       in_tree=tree.count("tracks/" + t["id"]) + tree.count(t["id"]), to_sink=dist(t["id"])))
json.dump(dict(repo=REPO, sha=sha, gaps=len(G), tracks=tracks, sinks=sinks, not_in_tree=[t["id"] for t in tracks if not t["in_tree"]]), open(D / "tracks.json", "w", encoding="utf-8"), ensure_ascii=False, indent=0)
with open(D / "gaps.jsonl", "w", encoding="utf-8") as f:
    for g in G:
        fl = "".join(c for c, k in (("c", "claims_closed"), ("h", "challenge_only"), ("r", "reductions"), ("x", "refutation"), ("a", "assumptions")) if g.get(k))
        f.write(json.dumps([g["id"], g.get("track"), g.get("role"), g.get("program"), g.get("depends_on", []), fl, g["plain_statement"].get("en", "")[:160]], ensure_ascii=False, separators=(",", ":")) + "\n")
print(json.dumps(dict(gaps=len(G), tracks=len(T), sinks=sinks, dep_edges=sum(len(g.get("depends_on", [])) for g in G), closed=sum(1 for g in G if g.get("claims_closed")), not_in_tree=len([t for t in tracks if not t["in_tree"]])), ensure_ascii=False))
