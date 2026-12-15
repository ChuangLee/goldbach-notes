"""Snapshot one KG build, or read a saved snapshot and audit its source tree."""
import json, sqlite3, sys, subprocess
from pathlib import Path
from collections import Counter
base = "d2b148be735873997393a4d650165550d540667b"
def dump(name, x):
    Path(name).write_text(json.dumps(x, ensure_ascii=False, separators=(",",":"))+"\n")
def old(path):
    return subprocess.check_output(["git","show",base+":"+path]).decode()
def get(path):
    return json.loads(Path(path).read_text())
if "--capture" in sys.argv:
    assert subprocess.check_output(["git","rev-parse","HEAD"]).decode().strip() == base
    db = sqlite3.connect("file:../../x/kg/.cache/atlas.db?mode=ro", uri=True)
    idx = {k:list(db.execute("select id,title,path from node where kind=? order by id",(k,)))
           for k in ("proof","card","knowledge","world","survey","experiment","upstream-track")}
    entry = {k:get(k) for k in ("root","stats","review","laws","fused.json","idea")}
    entry["base"] = base
    entry["index"] = idx
    dump("entry.json",entry)
e=get("entry.json")
for k,rows in e["index"].items():
    assert len(rows)==e["stats"]["kinds"][k]
tree = {j["id"]:j for j in map(json.loads,old("x/rev/tree.jsonl").splitlines())}
cut = [j[1] for j in map(json.loads,old("x/rev/cuts.jsonl").splitlines()) if j[0]==36]
kg = [[x[2:] for x in c] for c in e["root"]["value"]]
tracks = json.loads(old("x/kg/gp/tracks.json"))
groups = {
    "固定和与解析点值":"HLp L0 HUA PAN NW",
    "筛法与符号":"W LIO GEN LED II17 HC17",
    "反例容量与覆盖":"CAP TWO CV16",
    "代数构造与剩余类":"CLS ZH",
    "短区间及跨尺度":"SH18 EV19 MK20 MN50",
    "反射与同址配对":"RF21 SC22",
}
branch = sorted(x[4:] for x in e["laws"]["branches"])
assert sorted(x for v in groups.values() for x in v.split()) == branch
def ancestry(x):
    return {x}.union(*(ancestry(y) for y in tree[x]["parents"]))
def inventory(c):
    freq = Counter(x for v in c for x in v)
    return dict(sets=len(c), occurrences=sum(freq.values()), ports=len(freq),
                freq=dict(sorted(freq.items())), clauses=c)
raw, closed = inventory(cut), inventory(kg)
ports=sorted(set(raw["freq"])|set(closed["freq"]))
assert (len(tree),len(ports),len(tracks["tracks"]))==(444,134,64)
obj={"base":base,"groups":groups,"cuts36":raw,"kg":closed,
     "delta":sorted(set(ports)-set(raw["freq"])),
     "branches":{k:dict(goal=tree[k]["stmt"],ports=[x for x in ports if k in ancestry(x)]) for k in branch},
     "statements":{x:[tree[x][i] for i in ("stmt","g","src")] for x in ports},
     "sources":{"tree":"x/rev/tree.jsonl","literature":"x/kg/literature.jsonl","upstream":tracks}}
dump("landscape.json", obj)
print(len(tree), [(x["sets"],x["occurrences"],x["ports"]) for x in (raw,closed)],obj["delta"])
