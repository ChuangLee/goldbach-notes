"""il v2: 直觉行语言的工具。规格 x/il/spec.json。
  python3 x/il/il.py check [files]   |  ids <file>  |  open [-k n]  |  score  |  clash  |  graph  |  boot [-k n]
  add <file.il> '<line>' 先验后写，打印行 id  |  deps 外部依赖汇总  |  holes 图谱缺口计数  |  far 需要更大规模才有影子的行  |  tools 工具（instrument）× 行
  不给文件时取 x/il/*.il 全部。"""
import re, sys, json, hashlib, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]; D = ROOT / "x" / "il"
G = set("?~>!x+#"); KEYS = {"by","N","src","ev","need","if","tol","why","was","smell","dep","scale","tool"}
OPS = [" <=> "," => "," -/> "," == "," :: "," @"," ~ "," ^ "," < "," > "," = "," : "," -> "," := "," ~> "," >> ","kill ","all ","some "]
EXT = r"(?:py|jsonl|json|md|bin|z|il|sh)"
def known():
    out = set()
    for p, k in [("x/ideas/index.jsonl","id"),("x/rev/tree.jsonl","id"),("x/kg/coords.jsonl","id")]:
        for line in (ROOT/p).read_text(encoding="utf-8").splitlines():
            if line.strip(): out.add(json.loads(line)[k])
    for f in (ROOT/'x'/'kg').glob('research*.md'): out |= set(re.findall(r'^## (X\d\d)', f.read_text(encoding='utf-8'), re.M))
    out |= {d.name for d in (ROOT/'x'/'rev'/'gen').iterdir() if re.fullmatch(r'[RV]\d+', d.name)}   # 轮次名 R12, V4
    return out
def norm(claim): return re.sub(r"\s+", " ", claim.strip())
def lid(claim): return hashlib.sha1(norm(claim).encode()).hexdigest()[:6]
def parse(line):
    g = line[0]; rest = line[1:]; bet = None
    if g in "?+" and rest[:1].isdigit(): bet = int(rest[0]); rest = rest[1:]
    parts = [s.strip() for s in re.split(r"\s*\|\s+(?=[a-zA-Z]+:)", rest)]; kv = {}
    for s in parts[1:]:
        k, _, v = s.partition(":"); kv[k.strip()] = v.strip()
    return dict(g=g, bet=bet, claim=norm(parts[0]), kv=kv, id=lid(parts[0]))
def files(args): return [pathlib.Path(a) for a in args] or sorted(D.glob("*.il"))
def lines(fs):
    for f in fs:
        for i, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
            if line.strip() and line[0] in G and line[0] != "#":
                r = parse(line); r.update(file=f.name, n=i); yield r
def check(f, kn, allids):
    errs = []; n = 0
    for i, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip(): continue
        n += 1
        if line[0] not in G: errs.append((i, "grade")); continue
        if line[0] == "#": continue
        r = parse(line); g, claim, kv = r["g"], r["claim"], r["kv"]
        if set(kv) - KEYS: errs.append((i, "key " + str(sorted(set(kv) - KEYS))))
        if g == "~" and "src" not in kv: errs.append((i, "~ needs src"))
        if g == ">" and not ({"why","src","dep"} & set(kv)): errs.append((i, "> needs why|src|dep"))
        if g == "x" and "by" not in kv: errs.append((i, "x needs by"))
        if g != "+" and not any(op in " " + claim + " " or claim.startswith(op.strip() + " ") for op in OPS): errs.append((i, "no operator"))
        cb = re.sub(r"[(\[][^()\[\]]*,[^()\[\]]*[)\]]", "", claim)   # 区间 (a,b] [a,b) 不计
        if cb.count("(") != cb.count(")") or cb.count("[") != cb.count("]"): errs.append((i, "brackets"))
        for src in re.findall(r"[\w./-]+\." + EXT + r"\b", kv.get("src", "")):
            if not (ROOT/src).exists(): errs.append((i, "missing " + src))
        for tok in re.findall(r"(?<![:\w])(?:[FGNRX]\d{2})(?![:\w])", claim):
            if tok not in kn: errs.append((i, "unknown " + tok))
        for w in kv.get("was", "").split():
            if not re.fullmatch(r"[0-9a-f]{6}", w) or w not in allids: errs.append((i, "was " + w))
    return n, errs
def settle(rows):
    by = {}; done = {}
    for r in rows: by.setdefault(r["id"], r)
    for r in rows:
        for w in re.findall(r"[0-9a-f]{6}", r["kv"].get("was", "")):
            if w in by and by[w] is not r: done[w] = r
    return by, done
def main(a):
    cmd = a[0] if a else "help"; k = int(a[a.index("-k") + 1]) if "-k" in a else 12
    fs = files([x for x in a[1:] if x.endswith(".il")]); rows = list(lines(sorted(D.glob("*.il")))); by, done = settle(rows)
    if cmd == "add":
        f = pathlib.Path(a[1]); line = a[2].strip(); tmp = D / ".add.tmp"; tmp.write_text(line + "\n", encoding="utf-8")
        n, e = check(tmp, known(), set(by)); tmp.unlink()
        if e: print(json.dumps({"rejected": [x[1] for x in e]}, ensure_ascii=False)); sys.exit(1)
        r = parse(line) if line[0] != "#" else None
        if r and r["id"] in by and by[r["id"]]["g"] == r["g"]: print(json.dumps({"dup": r["id"], "file": by[r["id"]]["file"]})); sys.exit(1)
        with open(f, "a", encoding="utf-8") as fh: fh.write(line + "\n")
        print(r["id"] if r else "#"); return
    if cmd == "check":
        json.loads((D / "spec.json").read_text(encoding="utf-8")); kn = known(); bad = 0
        for f in fs:
            n, e = check(f, kn, set(by)); bad += len(e); print(json.dumps({"file": f.name, "lines": n, "errors": e}, ensure_ascii=False))
        sys.exit(1 if bad else 0)
    if cmd == "ids":
        for r in lines(fs): print(r["id"], r["g"] + ("" if r["bet"] is None else str(r["bet"])), r["claim"][:90])
    elif cmd == "open":
        o = [r for r in rows if r["g"] in "?+" and r["id"] not in done and by[r["id"]] is r]; o.sort(key=lambda r: -(r["bet"] if r["bet"] is not None else 5))
        for r in o[:k]: print(r["id"], r["g"] + ("" if r["bet"] is None else str(r["bet"])), r["claim"], "|", r["file"])
    elif cmd == "score":
        tab = {}; tot = []
        for w, r in done.items():
            b = by[w]
            if b["g"] != "?" or b["bet"] is None or r["g"] not in "~>!x": continue
            hit = 0 if r["g"] == "x" else 1; tab.setdefault(b["bet"], []).append(hit); tot.append((b["bet"] / 10 + .05 - hit) ** 2)
        print(json.dumps({"settled": len(tot), "brier": round(sum(tot) / len(tot), 4) if tot else None, "by_bet": {str(b): [sum(v), len(v)] for b, v in sorted(tab.items())}}))
    elif cmd == "clash":
        core = lambda c: re.sub(r"\s*@\S+", "", c)
        pos = {}; out = []
        for r in rows:
            if r["g"] in ">!~" and " => " in r["claim"]: pos[core(r["claim"])] = r
        for r in rows:
            if r["g"] == "x" and core(r["claim"]) in pos: out.append([r["file"], r["n"], pos[core(r["claim"])]["file"], pos[core(r["claim"])]["n"], r["claim"]])
        print(json.dumps(out, ensure_ascii=False))
    elif cmd == "graph":
        nodes = {}; edges = []
        for r in rows:
            key = "il:" + r["id"]; nodes[key] = dict(g=r["g"], bet=r["bet"], claim=r["claim"], file=r["file"], n=r["n"])
            for t in set(re.findall(r"\$\w+", r["claim"])): edges.append([key, "uses", r["file"] + "." + t])
            for t in set(re.findall(r"\b(?:[FGNRXM]\d{2,3}|rev:\w+|law:\w+|world:[\w.-]+|bus:\d+)\b", r["claim"] + " " + r["kv"].get("by", ""))): edges.append([key, "about", t])
            for w in re.findall(r"[0-9a-f]{6}", r["kv"].get("was", "")): edges.append([key, "settles", "il:" + w])
        print(json.dumps({"nodes": nodes, "edges": edges}, ensure_ascii=False))
    elif cmd == "deps":
        dp = {}
        for r in rows:
            for d in re.split(r"\s*;\s*", r["kv"].get("dep", "")):
                if d: dp.setdefault(d, []).append(r["id"])
        print(json.dumps(dp, ensure_ascii=False, indent=0))
    elif cmd == "tools":
        ins = {}
        for l in (ROOT / "x/kg/instruments.jsonl").read_text(encoding="utf-8").splitlines():
            if l.strip(): r = json.loads(l); ins[r["id"]] = dict(r, lines=[])
        for r in rows:
            for t in r["kv"].get("tool", "").split():
                ins.setdefault(t, dict(id=t, verdict="unregistered", lines=[]))["lines"].append(r["id"])
        for t in sorted(ins.values(), key=lambda t: -len(t["lines"])): print(t["id"], t.get("verdict"), t.get("from", ""), len(t["lines"]), "|", t.get("does", "")[:70])
    elif cmd == "far":
        for r in rows:
            if "scale" in r["kv"] and r["id"] not in done: print(r["id"], r["g"] + ("" if r["bet"] is None else str(r["bet"])), r["kv"]["scale"], r["claim"][:80])
    elif cmd == "holes":
        hp = ROOT / "x" / "kg" / "holes.json"
        if hp.exists():
            h = json.loads(hp.read_text(encoding="utf-8")); o = [r for r in rows if r["g"] == "?" and r["id"] not in done and by[r["id"]] is r]
            print("# holes suff=%d unread=%d G-noN=%d N-noG=%d nofork=%d open-nopred=%d routes-missing=%d open-bets=%d far=%d" % (h["sufficient"]["n"], len(h["sufficient"]["unread_reading"]), len(h["pairing"]["G_without_countermodel"]), len(h["pairing"]["N_without_condition"]), len(h["sufficient"]["not_in_fork"]), h["tree"]["open_without_pred"], len(h["routes"]["tree_missing"]), len(o), sum(1 for r in o if "scale" in r["kv"])))
    elif cmd == "boot":
        st = D / "state.il"
        if st.exists(): print(st.read_text(encoding="utf-8").rstrip())
        main(["holes"]); print("# open bets"); main(["open", "-k", str(k)])
    else: print(__doc__)
if __name__ == "__main__": main(sys.argv[1:])
