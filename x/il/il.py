"""il v3: 直觉行语言的工具。规格 x/il/spec.json。
  python3 x/il/il.py check [files]   |  ids <file>  |  open [-k n]  |  score  |  clash  |  graph  |  boot [-k n]
  judge <轮次> 复算预判并比对已登记裁决  |  due [-k n] 该结算的下注  |  replay [files] 重放 expect 裁决  |  focus <任务名或关键词...> [-k n] 交接  |  score --explicit 只计明确裁决  |  add <file.il> '<line>' 先验后写，打印行 id
  grow ring K [--floor T] [--lift] [--detail] 构造双侧见证  |  fork <id> 追踪去向  |  deps  |  holes  |  far  |  tools
  talk [id] 跨文件的对谈，回复本身不改变裁决。不给文件时取 x/il/*.il 全部。"""
import re, sys, json, hashlib, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]; D = ROOT / "x" / "il"
G = set("?~>!x+#"); KEYS = {"by","N","src","ev","need","if","tol","why","was","smell","dep","scale","tool","via","outcome","re","verdict","settle","expect","fact"}
OPS = [" <=> "," => "," -/> "," == "," :: "," @"," ~ "," ^ "," < "," > "," = "," : "," -> "," := "," ~> "," >> ","kill ","all ","some "]
EXT = r"(?:py|jsonl|json|md|bin|z|il|sh)"
def known():
    out = set()
    for p, k in [("x/ideas/index.jsonl","id"),("x/rev/tree.jsonl","id"),("x/kg/coords.jsonl","id")]:
        for line in (ROOT/p).read_text(encoding="utf-8").splitlines():
            if line.strip(): out.add(json.loads(line)[k])
    for f in (ROOT/'x'/'kg').glob('research*.md'): out |= set(re.findall(r'^## (X\d\d)', f.read_text(encoding='utf-8'), re.M))
    out |= {d.name for d in (ROOT/'x'/'rev'/'gen').iterdir() if re.fullmatch(r'[RV]\d+', d.name)}   # 轮次名 R12, V4
    for p in (ROOT/'x/kg/surveys').glob('*.json'):
        sheet = json.loads(p.read_text(encoding='utf-8'))
        out.update('fact:'+sheet['id']+'.'+f['id'] for f in sheet['facts'])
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
def check(f, kn, allids, candidate=None):
    errs = []; n = 0
    source = f.read_text(encoding="utf-8") if candidate is None else candidate
    for i, line in enumerate(source.splitlines(), 1):
        if not line.strip(): continue
        n += 1
        if line[0] not in G: errs.append((i, "grade")); continue
        if line[0] == "#": continue
        r = parse(line); g, claim, kv = r["g"], r["claim"], r["kv"]
        if set(kv) - KEYS: errs.append((i, "key " + str(sorted(set(kv) - KEYS))))
        if g == "~" and "src" not in kv: errs.append((i, "~ needs src"))
        if g == ">" and not ({"why","src","dep"} & set(kv)): errs.append((i, "> needs why|src|dep"))
        if g == "x" and "by" not in kv: errs.append((i, "x needs by"))
        if g != "+" and not any(op in " " + claim + " " or claim.startswith(op.strip() + " ") for op in OPS): errs.append((i, "no operator, use one of" + "".join(OPS)))
        cb = re.sub(r"[(\[][^()\[\]]*,[^()\[\]]*[)\]]", "", claim)   # 区间 (a,b] [a,b) 不计
        if cb.count("(") != cb.count(")") or cb.count("[") != cb.count("]"): errs.append((i, "brackets"))
        for src in re.findall(r"[\w./-]+\." + EXT + r"\b", kv.get("src", "")):
            if not (ROOT/src).exists(): errs.append((i, "missing " + src))
        for tok in re.findall(r"(?<![:\w])(?:[FGNRX]\d{2})(?![:\w])", claim):
            if tok not in kn: errs.append((i, "unknown " + tok))
        if "fact" in kv:
            refs = kv["fact"].split()
            if not refs: errs.append((i, "empty fact reference"))
            for name in refs:
                if "fact:"+name not in kn: errs.append((i, "unknown fact:"+name))
        for field in ("was", "via"):
            for w in kv.get(field, "").split():
                if not re.fullmatch(r"[0-9a-f]{6}", w) or w not in allids: errs.append((i, field + " " + w))
        if "re" in kv or "verdict" in kv:
            target = kv.get("re", "")
            if target not in allids or target == r["id"]:
                errs.append((i, "re needs one other claim id"))
            if kv.get("verdict") not in ("agree", "contest", "refine") or kv.get("by") not in ("A", "B"):
                errs.append((i, "reply needs verdict:agree|contest|refine and by:A|B"))
        if "outcome" in kv:
            target = kv.get("was", "").split()
            if (kv["outcome"] not in ("hit", "miss", "mixed", "skip") or g not in "~>!x"
                or len(target) != 1 or allids.get(target[0], {}).get("g") != "?"):
                errs.append((i, "outcome needs one prediction and hit|miss|mixed|skip"))
        if "expect" in kv:
            import expect
            try: expect.validate(kv["expect"],kv.get("outcome"))
            except ValueError as e: errs.append((i,str(e)))
    return n, errs
def settle(rows):
    by = {}; done = {}
    for r in rows:
        prev = by.setdefault(r["id"], r)
        if r["g"] in "?+" and prev["g"] not in "?+":
            by[r["id"]] = r  # the result file can sort before the prediction
    for r in rows:
        for w in re.findall(r"[0-9a-f]{6}", r["kv"].get("was", "")):
            if w in by and by[w] is not r and r["g"] in "~>!x": done[w] = r
    return by, done

def due(rows):
    by, done = settle(rows)
    o = {r["id"]: r for r in rows if r["g"] == "?" and r["bet"] is not None and r["id"] not in done and by[r["id"]] is r}
    rep_ = {}
    for r in rows:
        t = r["kv"].get("re")
        if t in o: rep_.setdefault(t, []).append(r["kv"].get("verdict"))
        for w in r["kv"].get("via", "").split():
            if w in o and r["g"] in "x>!~": rep_.setdefault(w, []).append("via:" + r["g"])
    out = sorted(rep_, key=lambda w: (-sum(v == "contest" or v == "via:x" for v in rep_[w]), -len(rep_[w])))
    return o, rep_, out

def graph(rows):
    """Keep claim ids as anchors, with a separate occurrence for each later judgment."""
    by, _ = settle(rows)
    nodes, edges, definitions = {}, [], {}
    for r in rows:
        key = "il:" + r["id"]
        if by[r["id"]] is not r:
            key += "@%s:%d" % (r["file"], r["n"])
        nodes[key] = r
        definition = re.match(r"^(\$\w+)\s*:?=(?!=|>)", r["claim"])
        if definition:
            definitions.setdefault(r["file"] + "." + definition[1], key)
        for owner, var in sorted(set(re.findall(r"(?:([\w-]+)\.)?(\$\w+)", r["claim"]))):
            edges.append([key, "uses", (owner + ".il" if owner else r["file"]) + "." + var])
        text = r["claim"] + " " + r["kv"].get("by", "")
        for t in sorted(set(re.findall(r"\b(?:[FGNRXM]\d{2,3}|rev:\w+|law:\w+|world:[\w.-]+|bus:\d+)\b", text))):
            edges.append([key, "about", t])
        for field, rel, prefix in (("was","settles","il:"), ("via","inspired_by","il:"),
                                   ("re","replies_to","il:"), ("ev","about","bus:"), ("tool","uses","tool:"),
                                   ("fact","cites","fact:")):
            for value in r["kv"].get(field, "").split():
                if key != prefix + value:
                    edges.append([key, rel, prefix + value])
    edges.extend([[src, "defined_by", definitions[dst]] for src, rel, dst in edges
                  if rel == "uses" and dst in definitions and src != definitions[dst]])
    return {"nodes": nodes, "edges": edges}

def talk(rows, anchor=None):
    """Return a claim-level conversation, including all occurrences of a claim."""
    adj = {}
    for r in rows:
        other = r["kv"].get("re")
        if other:
            adj.setdefault(r["id"], set()).add(other)
            adj.setdefault(other, set()).add(r["id"])
    if anchor is None:
        seen = set(adj)
    else:
        if anchor not in {r["id"] for r in rows}:
            raise ValueError("unknown claim " + anchor)
        pending,seen = [anchor],{anchor}
        while pending:
            for other in adj.get(pending.pop(), ()):
                if other not in seen:
                    pending.append(other)
                    seen.add(other)
    return [r for r in rows if r["id"] in seen]


def boot_view(header, archive, live, limit=5999):
    """Keep live rows ahead of archival context when the default view fills."""
    full = header + archive + live
    if limit is None or len(full.encode('utf-8')) <= limit:
        return full
    hint = "# full view: python3 x/il/il.py boot -k 12\n"
    left = limit - len((header + hint).encode('utf-8'))
    if left < 0:
        raise ValueError("boot budget smaller than header")
    current = live.splitlines(keepends=True)
    history = archive.splitlines(keepends=True)
    rows = history + current
    # Reserve the section headings before individual bets. Never split an IL row.
    keep = set()
    def priority(i):
        if i < len(history):
            return 2
        return 0 if rows[i].startswith('#') else 1
    for i in sorted(range(len(rows)), key=priority):
        size = len(rows[i].encode('utf-8'))
        if size <= left:
            left -= size
            keep.add(i)
    return header + hint + ''.join(line for i,line in enumerate(rows) if i in keep)


def main(a):
    if a[:1] == ["grow"]:
        from cover import grow
        print(json.dumps(grow(a[1:]), ensure_ascii=False, separators=(",",":")))
        return
    cmd = a[0] if a else "help"; k = int(a[a.index("-k") + 1]) if "-k" in a else 12
    fs = files([x for x in a[1:] if x.endswith(".il")]); rows = list(lines(sorted(D.glob("*.il")))); by, done = settle(rows)
    if cmd == "judge":
        import judge
        if len(a)!=2: sys.exit("il.py judge <round>")
        try: print(json.dumps(judge.audit(ROOT,a[1],rows),ensure_ascii=False))
        except (ValueError,KeyError,TypeError,OSError) as exc: sys.exit(str(exc))
        return
    if cmd == "add":
        f = pathlib.Path(a[1]); line = a[2].strip()
        n, e = check(f, known(), by, candidate=line)
        if n != 1: e.append((0, "add needs a single line"))
        if re.match(r"\?\d", line) and "settle" not in parse(line)["kv"]:
            e.append((0, "a new bet needs settle:<what observation decides it>; close it later with a line carrying was:<id> | outcome:hit|miss|mixed|skip"))
        if e: print(json.dumps({"rejected": [x[1] for x in e]}, ensure_ascii=False)); sys.exit(1)
        r = parse(line) if line[0] != "#" else None
        duplicate = next((v for v in rows if r and v["id"] == r["id"] and
                          (v["g"] == r["g"] or v["claim"] != r["claim"])), None)
        if duplicate:
            print(json.dumps({"dup":r["id"], "file":duplicate["file"]})); sys.exit(1)
        with open(f, "a", encoding="utf-8") as fh: fh.write(line + "\n")
        print(r["id"] if r else "#"); return
    if cmd == "check":
        json.loads((D / "spec.json").read_text(encoding="utf-8")); kn = known(); bad = 0
        for f in fs:
            n, e = check(f, kn, by); bad += len(e); print(json.dumps({"file": f.name, "lines": n, "errors": e}, ensure_ascii=False))
        sys.exit(1 if bad else 0)
    if cmd == "replay":
        import expect
        count = 0
        for r in lines(fs):
            if "expect" not in r["kv"]: continue
            try: print(json.dumps(expect.replay(r),ensure_ascii=False))
            except (KeyError,ValueError,OSError,ZeroDivisionError) as e:
                sys.exit(f"{r['file']}:{r['n']} {e}")
            count += 1
        if not count: sys.exit("no executable settlements selected")
    elif cmd == "ids":
        for r in lines(fs): print(r["id"], r["g"] + ("" if r["bet"] is None else str(r["bet"])), r["claim"][:90])
    elif cmd == "open":
        o = [r for r in rows if r["g"] in "?+" and r["id"] not in done and by[r["id"]] is r]; o.sort(key=lambda r: -(r["bet"] if r["bet"] is not None else 5))
        for r in o[:k]: print(r["id"], r["g"] + ("" if r["bet"] is None else str(r["bet"])), r["claim"], "|", r["file"])
    elif cmd == "score":
        tab = {}; tot = []; excluded = {}; explicit = "--explicit" in a
        for w, r in done.items():
            b = by[w]
            if b["g"] != "?" or b["bet"] is None or r["g"] not in "~>!x": continue
            verdict = r["kv"].get("outcome")
            if explicit:
                results = [v for v in rows if w in v["kv"].get("was","").split() and v["g"] in "~>!x"]
                if len(results) != 1 or verdict not in ("hit", "miss"):
                    excluded[w] = "multiple" if len(results) != 1 else verdict or "unlabeled"
                    continue
            hit = int(verdict == "hit") if explicit else int(r["g"] != "x")
            tab.setdefault(b["bet"], []).append(hit); tot.append((b["bet"] / 10 + .05 - hit) ** 2)
        print(json.dumps({"mode":"explicit" if explicit else "grade-proxy", "excluded":excluded, "settled": len(tot), "brier": round(sum(tot) / len(tot), 4) if tot else None, "by_bet": {str(b): [sum(v), len(v)] for b, v in sorted(tab.items())}}))
    elif cmd == "clash":
        core = lambda c: re.sub(r"\s*@\S+", "", c)
        pos = {}; out = []
        for r in rows:
            if r["g"] in ">!~" and " => " in r["claim"]: pos[core(r["claim"])] = r
        for r in rows:
            if r["g"] == "x" and core(r["claim"]) in pos: out.append([r["file"], r["n"], pos[core(r["claim"])]["file"], pos[core(r["claim"])]["n"], r["claim"]])
        print(json.dumps(out, ensure_ascii=False))
    elif cmd == "talk":
        try:
            for r in talk(rows, a[1] if len(a)>1 else None):
                print(json.dumps(r,ensure_ascii=False,separators=(",",":")))
        except ValueError as err:
            sys.exit(str(err))
    elif cmd == "graph":
        print(json.dumps(graph(rows), ensure_ascii=False))
    elif cmd == "fork":
        from focus import fork
        if len(a) != 2: raise SystemExit("fork <id>")
        try: result = fork(graph(rows), a[1])
        except ValueError as e: raise SystemExit(str(e))
        print(json.dumps(result, ensure_ascii=False, separators=(",",":")))
    elif cmd == "focus":
        from focus import focus
        terms = a[1:a.index("-k")] if "-k" in a else a[1:]
        if not terms: raise SystemExit("focus <project | terms...> [-k n]")
        print(json.dumps(focus(graph(rows), terms, ROOT, k if "-k" in a else 5), ensure_ascii=False, separators=(",",":")))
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
    elif cmd == "due":
        # 未结算的下注里，已有回复或已被同一判断的后续行触及的，按回复立场列出。开工先清这张表。
        o, rep_, out = due(rows)
        print("# bets open=%d settled=%d due=%d (due = open with a reply or a later line through via)" % (len(o), sum(1 for w in done if by[w]["g"] == "?" and by[w]["bet"] is not None), len(out)))
        for w in out[:k]:
            r = o[w]; print(w, "?%d" % r["bet"], ",".join(rep_[w]), "|", r["claim"][:110], "|", r["file"], "| settle:" + r["kv"].get("settle", "-"))
    elif cmd == "holes":
        hp = ROOT / "x" / "kg" / "holes.json"
        if hp.exists():
            h = json.loads(hp.read_text(encoding="utf-8")); o = [r for r in rows if r["g"] == "?" and r["id"] not in done and by[r["id"]] is r]
            print("# holes suff=%d unread=%d G-noN=%d N-noG=%d nofork=%d open-nopred=%d routes-missing=%d open-bets=%d far=%d" % (h["sufficient"]["n"], len(h["sufficient"]["unread_reading"]), len(h["pairing"]["G_without_countermodel"]), len(h["pairing"]["N_without_condition"]), len(h["sufficient"]["not_in_fork"]), h["tree"]["open_without_pred"], len(h["routes"]["tree_missing"]), len(o), sum(1 for r in o if "scale" in r["kv"])))
    elif cmd == "boot":
        from contextlib import redirect_stdout
        from io import StringIO
        st = D / "state.il"
        selected = json.loads((ROOT/'x/rev/final.json').read_text(encoding='utf-8'))
        cuts = [json.loads(s)[0] for s in (ROOT/'x/rev/cuts.jsonl').read_text().splitlines() if s.strip()]
        header = "# live R%d cuts=%d | state.il selection R%d cuts=%d | python3 x/kg pulse\n" % (
            max(cuts), cuts.count(max(cuts)), selected["round"], len(selected["cuts"]))
        archive = st.read_text(encoding="utf-8").rstrip()+"\n" if st.exists() else ""
        with redirect_stdout(StringIO()) as live:
            main(["holes"]); main(["due", "-k", "6"]); print("# open bets"); main(["open", "-k", str(k)])
        sys.stdout.write(boot_view(header, archive, live.getvalue(), None if "-k" in a else 5999))
    else: print(__doc__)
if __name__ == "__main__": main(sys.argv[1:])
