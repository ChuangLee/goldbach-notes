"""il: 直觉行语言的检查器。python3 x/il/il.py check <file.il>...  |  python3 x/il/il.py stat <file.il> <prose.md>"""
import re, sys, json, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]
G = set("?~>!x+#"); KEYS = {"by","N","src","ev","need","if","tol","why"}
OPS = [" <=> "," => "," -/> "," == "," :: "," @"," ~ "," ^ "," < "," > "," = "," : "," -> ","kill "]
def ids():
    out = set()
    for p, k in [("x/ideas/index.jsonl","id"),("x/rev/tree.jsonl","id"),("x/kg/coords.jsonl","id")]:
        for line in (ROOT/p).read_text(encoding="utf-8").splitlines():
            if line.strip(): out.add(json.loads(line)[k])
    return out
def parse(line):
    g = line[0]; rest = line[1:]; bet = None
    if rest[:1].isdigit(): bet = int(rest[0]); rest = rest[1:]
    parts = [s.strip() for s in rest.split(" | ")]; kv = {}
    for s in parts[1:]:
        k, _, v = s.partition(":"); kv[k.strip()] = v.strip()
    return g, bet, parts[0], kv
def check(path):
    known = ids(); local = set(); errs = []; n = 0
    for i, line in enumerate(pathlib.Path(path).read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip(): continue
        n += 1
        if line[0] not in G: errs.append((i, "grade")); continue
        g, bet, claim, kv = parse(line)
        if g == "#": continue
        if bet is not None and g not in "?+": errs.append((i, "bet only on ? +"))
        if set(kv) - KEYS: errs.append((i, "key " + str(set(kv) - KEYS)))
        if g == "~" and "src" not in kv: errs.append((i, "~ needs src"))
        if g == ">" and not ({"why","src"} & set(kv)): errs.append((i, "> needs why|src"))
        if g == "x" and "by" not in kv: errs.append((i, "x needs by"))
        if g not in "#+" and not any(op in " " + claim + " " or claim.startswith(op) for op in OPS): errs.append((i, "no operator"))
        local |= set(re.findall(r"\$\w+", claim))
        for src in re.findall(r"[\w./-]+\.(?:py|jsonl|json|md|bin)", kv.get("src", "")):
            if not (ROOT/src).exists(): errs.append((i, "missing " + src))
        for tok in re.findall(r"\b(?:[FGNRX]\d{2})\b", claim):
            if tok not in known: errs.append((i, "unknown " + tok))
    return n, errs
if __name__ == "__main__":
    if sys.argv[1] == "check":
        bad = 0
        for f in sys.argv[2:]:
            n, e = check(f); bad += len(e); print(json.dumps({"file": f, "lines": n, "errors": e}, ensure_ascii=False))
        sys.exit(1 if bad else 0)
    if sys.argv[1] == "stat":
        a = pathlib.Path(sys.argv[2]).read_bytes(); b = pathlib.Path(sys.argv[3]).read_bytes()
        print(json.dumps({"il_bytes": len(a), "prose_bytes": len(b), "ratio": round(len(b) / len(a), 2)}))
