# x/rev/gen/R7/alg.py -- algebra of the kill matrices K (leaf x world, 1 = world holds leaf) of gen/R6/table.json.
#   per table: implication poset of rows (column inclusion), identical / complementary rows, GF(2) rank and row null space, minimal hitting sets (= cuts) recomputed from K alone,
#   lattice coordinates of every world (l = deepest L-pin held, h = set of odd pins held, parity bit), staircase law for product cuts.
#   out: alg.json (this dir) ; x/rev/laws.jsonl (laws valid in all tables, with the tables they hold in)
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R7/alg.py
import os, json, itertools
H = os.path.dirname(os.path.abspath(__file__)); REV = os.path.normpath(os.path.join(H, "..", ".."))
T = json.load(open(os.path.join(H, "..", "R6", "table.json")))["kill"]; out = {"tables": {}}
LP = ["T1P", "T1s", "T5q", "TSF", "HLmu"]; OP = ["ODDc", "W635", "CN3s"]; PB = ["OL4", "WZ3", "MLB"]
def gf2(rows):               # rows: list of ints (bitmasks) -> rank, null-space basis as index sets
    piv = {}; null = []
    for i, r in enumerate(rows):
        v = r; c = 1 << i
        for p, (pv, pc) in piv.items():
            if v >> p & 1: v ^= pv; c ^= pc
        if v: piv[v.bit_length() - 1] = (v, c)
        else: null.append([j for j in range(len(rows)) if c >> j & 1])
    return len(piv), null
def transversals(sets, universe):       # minimal hitting sets of a family of sets, by size
    res = []
    for k in range(1, len(universe) + 1):
        for F in itertools.combinations(universe, k):
            fs = set(F)
            if any(set(r) <= fs for r in res): continue
            if all(fs & s for s in sets): res.append(sorted(F))
    return res
for key, K in T["K"].items():
    names = K["rows"]; M = K["K"]; nw = len(K["cols"]); row = {n: tuple(r) for n, r in zip(names, M)}; ones = tuple([1] * nw); zero = tuple([0] * nw)
    cls = {}
    for n in names: cls.setdefault(row[n], []).append(n)
    ident = [v for v in cls.values() if len(v) > 1]
    compl = sorted({tuple(sorted((a, b))) for a in names for b in names if a < b and all(x + y == 1 for x, y in zip(row[a], row[b]))})
    impl = sorted((a, b) for a in names for b in names if a != b and row[a] != row[b] and row[a] != zero and all(x <= y for x, y in zip(row[a], row[b])))   # every world holding a holds b
    hasse = [(a, b) for a, b in impl if not any((a, c) in impl and (c, b) in impl for c in names)]
    bits = [int("".join(map(str, row[n])), 2) for n in names] + [int("1" * nw, 2)]
    rk, null = gf2(bits); lab = names + ["1"]
    breaks = [set(n for n in names if row[n][j] == 0) for j in range(nw)]
    cuts = transversals(breaks, names); enum = sorted(T["enum"][key]["minimal_dead"], key=lambda z: (len(z), z))
    W = []
    for j in range(nw):
        hold = [n for n in names if row[n][j]]; l = max([0] + [1 + LP.index(n) for n in hold if n in LP[:3]]) if not any(n in hold for n in LP[3:]) else 4
        W.append(dict(id=K["cols"][j], l=l, lpins=[n for n in LP if n in hold], odd=[n for n in OP if n in hold], parity="".join("1" if n in hold else "0" for n in PB)))
    # staircase: for an L-pin a and odd pin b, {a,b} dead iff no world holds both
    stair = {a: {b: int(not any(row[a][j] and row[b][j] for j in range(nw))) for b in OP} for a in LP}
    coord = sorted({(w["l"], tuple(w["odd"]), w["parity"]) for w in W})
    out["tables"][key] = dict(worlds=nw, rows=len(names), distinct_rows=len(cls), zero_rows=cls.get(zero, []), one_rows=cls.get(ones, []), identical=ident, complements=[list(c) for c in compl], hasse=hasse,
                              gf2_rank=rk, gf2_relations=[[lab[i] for i in r] for r in null], cuts_from_K=cuts, cuts_match_enum=(sorted(cuts, key=lambda z: (len(z), z)) == enum), staircase_dead=stair,
                              coords=[dict(l=c[0], odd=list(c[1]), parity=c[2]) for c in coord], world_coords=W,
                              parity_states=sorted({w["parity"] for w in W}), l_values=sorted({w["l"] for w in W}))
keys = list(out["tables"]); laws = []
def add(i, kind, body, holds): laws.append(dict(id=i, kind=kind, law=body, tables=holds, g="n"))
allid = {}; 
for k in keys:
    for grp in out["tables"][k]["identical"]:
        for a, b in itertools.combinations(sorted(grp), 2): allid.setdefault((a, b), []).append(k)
for (a, b), ks in sorted(allid.items()): add("K7i:%s=%s" % (a, b), "identical rows", "%s and %s are held by the same worlds" % (a, b), ks)
allc = {}
for k in keys:
    for a, b in out["tables"][k]["complements"]: allc.setdefault((a, b), []).append(k)
for (a, b), ks in sorted(allc.items()): add("K7c:%s^%s" % (a, b), "complement", "every world holds exactly one of %s, %s" % (a, b), ks)
allh = {}
for k in keys:
    for a, b in out["tables"][k]["hasse"]: allh.setdefault((a, b), []).append(k)
for (a, b), ks in sorted(allh.items()):
    if len(ks) == len(keys): add("K7h:%s<%s" % (a, b), "implication", "every world holding %s holds %s (cover relation)" % (a, b), ks)
st = {}
for k in keys:
    for a, d in out["tables"][k]["staircase_dead"].items():
        for b, v in d.items():
            if v: st.setdefault((a, b), []).append(k)
add("K7s", "staircase", {"dead pairs (L-pin, odd pin) by table": {"%s,%s" % ab: ks for ab, ks in sorted(st.items())},
                         "form": "{L_i, O_j} dead iff depth(L_i) >= height(O_j); depth T1P<T1s<T5q<TSF=HLmu; height ODDc<=W635<CN3s"}, keys)
add("K7p", "parity factor", {"states (OL4,WZ3,MLB) by table": {k: out["tables"][k]["parity_states"] for k in keys}, "form": "eps<=.1: OL4 xor WZ3, MLB=1 (one bit); eps=.3: all states except 111 (the ledger identity at u=4) -> two bits minus one point"}, keys)
add("K7r", "rank", {k: dict(rows=out["tables"][k]["rows"], distinct=out["tables"][k]["distinct_rows"], gf2_rank=out["tables"][k]["gf2_rank"], worlds=out["tables"][k]["worlds"], relations=out["tables"][k]["gf2_relations"]) for k in keys}, keys)
out["laws"] = len(laws)
P = os.path.join(H, "alg.json"); assert os.path.dirname(os.path.realpath(P)) == os.path.realpath(H); json.dump(out, open(P, "w"), indent=0)
LW = os.path.join(REV, "laws.jsonl"); assert os.path.realpath(LW).startswith(os.path.realpath(REV))
old = [json.loads(l) for l in open(LW)] if os.path.exists(LW) else []; old = [l for l in old if not str(l.get("id", "")).startswith("K7")]
open(LW, "w").write("".join(json.dumps(l, ensure_ascii=False) + "\n" for l in old + laws))
for k in keys:
    t = out["tables"][k]; print(k, "worlds", t["worlds"], "distinct rows", t["distinct_rows"], "rank", t["gf2_rank"], "match", t["cuts_match_enum"]); print("  ident", t["identical"], "compl", t["complements"]); print("  hasse", t["hasse"]); print("  rel", t["gf2_relations"]); print("  cuts", t["cuts_from_K"]); print("  coords", [(c["l"], c["odd"], c["parity"]) for c in t["coords"]]); print("  stair", t["staircase_dead"])
print(len(laws), "laws")
