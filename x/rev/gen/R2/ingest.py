# x/rev/gen/R2/ingest.py -- upstream goldbach-proofs gaps.json + arXiv:2306.17769 sec.4 table -> tree nodes (schema V1.2)
# RUN: python3 -I x/rev/gen/R2/ingest.py <gaps.json> <git-tree-listing.txt>    (external files are data only; < 100 MB)
#   gaps.json: research/gaps.json @ b4cb6fc ; listing: lines "<path> blob" of the same commit (file exists <=> proof module on main)
# OUT: gp.jsonl (1406 rows [id,track,role,file,tclosed,deps,mentions,h]) ; nodes.jsonl (grafted nodes, extra field c=cost, e=edge grade)
import json, sys, re, hashlib, collections, os
D = os.path.dirname(os.path.abspath(__file__)); g = json.load(open(sys.argv[1])); G = g["gaps"]; by = {x["id"]: x for x in G}
tree = set(l.rsplit(" ", 1)[0] for l in open(sys.argv[2]) if l.endswith(" blob\n"))
sh = lambda i: i[11:] if i.startswith("L-goldbach-") else i
def ment(x):
    s = x["plain_statement"]["en"] + " " + x["brief"]["en"]
    return sorted({i.rstrip("-") for i in re.findall(r"L-goldbach-[a-z0-9-]+", s)} & set(by) - {x["id"]})
dep = {x["id"]: list(x.get("depends_on") or []) for x in G}; fe = {x["id"]: x["file"] in tree for x in G}
tc = {}
def tclosed(i, st=()):
    if i in tc: return tc[i]
    if i in st: return True
    tc[i] = fe[i] and all(tclosed(d, st + (i,)) for d in dep[i]); return tc[i]
with open(D + "/gp.jsonl", "w") as f:
    for x in G:
        f.write(json.dumps([sh(x["id"]), x.get("track"), x.get("role"), int(fe[x["id"]]), int(tclosed(x["id"])), [sh(d) for d in dep[x["id"]]],
                            [sh(d) for d in ment(x)], hashlib.sha1(x["statement"].encode()).hexdigest()[:12]]) + "\n")
GP = "gp@b4cb6fc:"; out = []
def node(i, kind, parents, stmt, st, g_="p", pred=None, src="", c=0, e="p"):
    out.append(dict(id=i, kind=kind, parents=parents, stmt=stmt, pred=pred, src=src, st=st, worlds=[None] * 8, g=g_, c=c, e=e))
def up(tid, uid, parents, kind="L", c=6, e="p", pred=None, st=None):
    x = by["L-goldbach-" + uid]; s = "k" if tclosed(x["id"]) else ("c" if fe[x["id"]] else "o")
    node(tid, kind, parents, x["plain_statement"]["en"][:260], st or s, "p" if s == "k" else "i", pred, GP + uid + ("; uses " + ",".join(sh(d) for d in dep[x["id"]]) if dep[x["id"]] else ""), c if s == "o" else 0, e)
# --- bridges proved upstream: anchor becomes A over the named children (anchor rows themselves are re-kinded in build.py RK table)
for a, b in sorted({(a, b) for a, b, t in re.findall(r"frontier-type2-b(\d)-b(\d)(-parity)?(?= |$)", " ".join(by)) }):
    u = "frontier-type2-b%s-b%s" % (a, b) + ("-parity" if a + b == "33" else "")
    up("T2c%s%s" % (a, b), u, ["T2M"], c=5 if a + b != "33" else 8)
up("T2e", "frontier-vaughan-type1-elimination", ["T2M"])
up("M34a", "frontier-antispike-shift-transfer", ["M34"], c=8); up("M34b", "frontier-deep-three-quarters-saving", ["M34"])
up("SNa", "frontier-spatial-macro-sinc-tail", ["SINC"]); up("SNb", "frontier-spatial-lowmod-model-match", ["SINC"]); up("SNc", "frontier-spatial-diag-series-margin", ["SINC"], c=8)
up("BV35", "frontier-bv-three-fifths-level", ["MIN"], c=9, e="i", st="n")
# --- rough-fifth parity track
for t, u, c in (("RC3a", "blue-rough-fifth-early-switch", 3), ("RC3b", "blue-rough-fifth-balanced-product-switch", 3), ("RC3c", "blue-rough-fifth-skew-product-switch", 3), ("RC3d", "blue-rough-fifth-small-product-switch", 3)):
    up(t, u, ["RC3"], c=c, e="i")
up("RLs", "rough-mobius-least-factor-strip", ["LSV"], c=5, e="i", st="n"); up("RL6", "rough-mobius-sixth-prefix", ["LSV"], c=5, e="i", st="n")
up("RLdm", "blue-dyadic-rough-damped-margin", ["RL"], c=6, e="i", st="n")
up("MGC", "moebius-goldbach-complement", ["LSV"]); up("MGCp", "blue-moebius-reflected-prefixes", ["LSV"]); up("MGCm", "liouville-reflected-moments", ["LSV"])
up("GCH2", "chowla-reflected-type-ii-bilinear", ["GCH"], c=7)
# --- Li-Liu
up("LLCg", "blue-spectral-dyadic-gram", ["LLC"], c=6, e="i", st="n"); up("LLCp", "blue-spectral-c-short-perron-cutoff", ["LLC"], e="i")
# --- arXiv:2306.17769 sec.4 (Thm 4.1-4.9), hand-keyed table = data
SV = "arXiv:2306.17769v2:"
node("MB41", "L", ["MIN"], "GRH, P=N^eps: int_{m(N)} S(x)^2 e(-Nx) dx = o(N/log^2 N) at each large even N", "o", "p", None, SV + "Thm4.1 (Mozzochi-Balasubramanian 1978)", 8)
node("BM44", "L", ["MIN"], "P=exp(c sqrt(log N)): int_{m(N)} S(x)^2 e(-Nx) dx = o(N P^(-1/32)/log^2 N)", "o", "p", None, SV + "Thm4.4 (Balasubramanian-Mozzochi 1983); Thm4.3 = same with no-Siegel-zero, covered by GRH", 9)
node("HUA", "O", ["R0"], "Phi(N) = sum_{d|(H,N)} sum_{a,b|H/d, a,b<=N/d, (a,b)=1} mu(a)mu(b)(1/2-{b* N/(ad)}) = o(C_N N/log^2 N), H=prod_{p<=sqrt N} p", "o", "p", None, SV + "Thm4.5 (Hua 1989)", 0)
node("HUAd", "L", ["HUA"], "Phi(N)=o(C_N N/log^2 N) directly", "o", "i", None, SV + "Thm4.5", 8)
node("NA46", "L", ["HUA"], "Phi'(N) = sum mu(a)mu(b)/a^2 sum_{r,l} r e((N/d-br)l/a) = o(C_N N/log^2 N)  (congruence b*b=1 removed)", "o", "p", None, SV + "Thm4.6 (Na 1986)", 8)
node("PAN", "O", ["R0", "HLp"], "triple sum sum_{n<N} (sum_{d1|n,d1>Q} mu(d1)log d1)(sum_{d2|N-n,(d2,N)=1,d2>Q} mu(d2)log d2) < 2 C_N N, Q=N^(1/2)/log^20 N", "o", "p", None, SV + "Thm4.7 (Pan 1982)", 0)
node("PANd", "L", ["PAN"], "Pan triple sum bounded directly (one-sided)", "o", "i", None, SV + "Thm4.7", 8)
node("ZH", "A", ["R0"], "Zhang: isolated complement & least prime in AP", "c", "p", None, SV + "Thm4.9 (Zhang 2010)", 0)
node("ZHa", "L", ["ZH"], "A n>5 E r: (p_r,n)=1 and 2n-p_r coprime to every other 2n-p_j, p_j odd primes < n", "o", "p", "zhang", SV + "Thm4.9", 7)
node("ZHb", "L", ["ZH"], "p(k) < k^1.5 for all large k (least prime in progressions; GRH gives k^(2+eps))", "o", "p", None, SV + "Thm4.9; Chowla1934", 8)
with open(D + "/nodes.jsonl", "w") as f:
    for n in out: f.write(json.dumps(n, ensure_ascii=False) + "\n")
# --- upstream graph statistics
ch = collections.defaultdict(list)
for i, ds in dep.items():
    for d in ds: ch[i].append(d)
import functools
@functools.lru_cache(None)
def depth(i): return 1 + max([depth(c) for c in ch[i]], default=0)
op = [x for x in G if not fe[x["id"]]]
stat = dict(gaps=len(G), file=sum(fe.values()), tclosed=sum(tc.get(i, False) for i in by), dep_edges=sum(map(len, dep.values())), mention_edges=sum(len(ment(x)) for x in G),
            depth_hist=sorted(collections.Counter(depth(i) for i in by).items()), open_by_track=collections.Counter(x.get("track") for x in op).most_common(14),
            file_but_open_dep=[sh(i) for i in by if fe[i] and not tclosed(i)][:40], grafted=len(out),
            fake_worlds_closed=[u for u in ("wheel-local-parity-countermodel", "red-team-a-liouville-family-shadow", "red-a-rough-factor-fiber-shadow") if tclosed("L-goldbach-" + u)])
json.dump(stat, open(D + "/gp-stat.json", "w")); print(json.dumps(stat))
