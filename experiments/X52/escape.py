"""Recover the depth profile from the odd multiplication table and a matching."""
import json
from collections import Counter, defaultdict, deque
from pathlib import Path
from motion import rows, pins, match, primes


def flood(n, pairs):
    leader = list(range(n))
    def find(x):
        while leader[x] != x:
            leader[x] = leader[leader[x]]
            x = leader[x]
        return x
    for _, x, y in rows(n):
        leader[find(y)] = find(x)
    g = defaultdict(list)
    for x, y in pairs:
        a, b = find(x), find(y)
        g[a].append(b)
        if x != y:
            g[b].append(a)
    dist = {find(a):0 for a in pins(n)}
    todo = deque(dist)
    while todo:
        a = todo.popleft()
        for b in g[a]:
            if b not in dist:
                dist[b] = 1 + dist[a]
                todo.append(b)
    return [dist.get(find(x), -1) for x in range(1, n, 2)]


def audit(n):
    pairs = match(n, "sum")
    depth = flood(n, pairs)
    # Independent audit of the first and later generations.
    P = primes(n)
    mult = [0]*n
    live = set()
    for p in P:
        if p*p > n and n % p:
            live.add(p)
            for j in range(p,n,2*p):
                mult[j] = p
    t = 0
    hist = Counter(depth)
    while True:
        assert all((d == -1 or d>t) == (mult[2*i+1] in live)
                   for i,d in enumerate(depth))
        new = {p for p in live if all(mult[n-j] in live for j in range(p,n,2*p))}
        if new == live:
            break
        live = new
        t += 1
    mid = sum(a != b and 3*a>n and a in P and b in P for a,b in pairs)
    assert sum(hist.values()) == n//2
    return {"N":n, "depth":[hist[i] for i in range(t+1)],
            "unreached":hist[-1], "beyond_two":hist[-1]-2*mid,
            "products":sum(d<0 and 2*i+1 not in P for i,d in enumerate(depth))}


def holes():
    # Search for two real sums with the same finite survivor count and different limits.
    groups = defaultdict(dict)
    found = {}
    for n in range(10,3202,2):
        r = audit(n)
        d = r["depth"]
        for t in range(1,len(d)):
            count = r["unreached"]+sum(d[t+1:])
            key = (t,count,n % 6)
            if key in groups and groups[key]["unreached"] != r["unreached"]:
                found.setdefault(t, [groups[key],r])
            groups[key] = r
    return found


if __name__ == "__main__":
    new = json.loads(Path("plan.json").read_text())["new_N"]
    sheet = {r["N"]:r for r in map(json.loads,Path("sample.jsonl").read_text().splitlines())}
    more = json.loads(Path("checks.json").read_text())["transfer"]["sum"]
    for z in more:
        sheet[z["N"]] = z
    report = []
    for n in list(sheet):
        rec = audit(n)
        row = sheet[n]
        assert rec["unreached"] >= 2*row["b"]
        assert rec["beyond_two"] >= 0
        report.append(rec)
    examples = holes()
    final = {"transfers":report[-len(new):], "same_readout":examples,
             "rechecked":len(report), "totals":{}}
    for k in ("unreached","beyond_two","products"):
        final["totals"][k] = sum(r[k] for r in report[:-len(new)])
    print(final["transfers"][-1], final["totals"], sorted(examples))
    Path("escape.json").write_text(json.dumps(final, indent=1)+"\n")
