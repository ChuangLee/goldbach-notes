"""X127. Same two-terminal response, reversed heat comparison. Standard Python."""
import json
from itertools import combinations
from math import fsum, isclose, prod, sqrt


def model(x, depth=0, fixed=False, lump=False):
    # Supply voltage is one. A block carries 1/R, the two currents split in parallel.
    R, z = 7*x*x, (1 if fixed else x*x/3)
    edges, heat = [], {"A": [], "B": []}
    next_node = 2

    def part(name, i, j, r, share, n):
        nonlocal next_node
        if not n:
            edges.append((name, i, j, r))
            heat[name].append(share)
            return
        k = next_node
        next_node += 1
        for u, v, s in [(i, k, z), (k, j, 1/z)]:
            # First edge at next depth replaced once, to keep enumeration small.
            for w in (r, r*s):
                drop = r*s/(1+s)
                nested = n-1 if not edges else 0
                part(name, u, v, w, share*drop**2/(w*r), nested)

    part("A", 0, 1, R, 1, depth)
    B = 6*x+2*x**3
    if lump:
        part("B", 0, 1, B, 1, 0)
    else:
        k = next_node
        next_node += 1
        part("B", 0, k, 6*x, 6*x/B, 0)
        part("B", k, 1, 2*x**3, 2*x**3/B, 0)
    trees = {"A": [], "B": []}
    for tree in combinations(edges, next_node-1):
        groups = list(range(next_node))
        for _, i, j, _ in tree:
            a, b = groups[i], groups[j]
            groups = [a if c == b else c for c in groups]
        if len(set(groups)) != 1:
            continue
        b_connected = sum(e[0] == "B" for e in tree) == len(heat["B"])
        trees["B" if b_connected else "A"].append(prod(1/e[3] for e in tree))
    Z = [fsum(trees[s]) for s in "AB"]
    assert isclose(Z[0]/Z[1], B/R)
    assert all(isclose(fsum(h), 1) for h in heat.values())
    return {"R": [R, B], "odds_A": B/R, "heat": heat, "tree": trees}


def overlap(a, b):
    assert len(a) == len(b)
    return fsum(sqrt(u*v) for u, v in zip(a, b))/sqrt(fsum(a)*fsum(b))


def run(depth, fixed=False, lump=False):
    l, m, h = (model(x, depth, fixed, lump) for x in (1, sqrt(3), 3))
    odds = [row["odds_A"] for row in (l, m, h)]
    assert odds[0] > 1 > odds[1] and odds[2] > 1
    H = {kind: [overlap(l[kind][s], h[kind][s]) for s in "AB"]
         for kind in ("heat", "tree")}
    assert isclose(H["tree"][0]/H["tree"][1], 1 if lump else sqrt(3)/2)
    assert isclose(H["tree"][1], 1 if fixed else (3/4)**depth)
    if depth == 1:
        assert isclose(H["heat"][0], 1 if fixed else 3/4)
    return {"depth": depth, "fixed_z": fixed, "lump_B": lump,
            "odds_A": odds, "edge_count": sum(map(len, l["heat"].values())),
            "trees_per_route": list(map(len, l["tree"].values())), "overlap_AB": H}


if __name__ == "__main__":
    print(json.dumps([run(0), run(1, fixed=True), run(1), run(2), run(0, lump=True)],
                     ensure_ascii=False, indent=2))
