"""Read a bare wire graph as a language of mutually forcing port directions."""
from itertools import combinations
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'M17'))
from machine import buttons, graph, ignite


def bare(edges):
    n = max(map(max, edges)) + 1
    g = graph(n, edges)
    shore = ['.']*n
    stack = [max(range(n), key=lambda i: len(g[i]))]
    shore[stack[0]] = '+'
    while stack:
        i = stack.pop()
        for j in g[i]:
            if shore[j] == '.':
                shore[j] = '-' if shore[i] == '+' else '+'
                stack.append(j)
            assert shore[i] != shore[j]
    pair = buttons(g, shore)
    g = graph(n, edges + pair)
    return pair, g, ignite(g, {'+': 0, '-': 1})['field']


def spread(rows, g):
    # Each integer is a column of simultaneous pulse experiments. Even and
    # odd columns carry the two signs of one port. Thresholds come from M17.
    while True:
        old = rows.copy()
        for i, links in enumerate(g):
            plus = minus = twice = 0
            for j in links:
                plus |= rows[2*j]
                twice |= minus & rows[2*j+1]
                minus |= rows[2*j+1]
            rows[2*i+1] |= plus
            rows[2*i] |= twice
            full = rows[2*i+1] & minus
            if full:
                for j in links:
                    rows[2*j] |= full & ~rows[2*j+1]
        if rows == old:
            return


def dualize(g, initial):
    # rows[t] holds the pulses that write t. Reflect every s -> t as
    # (t ^ 1) -> (s ^ 1), compose, then collide the new pulses on the graph.
    live = [2*i+k for i, c in enumerate(initial) if c == '.' for k in range(2)]
    mask = sum(1 << i for i in live)
    rows = [1 << (2*i+k) if c == '.' else (mask if c == s else 0)
            for i, c in enumerate(initial) for k, s in enumerate('+-')]
    history = []
    while True:
        old = rows.copy()
        spread(rows, g)
        snap = rows.copy()
        for t in live:
            causes = snap[t]
            bit = 1 << (t ^ 1)
            while causes:
                s = causes.bit_length()-1
                rows[s ^ 1] |= bit
                causes ^= 1 << s
        for s in live:
            bit, causes = 1 << s, rows[s]
            for t in live:
                if rows[t] & bit:
                    rows[t] |= causes
        assert not any(rows[i] & rows[i+1] for i in range(0, len(rows), 2))
        if rows == old:
            return rows, history
        history.append(len(set(rows[i] for i in live))//2)


def compile_graph(edges):
    pair, g, initial = bare(edges)
    rows, history = dualize(g, initial)
    return pack(pair, g, initial, rows, history)


def pack(pair, g, initial, rows, history):
    """Encode a response table, also usable for externally selected inputs."""
    index, reps = {}, []
    ports = [-1]*len(g)
    for i, c in enumerate(initial):
        if c != '.':
            continue
        if rows[2*i] not in index:
            for t in (2*i, 2*i+1):
                index[rows[t]] = len(reps)
                reps.append(t)
        ports[i] = index[rows[2*i]]
        assert index[rows[2*i+1]] == (ports[i] ^ 1)

    # Collapse repeated signatures. A pair [u,v] prohibits selecting both.
    prior = [{j for j, r in enumerate(reps) if rows[t] & (1 << r)} for t in reps]
    pairs = set()
    for v, ancestors in enumerate(prior):
        for u in ancestors - {v}:
            if not any(u in prior[k] for k in ancestors - {u, v}):
                pairs.add(tuple(sorted((u, v ^ 1))))
    triples = set()
    for j, links in enumerate(g):
        for i, k in combinations(links, 2):
            path = (i, j, k)
            if any(initial[t] == '+' for t in path):
                continue
            terms = tuple(sorted({ports[t] ^ 1 for t in path if ports[t] != -1}))
            if any(a in prior[b ^ 1] for a, b in combinations(terms, 2)):
                continue
            assert len(terms) == 3
            triples.add(terms)
    return dict(pair=pair, base=initial, history=history, ports=ports,
                size=len(reps)//2, forbid=sorted(pairs)+sorted(triples))


if __name__ == '__main__':
    rules = compile_graph(json.loads((HERE.parent/'M17'/'loop.json').read_text())['core'])
    print(rules['pair'], rules['history'], len(rules['forbid']))
    Path(sys.argv[1]).write_text(json.dumps(rules, separators=(',', ':'))+'\n')
