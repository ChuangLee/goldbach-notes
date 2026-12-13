"""Third-order recording. The listener receives only the surviving point cloud."""
import json
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
from random import Random
import sys

from blind import hear, odd_primes
from forge import check, graph, jump, project, read, solve, write


def record(words):
    groups = defaultdict(list)
    for p, terms in words.items():
        for t in terms:
            groups[abs(t)].append((p, t < 0))

    # E[(1-w_a)(1-w_b)(1-w_c)] from the constant coefficient alone.
    moments = Counter()
    for x, y in combinations(sorted(groups), 2):
        z = x ^ y
        if z <= y or z not in groups:
            continue
        for (a, s), (b, t), (c, u) in product(groups[x], groups[y], groups[z]):
            if a != b and b != c and a != c:
                moments[tuple(sorted((a, b, c)))] += 1 if s ^ t ^ u else -1

    positive = [abc for abc, m in moments.items() if m > 0]
    del moments
    copies = Counter((b-a, c-a) for a, b, c in positive)
    tape = sorted([a, b, c] for a, b, c in positive if copies[b-a, c-a] >= 3)
    return tape, dict(letters=len(groups), positive=len(positive),
                      shapes=len(copies), retained=len(tape))


def listen(folder, name, words, targets):
    erased = check(words, targets)
    tape, stats = record(words)
    echo = folder / (name+'.json')
    echo.write_text(json.dumps(tape, separators=(',', ':'))+'\n')
    recovered = hear(json.loads(echo.read_text()))
    print(name, stats['positive'], recovered)
    return dict(sites=len(words), height=max(map(len, words.values()))+1,
                erased=erased, **stats, heard=recovered)


def pair_counts(ps, targets):
    return [sum(p < t-p and t-p in ps for p in ps) for t in targets]


def run(folder, name, a, fold):
    ps = odd_primes()
    targets, stimulus = jump(ps, a, a+6)
    assert all(t//2 not in ps for t in targets)
    path = folder / (name+'.bin')
    write(path, project(solve(graph(ps, targets), fold)))
    result = listen(folder, name, read(path), targets)
    assert result['erased'] == pair_counts(ps, targets)
    if fold:
        assert result['heard']['sums'] == [sorted(targets)]
    return dict(targets=targets, stimulus=stimulus, **result)


def switch(folder, cloud):
    # Make a second interpretation using 23 disjoint triples on fresh sites.
    ps = odd_primes()
    targets = cloud['targets']
    decoy = [65536, 65746, 66166]
    words = read(folder/'cloud.bin')
    rng = Random(37)
    used = {abs(t) for terms in words.values() for t in terms}
    tips = []
    for p in sorted(ps):
        a, b, c = (t-p for t in decoy)
        if min(a, b, c) <= max(targets) or any(
                q not in ps or q in words for q in (a, b, c)):
            continue
        while True:
            x, y = rng.getrandbits(12), rng.getrandbits(12)
            fresh = {x, y, x ^ y}
            if 0 not in fresh and not fresh & used:
                break
        used.update(fresh)
        words[a], words[b], words[c] = (x,), (y,), (-(x ^ y),)
        tips.append(c)
        if len(tips) > cloud['heard']['top'][0]:
            break
    i, j = tips[:2]
    words[i], words[j] = words[j], words[i]
    write(folder/'switch.bin', words)
    words = read(folder/'switch.bin')
    before = listen(folder, 'before', words, targets)
    words[i], words[j] = words[j], words[i]
    after = listen(folder, 'after', words, targets)
    assert before['heard']['sums'] == [sorted(targets)]
    assert after['heard']['sums'] == [decoy]
    assert before['positive'] == after['positive']
    return dict(swap=[i, j], decoy=decoy, intact=pair_counts(ps, decoy),
                before=before, after=after)


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    cases = [('cloud', 32768, True), ('unfold', 32768, False),
             ('transfer', 30030, True)]
    out = {name: run(folder, name, a, fold) for name, a, fold in cases}
    out['switch'] = switch(folder, out['cloud'])
    (folder/'trace.json').write_text(json.dumps(out, indent=2)+'\n')
