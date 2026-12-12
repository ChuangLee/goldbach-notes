"""Build a code tree for every training word, without access to the teacher."""
from collections import Counter
from random import Random

from search import BANK, TRAIN, H, choose, cost, observe


def pack(program):
    e, j, op, genes = program
    return [e, j, op, sum(1 << BANK.index(g) for g in genes)]


def signature(word, offsets):
    seen = two = parity = 0
    for h in offsets:
        x = word >> (h//2)
        two |= seen & x
        seen |= x
        parity ^= x
    valid = (1 << ((TRAIN-max(offsets)-1)//2))-1
    return two & valid, parity & valid


def controls(words):
    def score(offsets):
        a, b = zip(*(signature(w, offsets) for w in words))
        c = [signature(w, offsets[:-1])[1] for w in words]
        return [len(set(a)), len(set(b)), len(set(zip(b, c)))]
    rng = Random(606)
    random40 = [(0, *sorted(rng.sample(range(2, 186, 2), 38)), 186) for _ in range(12)]
    return dict(H=score(H), consecutive=score(tuple(range(0, 80, 2))),
                random40=[score(s) for s in random40])


def mutate(words, best):
    # Collide two windows into one parity mask. Score distinct partitions only.
    size = len(words)
    columns = {}
    for mode, width, sign in [('parity', H[-1], 1), ('cut', H[-2], -1)]:
        views = [observe(w, mode) for w in words]
        for i in range((TRAIN-width-1)//2):
            column = sum(((x >> i) & 1) << k for k, x in enumerate(views))
            if column in columns:
                continue
            at = sign*(2*i+3)
            for other, loc in columns.items():
                diff = column ^ other
                n = diff.bit_count()
                if min(n, size-n) > best:
                    return [loc, at], [[w for k, w in enumerate(words) if diff >> k & 1 == b]
                                       for b in (0, 1)]
            columns[column] = at
    return None


def positions(at, offsets=H):
    cells = set()
    for x in (at if isinstance(at, list) else [at]):
        cells.symmetric_difference_update(abs(x)+h for h in (offsets if x>0 else offsets[:-1]))
    return sorted(cells)


def build(grouped, combine=True):
    nodes, leaves, depths = [], [], Counter()
    def split(words, depth):
        if len(words) == 1:
            depths[depth] += 1
            leaves.append(pack(min(grouped[words[0]], key=cost)))
            return -len(leaves)
        pool = dict.fromkeys(words, 0)
        best, at, branches = 0, None, None
        for mode in ('parity', 'cut'):
            i = choose(pool, mode, set())
            if i is None:
                continue
            trial = [[], []]
            for w in words:
                trial[(observe(w, mode) >> i) & 1].append(w)
            smaller = min(map(len, trial))
            if smaller > best:
                best = smaller
                at = (3+2*i) * (1 if mode == 'parity' else -1)
                branches = trial
            if best == len(words)//2:
                break
        if combine and best < len(words)//2:
            combined = mutate(words, best)
            if combined:
                at, branches = combined
        if not branches:
            raise ValueError('unresolved bucket', len(words))
        index = len(nodes)
        nodes.append(None)
        nodes[index] = [at, split(branches[0], depth+1), split(branches[1], depth+1)]
        return index
    root = split(list(grouped), 0)
    tree = dict(H=H, bank=BANK, root=root, nodes=nodes, leaves=leaves)
    stats = dict(depths=depths, combined=sum(isinstance(row[0], list) for row in nodes),
                 cuts=sum(isinstance(row[0], int) and row[0]<0 for row in nodes))
    # Decode each training word and compare the selected program with its class.
    errors = 0
    for w, group in grouped.items():
        def query(at):
            return sum((w >> ((v-3)//2)) & 1 for v in positions(at)) % 2
        _, program = read(tree, query)
        errors += pack(program) != pack(min(group, key=cost))
    stats['decode_errors'] = errors
    return tree, stats


def read(tree, query):
    index, code = tree['root'], ''
    while index >= 0:
        row = tree['nodes'][index]
        bit = query(row[0])
        code += str(bit)
        index = row[1+bit]
    e, j, op, mask = tree['leaves'][~index]
    genes = tuple(tuple(g) for i, g in enumerate(tree['bank']) if mask >> i & 1)
    return code, (e, j, op, genes)


def unpack(tree, code):
    # A terminal is self-delimiting. A single word must exhaust the input.
    stream = iter(code)
    seen, program = read(tree, lambda _: int(next(stream)))
    if seen != code:
        raise ValueError('trailing bits')
    return program


def extend(tree, longer, limit, parent):
    # Hold the entire code tree fixed. Only subdivide existing leaves.
    buckets = {}
    mask = (1 << ((TRAIN-1)//2))-1
    for w, programs in longer.items():
        buckets.setdefault(w & mask, []).append((w, programs))
    counts = {}
    for n in (TRAIN, 8191, 16383, limit):
        trunc = (1 << ((n-1)//2))-1
        counts[n] = len({w & trunc for w in longer})
    branches, sizes, stage = {}, Counter(), Counter()
    def separate(group, code):
        if len(group) == 1:
            w, programs = group[0]
            sizes[len(code)] += 1
            return pack(min(programs, key=cost))
        delta = 0
        for w, _ in group:
            delta |= w ^ group[0][0]
        i = (delta & -delta).bit_length()-1
        at = 2*i+3
        stage[at] += 1
        return [at, *[separate([x for x in group if (x[0] >> i) & 1 == b], code+str(b))
                      for b in (0, 1)]]
    for prefix, group in buckets.items():
        if len(group)>1:
            code, _ = read(tree, lambda at: sum((prefix >> ((v-3)//2)) & 1 for v in positions(at)) % 2)
            branches[code] = separate(group, code)
    return dict(limit=limit, classes=counts, split=len(branches), parent_split=parent in branches,
                depth=sizes, events=stage.most_common(10)), branches
