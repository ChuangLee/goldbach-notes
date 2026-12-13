"""Input: number of unnamed switches, one bit per query. No graph or site data."""
from itertools import combinations
from random import Random


def discover(width, ask, seed=38):
    """Bisect a disagreement while fixing every previously exposed coordinate."""
    rng = Random(seed)
    known = 0
    calls = 0
    for _ in range(160):
        a = rng.getrandbits(width)
        b = (rng.getrandbits(width) & ~known) | (a & known)
        bit = ask(a)
        calls += 2
        if bit == ask(b):
            continue
        while (a ^ b).bit_count() > 1:
            diff = a ^ b
            lo = (diff & -diff).bit_length()-1
            hi = diff.bit_length()
            mid = a ^ (diff & ((1 << ((lo+hi)//2))-1))
            calls += 1
            if ask(mid) == bit:
                a = mid
            else:
                b = mid
        known |= a ^ b
    return [i for i in range(width) if known >> i & 1], calls


def expand(word, positions):
    return sum(1 << p for i, p in enumerate(positions) if word >> i & 1)


def letters(word):
    return [i for i in range(word.bit_length()) if word >> i & 1]


def compile_table(positions, ask):
    m = 1 << len(positions)
    bits = sum(int(ask(expand(w, positions))) << w for w in range(m))
    return bytes([len(positions)]) + bits.to_bytes((m+7)//8, 'little')


def unpack(tape):
    k, bits = tape[0], int.from_bytes(tape[1:], 'little')
    return k, lambda word: (bits >> word) & 1


def minimal(k, ask):
    words = []
    for word in range(1 << k):
        if ask(word) and not any(s & word == s for s in words):
            words.append(word)
    return words


def synthesize(tape):
    """Prefer more distinguishable states, then more distinct single-letter reads."""
    k, ask = unpack(tape)
    roots = minimal(k, ask)
    out = []
    best = (0, 0)
    for root in roots:
        free = [i for i in range(k) if not root >> i & 1 and ask(root | (1 << i))]
        for size in range(1, len(free)+1):
            for writers in combinations(free, size):
                states = [root | expand(i, writers) for i in range(1 << size)]
                if not all(map(ask, states)):
                    continue
                codes = {}
                for i in range(k):
                    if states[-1] >> i & 1:
                        continue
                    answers = tuple(ask(w | (1 << i)) for w in states)
                    if min(answers) != max(answers):
                        codes.setdefault(answers, 1 << i)
                if len(set(zip(*codes))) != len(states):
                    continue
                score = len(states), len(codes)
                if score > best:
                    out.clear()
                    best = score
                if score == best:
                    out.append((states, list(codes.values())))
    return roots, out


def splice(tape):
    """Fuse two minimal words. One deletion must change a future answer only."""
    k, ask = unpack(tape)
    out = set()
    for a, b in combinations(minimal(k, ask), 2):
        union = a | b
        if not ask(union):
            continue
        for i in letters(a ^ b):
            variant = union ^ (1 << i)
            if not ask(variant):
                continue
            for j in letters(((1 << k)-1) ^ union):
                probe = 1 << j
                if ask(variant|probe) != ask(union|probe):
                    out.add((variant, union, probe))
    return sorted(out)


def read_matrix(tape, states, probes):
    _, ask = unpack(tape)
    digits = [z.bit_length()-1 for z in probes]
    return [''.join(str(ask(w | expand(i, digits))) for w in states)
            for i in range(1 << len(probes))]


if __name__ == '__main__':
    import json
    from pathlib import Path
    import sys

    tape = Path(sys.argv[1]).read_bytes()
    roots, programs = synthesize(tape)
    print(json.dumps({'minimal': roots, 'splices': [] if programs else splice(tape), 'programs': [
        dict(states=s, probes=p, read=read_matrix(tape, s, p))
        for s, p in programs]}))
