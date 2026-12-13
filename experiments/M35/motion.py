"""An opaque one-bit port for ordered exchanges of mirror partners."""
from random import Random


def fold(s, n):
    return bytes([0]) + bytes(s[x] + 2*s[n-x] for x in range(3, n//2, 2))


def sources(n):
    # Only odd sites are read. Each odd prime power flips the sign once.
    p = bytearray(b'\1') * n
    p[:2] = bytes(2)
    positive = bytearray(p)
    flip = bytes.maketrans(b'\0\1', b'\1\0')
    for q in range(3, n, 2):
        if not p[q]:
            continue
        if q*q < n:
            p[q*q::2*q] = bytes(len(p[q*q::2*q]))
        power = q
        while power < n:
            positive[power::2*power] = positive[power::2*power].translate(flip)
            power *= q
    return fold(p, n), fold(positive, n)


def inventory(tape):
    return [tape.count(i) for i in range(4)]


def place(tape, allowed, groups, seed):
    """Permute complete columns inside each group, inside the allowed mask."""
    out = bytearray(len(tape))
    rng = Random(seed)
    for indices in groups:
        bins = [[], [], [], []]
        need = [0]*4
        for i in indices:
            bins[allowed[i]].append(i)
            need[tape[i]] += 1
        for bucket in bins:
            rng.shuffle(bucket)
        for state in (3, 1, 2):
            for _ in range(need[state]):
                if not (bins[state] or bins[3]):
                    raise ValueError(('capacity', indices[0], state, need))
                out[(bins[state] or bins[3]).pop()] = state
    assert inventory(tape) == inventory(out)
    assert all(x & y == x for x, y in zip(out, allowed))
    return bytes(out)


def components(m, strides):
    """Travel both ways with the returned cards. Position 0 is outside."""
    seen = bytearray(m)
    jumps = tuple(strides) + tuple(-d for d in strides)
    for start in range(1, m):
        if seen[start]:
            continue
        seen[start] = 1
        group = [start]
        for x in group:
            for d in jumps:
                y = x+d
                if 0 < y < m and not seen[y]:
                    seen[y] = 1
                    group.append(y)
        yield group


def shuffled(tape, seed):
    columns = list(tape[1:])
    Random(seed).shuffle(columns)
    return bytes([0]) + bytes(columns)


def mask(tape, on):
    table = bytes.maketrans(bytes(range(4)), bytes(48+int(i in on) for i in range(4)))
    return int(tape.translate(table)[::-1], 2)


def sites(row):
    total = 4*len(row)
    left = {2*i+1 for i, b in enumerate(row) if b & 1}
    return left | {total-2*i-1 for i, b in enumerate(row) if b & 2}


def count(values, target):
    return sum(x <= target-x and target-x in values for x in values)


def match(row, allowed, steps, target, wanted):
    """Move a singleton to an empty column using a returned card."""
    n = 4*len(row)
    values = sites(row)
    now = count(values, target)
    edits = []
    m = bytearray(row)
    for i, b in enumerate(m):
        if now == wanted:
            break
        if b not in (1, 2):
            continue
        x = 2*i+1 if b == 1 else n-2*i-1
        for d in steps:
            j = i+d
            if j >= len(m) or m[j] or not (allowed[j] & b):
                continue
            y = 2*j+1 if b == 1 else n-2*j-1
            gain = int(target-y == y or (target-y != x and target-y in values))
            delta = gain-int(target-x in values)
            if delta*(wanted-now) > 0:
                values.remove(x)
                values.add(y)
                m[i], m[j] = 0, b
                now += delta
                edits.append([x, y])
                break
    assert count(sites(m), target) == wanted
    return bytes(m), edits


class Port:
    def __init__(self, tape, strides):
        self.strides = strides
        self.live = mask(tape, (1,))
        self.right = mask(tape, (2, 3))
        # Keep the first 32 columns out of the starting positions.
        self.start = self.live >> 32 << 32

    def hits(self, word):
        if len(word) < 2:
            raise ValueError("two or more cards required")
        candidates, distance = self.start, 0
        for tag in word:
            distance += self.strides[tag]
            candidates &= self.live >> distance
            if not candidates:
                return 0
        # Count change at N + twice the span. Exclude a compensating lost pair.
        return candidates >> distance & ~self.right & ~1

    def starts(self, word):
        hits = self.hits(word)
        span = sum(self.strides[a] for a in word)
        while hits:
            bit = hits & -hits
            yield bit.bit_length()-1 + span
            hits ^= bit

    def __call__(self, word):
        return bool(self.hits(word))


def execute(tape, strides, word, start):
    """Run both orders literally. Restore the scratch columns before counting."""
    path = [start]
    for label in word:
        path.append(path[-1] + strides[label])
    last = len(word)-1
    tail = list(range(last-2, -1, -1))
    total = 4*len(tape)
    target = total + 2*(path[-1]-start)

    def run(order):
        state = bytearray(tape)
        changed = []
        for i in order:
            if state[path[i]] == state[path[i+1]] == 1:
                state[path[i]] = 2
                changed.append(i)
        for i in reversed(changed):
            if i:
                state[path[i]] = 1
        values = sites(state)
        return dict(fired=changed, count=[count(values, s) for s in (total, target)])

    runs = [run(prefix+tail) for prefix in ([last-1, last], [last, last-1])]
    return dict(path=[2*i+1 for i in path], targets=[total, target], runs=runs)
