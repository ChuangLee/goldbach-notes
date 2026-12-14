"""Exact queries on a finite refinement order. Only the oracle sees the hidden table.

An answer is an integer in [0,height], increasing with refinement. Keep the
undecided points separately for every threshold. A query answers all thresholds
at the same point. The transcript needs no point IDs when the policy is shared.
"""
import itertools
import json
import math
import sys


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def alphabet(examples):
    """Fit the least nondecreasing integer code with the given binary readout.

    Examples are (Order, raw signatures, target bits). Only changes of signature
    matter. Unobserved implications are not presumed valid outside these data.
    """
    labels, edges = {}, set()
    for order, raw, bits in examples:
        if len(raw) != len(order.points) or len(bits) != len(raw):
            raise ValueError('one signature and target per point')
        for i, (symbol, bit) in enumerate(zip(raw, bits)):
            if bit not in (0, 1) or labels.setdefault(symbol, bit) != bit:
                raise ValueError('a signature hides two different answers')
            edges.update((symbol, raw[j]) for j in indices(order.up[i]) if symbol != raw[j])
    code = labels.copy()
    for _ in labels:
        old = code.copy()
        for a, b in edges:
            code[b] = max(code[b], old[a] + int(labels[a] != labels[b]))
        if code == old:
            return code
    raise ValueError('inconsistent changes of answer around a cycle')


class Order:
    """Points in a linear extension, with the full lower and upper cones."""
    def __init__(self, points, le):
        n = len(points)
        if not 1 <= n <= 4096 or len(set(points)) != n:
            raise ValueError('expected 1..4096 distinct points')
        self.points = tuple(points)
        self.all = (1 << n)-1
        self.up = [0]*n
        self.down = [0]*n
        for i, a in enumerate(points):
            for j in range(i, n):
                if le(a, points[j]):
                    self.up[i] |= 1 << j
                    self.down[j] |= 1 << i
        for i, cone in enumerate(self.up):
            if not (cone >> i & 1) or any(self.up[j] & ~cone for j in indices(cone)):
                raise ValueError('expected reflexive transitive order')

    @classmethod
    def grid(cls, axes):
        tests = {'subset': lambda a,b: a & b == a, 'divides': lambda a,b: b % a == 0,
                 'up': lambda a,b: a <= b, 'down': lambda a,b: a >= b}
        funcs, values = [], []
        for kind, vals in axes:
            if kind not in tests or not vals or any(type(v) != int or v < 0 or
                    (not v and kind == 'divides') for v in vals):
                raise ValueError('invalid refinement axis')
            if vals != sorted(set(vals), reverse=kind == 'down'):
                raise ValueError('axis not in refinement order')
            funcs.append(tests[kind])
            values.append(vals)
        if not values or math.prod(map(len, values)) > 4096:
            raise ValueError('empty or oversized product')
        return cls(list(itertools.product(*values)),
                   lambda a,b: all(f(x,y) for f,x,y in zip(funcs,a,b)))

    def binary_border(self, bits):
        """Unique minimum teaching set for the middle level with binary replies.

        The possible positive sets are all order-convex subsets. Flipping one
        point is legal exactly at a positive endpoint, a nearest exterior
        point, or an incomparable point. Return the indices by cause.
        """
        if len(bits)!=len(self.points) or any(x not in (0,1) for x in bits):
            raise ValueError('one binary label per point')
        inside = sum(1 << i for i,x in enumerate(bits) if x)
        above = sum(1 << i for i,d in enumerate(self.down) if d & inside)
        below = sum(1 << i for i,u in enumerate(self.up) if u & inside)
        if above & below != inside:
            raise ValueError('not order-convex')
        def ends(mask, cones):
            return [i for i in indices(mask) if mask & cones[i] == 1 << i]
        endpoints = set(ends(inside,self.up)) | set(ends(inside,self.down))
        return dict(positive=sorted(endpoints),higher=ends(above ^ inside,self.down),
                    lower=ends(below ^ inside,self.up),unrelated=list(indices(self.all ^ (above|below))))

    def border(self, field, height):
        """Mandatory points for this field under the order alone."""
        if len(field) != len(self.points):
            raise ValueError('wrong field size')
        need = []
        for i, y in enumerate(field):
            if type(y) != int or not 0 <= y <= height:
                raise ValueError('invalid answer')
            below = max((field[j] for j in indices(self.down[i] ^ (1 << i))), default=0)
            above = min((field[j] for j in indices(self.up[i] ^ (1 << i))), default=height)
            if not below <= y <= above:
                raise ValueError(f'nonmonotone field at {self.points[i]}')
            if below < above:
                need.append(i)
        return need


POLICIES = ('bottom','top','balance','sum','worst','product')


class Memory:
    def __init__(self, order, height=2):
        if type(height) != int or height not in (1,2):
            raise ValueError('expected binary or ternary observations')
        self.order = order
        self.h = height
        self.ge = [order.all]+[0]*height
        self.free = [0]+[order.all]*height
        self.tape = []
        self.trace = []

    def bounds(self, i):
        b = 1 << i
        lo = sum(bool(g & b) for g in self.ge[1:])
        return lo, lo + sum(bool(g & b) for g in self.free[1:])

    def read(self, i, ask):
        lo, hi = self.bounds(i)
        if lo == hi:
            return lo
        y = ask(i)
        if type(y) != int or not lo <= y <= hi:
            raise ValueError(f'contradiction at {self.order.points[i]}')
        self.trace.append([i, y])
        # Two possibilities: one bit. Three: 0 -> 0, 1 -> 10, 2 -> 11.
        self.tape.append(str(y-lo) if hi-lo == 1 else ('0','10','11')[y])
        for t in range(1, self.h+1):
            if y >= t:
                self.ge[t] |= self.order.up[i]
                self.free[t] &= ~self.order.up[i]
            else:
                self.free[t] &= ~self.order.down[i]
        return y

    def pick(self, policy):
        mask = self.free[1] | self.free[-1]
        if not mask:
            return None
        if policy == 'bottom':
            return (mask & -mask).bit_length()-1
        if policy == 'top':
            return mask.bit_length()-1
        best = None
        a, b = self.free[1], self.free[-1] if self.h == 2 else 0
        for i in indices(mask):
            u, d = self.order.up[i], self.order.down[i]
            x, z = (u & a).bit_count(), (d & a).bit_count()
            r, s = (u & b).bit_count(), (d & b).bit_count()
            # Gains are the numbers of newly decided threshold bits.
            gains = [x+s]
            if a >> i & 1:
                gains.append(z+s)
            if b >> i & 1:
                gains.append(x+r)
            if policy == 'balance':
                score = -abs(x+r-z-s)
            elif policy == 'sum':
                score = x+r+z+s
            elif policy == 'worst':
                score = min(gains)
            elif policy == 'product':
                score = math.prod(gains)
            else:
                raise ValueError('unknown policy')
            if best is None or score > best:
                best, choice = score, i
        return choice

    def solve(self, ask, policy):
        if isinstance(policy,dict):
            # Compile the order once. Membership in the remaining cones is
            # still checked online. Predictions cannot supply an answer.
            a, b = policy['ratio']
            if any(type(x) != int or x <= 0 for x in (a,b)):
                raise ValueError('positive weights required')
            def key(i):
                return abs(a*self.order.down[i].bit_count()-b*self.order.up[i].bit_count())
            for i in sorted(range(len(self.order.points)),key=key):
                if (self.free[1] | self.free[-1]) >> i & 1:
                    self.read(i, ask)
        else:
            while (i := self.pick(policy)) is not None:
                self.read(i, ask)
        return [self.bounds(i)[0] for i in range(len(self.order.points))]


def decode(order, tape, policy, height=2):
    """Restore the full result from replies alone, independent of the oracle."""
    m, stream = Memory(order, height), iter(tape)
    def read(i):
        lo, hi = m.bounds(i)
        bit = next(stream)
        if hi-lo == 2 and bit == '1':
            return 1+int(next(stream))
        return lo+int(bit)
    if set(tape)-set('01'):
        raise ValueError('non-binary reply')
    try:
        result = m.solve(read, policy)
    except StopIteration as exc:
        raise ValueError('truncated replies') from exc
    if next(stream, None) is not None:
        raise ValueError('extra replies')
    return result


class Minimum:
    """The same query interface over several fields. A zero child stops the scan."""
    def __init__(self, order, children, height=2):
        if not children:
            raise ValueError('minimum of empty family')
        self.children = [(Memory(order, height), ask) for ask in children]
        self.height = height

    def __call__(self, i):
        best = self.height
        for memory, ask in self.children:
            if not best:
                break
            if memory.bounds(i)[0] < best:
                best = min(best, memory.read(i, ask))
        return best


def replay(spec, next_only=False):
    """Take a prefix of whole replies; return the next point without querying it."""
    order = Order.grid(spec['axes'])
    h = spec.get('height', 2)
    policy, tape = spec['policy'], spec.get('tape','')
    if not next_only:
        result = decode(order,tape,policy,h)
        out = dict(points=list(zip(order.points,result)), mandatory=order.border(result,h))
        if h == 2:
            out['binary_border'] = order.binary_border([int(y==1) for y in result])
        return out
    m = Memory(order,h)
    cursor = 0
    out = {}
    class Pending(Exception):
        pass
    def read(i):
        nonlocal cursor
        lo, hi = m.bounds(i)
        words = ('0','1') if hi-lo==1 else ('0','10','11')
        if cursor == len(tape):
            out.update(point=order.points[i], append=dict(enumerate(words,lo)))
            raise Pending
        for y, word in enumerate(words,lo):
            if tape.startswith(word,cursor):
                cursor += len(word)
                return y
        raise ValueError('expected whole replies')
    try:
        m.solve(read,policy)
    except Pending:
        pass
    if cursor != len(tape):
        raise ValueError('extra replies')
    return dict(asked=len(m.trace),remaining=(m.free[1]|m.free[-1]).bit_count(),**out)


if __name__ == '__main__':
    with open(sys.argv[1], encoding='utf-8') as src:
        print(json.dumps(replay(json.load(src)), separators=(',',':')))
