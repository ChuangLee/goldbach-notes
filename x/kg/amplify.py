"""Exact tests for lifting a linear synthesis from scalars to matrix blocks.

Input: q, columns (a list of columns), target and optional positive matrix
rank r. Field elements use base-p polynomial digits, constant term first.
The certificate always refers to the original column order. See X46.
"""
from functools import lru_cache
from itertools import combinations
from math import isqrt


def _digits(x, p, length):
    a = []
    for _ in range(length):
        x, y = divmod(x, p)
        a.append(y)
    return a


def _remainder(a, f, p):
    a = a[:]
    for i in range(len(a)-len(f), -1, -1):
        c = a[i+len(f)-1]
        if c:
            for j, y in enumerate(f):
                a[i+j] = (a[i+j] - c*y) % p
    return a[:len(f)-1]


def _modulus(p, n):
    if n == 1:
        return None
    # First monic irreducible, ordered by low-degree coefficient encoding.
    for x in range(1, p**n):
        if x % p:
            f = _digits(x, p, n) + [1]
            if all(any(_remainder(f, _digits(y, p, k)+[1], p))
                   for k in range(1, n//2+1) for y in range(p**k)):
                return f
    raise ArithmeticError('missing irreducible')


class Field:
    def __init__(self, q):
        if type(q) is not int or q < 2:
            raise ValueError('q must be a prime power')
        p = next((a for a in range(2, isqrt(q)+1) if q % a == 0), q)
        d, n = q, 0
        while d % p == 0:
            d //= p
            n += 1
        if d != 1:
            raise ValueError('q must be a prime power')
        self.q, self.p, self.n = q, p, n
        self.modulus = _modulus(p, n)
        if n == 1:
            self.add = lambda x, y: (x+y) % p
            self.neg = lambda x: -x % p
            self.mul = lambda x, y: x*y % p
        else:
            self.mul = lru_cache(8192)(self.mul)
            self.add = lru_cache(8192)(self.add)
            self.neg = lru_cache(4096)(self.neg)

    def add(self, x, y):
        if self.p == 2:
            return x ^ y
        return sum(((a+b) % self.p)*self.p**j for j, (a,b) in
                   enumerate(zip(_digits(x,self.p,self.n), _digits(y,self.p,self.n))))

    def neg(self, x):
        return sum((-a % self.p)*self.p**j for j,a in enumerate(_digits(x,self.p,self.n)))

    def mul(self, x, y):
        a, b = _digits(x,self.p,self.n), _digits(y,self.p,self.n)
        c = [0]*(2*self.n-1)
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                c[i+j] = (c[i+j] + u*v) % self.p
        return sum(a*self.p**j for j,a in enumerate(_remainder(c,self.modulus,self.p)))

    def power(self, x, n):
        out = 1
        while n:
            if n & 1:
                out = self.mul(out, x)
            x, n = self.mul(x, x), n >> 1
        return out

    def inv(self, x):
        if x == 0:
            raise ZeroDivisionError
        return self.power(x, self.q-2)

    def plus(self, xs):
        s = 0
        for x in xs:
            s = self.add(s, x)
        return s

    def dot(self, x, y):
        return self.plus(self.mul(a,b) for a,b in zip(x, y, strict=True))

    def mm(self, a, b):
        cols = list(zip(*b, strict=True))
        return [[self.dot(row,col) for col in cols] for row in a]

    def rref(self, rows, width=None):
        a = [list(r) for r in rows]
        if not a:
            return [], []
        pivots = []
        for j in range(len(a[0]) if width is None else width):
            s = len(pivots)
            k = next((i for i in range(s,len(a)) if a[i][j]), None)
            if k is None:
                continue
            pivots.append(j)
            a[k], a[s] = a[s], a[k]
            w = self.inv(a[s][j])
            a[s] = [self.mul(w,v) for v in a[s]]
            for i, row in enumerate(a):
                if i != s and row[j]:
                    x = self.neg(row[j])
                    a[i] = [self.add(v, self.mul(x,y)) for v,y in zip(row,a[s])]
            if len(pivots) == len(rows):
                break
        return a, pivots

    def rank(self, a):
        return len(self.rref(a)[1])

    def inverse(self, a):
        n = len(a)
        if any(len(row) != n for row in a):
            raise ValueError('not square')
        b, pivots = self.rref([list(r)+u for r,u in zip(a, eye(n))], n)
        if len(pivots) != n:
            raise ValueError('singular')
        return [row[n:] for row in b]

    def solve(self, columns, rhs):
        # One solution or None. Do not pivot on the right hand side.
        n = len(columns)
        m, p = self.rref(list(zip(*columns, rhs, strict=True)), n)
        if any(row[-1] for row in m[len(p):]):
            return None
        x = [0]*n
        for i,j in enumerate(p):
            x[j] = m[i][-1]
        return x


def eye(n, scale=1):
    return [[scale if a == b else 0 for b in range(n)] for a in range(n)]


def _validated(doc):
    f = Field(doc['q'])
    cols, target, r = doc['columns'], doc['target'], doc.get('r', 2)
    if type(r) is not int or r <= 0:
        raise ValueError('r must be positive')
    if not isinstance(cols,list) or not isinstance(target,list) or not any(target):
        raise ValueError('expected a column list and a nonzero target')
    if any(not isinstance(row,list) or len(row) != len(target) or
           any(type(x) is not int or not 0 <= x < f.q for x in row)
           for row in cols+[target]):
        raise ValueError('inconsistent dimensions or invalid field element')
    return f, cols, target, r


def _certificate(f, cols, target, matrices, size):
    """Recalculate cost and equality in the given coordinates."""
    items = [(i,a) for i,a in sorted(matrices.items()) if any(map(any,a))]
    for j, y in enumerate(target):
        for k in range(size):
            for l in range(size):
                got = f.plus(f.mul(cols[i][j],a[k][l]) for i,a in items)
                if got != (y if k == l else 0):
                    raise ArithmeticError('incorrect lifted identity')
    return dict(size=size, cost=sum(f.rank(a) for _,a in items),
                terms=[[i,a] for i,a in items])


def _rank_two(f, basis, u, x, y, rows):
    # Force simultaneous singularity at the three selected rows.
    eq = [[x[i], y[i], f.neg(f.mul(x[i],y[i]))] for i in rows]
    b,c,d = [f.plus(row) for row in f.inverse(eq)]
    left = [[b,1],[0,0]]
    right = [[0,0],[f.add(f.mul(b,c),f.neg(d)),c]]
    blocks = {}
    for j,i in enumerate(basis):
        blocks[i] = [[f.mul(u[j],f.add(int(k==l),f.neg(f.add(
                      f.mul(x[j],left[k][l]),f.mul(y[j],right[k][l])))))
                      for l in range(2)] for k in range(2)]
    return blocks, left, right


def _layout(f, cols, h):
    w = len(h)
    mat, basis = f.rref(list(zip(*cols, h, strict=True)), len(cols))
    if len(basis) != w:
        raise ValueError('columns must span the stated row dimension')
    target = [row[-1] for row in mat]
    info = dict(basis=basis, target_basis=target)

    def scalar(x):
        proof = _certificate(f,cols,h,{j: [[v]] for j,v in x.items()},1)
        return dict(info, full=False, obstruction='scalar', witness=proof)

    if 0 in target:
        return scalar(dict(zip(basis,target)))
    units = set(basis)
    blocks, owner = {}, {}
    for k, col in enumerate(zip(*mat)):
        if k in units or k == len(cols):
            continue
        x = [f.mul(a,f.inv(b)) for a,b in zip(col,target)]
        support = tuple(i for i,c in enumerate(x) if c)
        if len(support) < 2:
            continue
        seen = set()
        for i in support:
            if x[i] in seen:
                a = f.inv(x[i])
                return scalar({k:a, **{b:f.mul(target[j],f.add(1,f.neg(f.mul(a,x[j]))))
                                         for j,b in enumerate(basis)}})
            seen.add(x[i])
        old = next((owner[i] for i in support if i in owner), None)
        if old is not None:
            j, y = blocks[old]
            # At rank three a nonzero determinant is a two-block saving.
            triples = [[a,b,f.mul(a,b)] for a,b in zip(x,y)]
            rows = f.rref(list(zip(*triples)))[1]
            if len(rows) == 3:
                powers, left, right = _rank_two(f,basis,target,x,y,rows)
                powers[k], powers[j] = left, right
                proof = _certificate(f,cols,h,powers,2)
                if proof['cost'] >= 2*w:
                    raise ArithmeticError('minor did not save a rank')
                return dict(info, full=False, obstruction='minor',
                            rows=rows, extra=[k,j], witness=proof)
            if old != support:
                raise ArithmeticError('overlap without a separating minor')
        else:
            blocks[support] = k, x
            owner.update((i,support) for i in support)
    runs = [dict(rows=list(s), reference=j, parameters=[f.inv(x[i]) for i in s])
            for s,(j,x) in blocks.items()]
    return dict(info, full=True, blocks=runs,
                singletons=[i for i in range(w) if i not in owner])


def _forms(f, x, y, degree):
    return [f.mul(f.power(x, degree-j), f.power(y, j)) for j in range(degree+1)]


def _project(f, cols, h, keep_copies=False):
    # Projection along h. L(1)=3 ensures that distinct projective columns
    # remain distinct, nonzero points on the projective line.
    last = next(i for i,x in enumerate(h) if x)
    u,v = (j for j in range(3) if j != last)
    seen, pts = set(), []
    for i,t in enumerate(cols):
        if not any(t):
            continue
        g = f.mul(t[last],f.inv(h[last]))
        a,b = (f.add(t[j],f.neg(f.mul(g,h[j]))) for j in (u,v))
        key = f.mul(b,f.inv(a)) if a else None
        if keep_copies or key not in seen:
            pts.append((i,a,b,g))
            seen.add(key)
    return pts


def _selected(f, pts, b):
    # Full column rank of [degree b, g * degree b-1] gives 2b+1 points.
    mat = [_forms(f,x,y,b)+[f.mul(g,z) for z in _forms(f,x,y,b-1)]
           for _,x,y,g in pts]
    rows = f.rref(list(zip(*mat)))[1]
    if len(rows) == 2*b+1:
        return [pts[j] for j in rows]
    return None


def _realize(f, cols, h, pts, b):
    chosen = _selected(f,pts,b)
    if not chosen:
        raise ArithmeticError('not enough independent evaluations')
    data = [_forms(f,x,y,2*b-1) for _,x,y,_ in chosen]
    weights = f.solve(data[:-1],[f.neg(y) for y in data[-1]]) + [1]
    blocks = {}
    for (i,x,y,g),a in zip(chosen,weights):
        v = _forms(f,x,y,b-1)
        blocks[i] = [[f.mul(a,f.mul(l,r)) for l in v] for r in v]
    m = [[f.plus(f.mul(g,blocks[i][j][l]) for i,_,_,g in chosen)
          for l in range(b)] for j in range(b)]
    inv = f.inverse(m)
    return _certificate(f,cols,h,{i:f.mm(a,inv) for i,a in blocks.items()},b)


def _sparse(f, cols, h):
    for size in (1,2):
        for indices in combinations(range(len(cols)),size):
            x = f.solve([cols[j] for j in indices],h)
            if x is not None:
                return _certificate(f,cols,h,{j:[[a]] for j,a in zip(indices,x)},1)
    return None


def solve(doc):
    """Classify all ranks; give the sharp cost for three rows and a witness.

    A failing test in higher dimension certifies an upper bound only.
    Repetitions of a solution stand for a block diagonal direct sum.
    """
    f,cols,h,r = _validated(doc)
    w = len(h)
    reply = _layout(f,cols,h)
    reply.update(w=w,r=r,q=f.q,modulus=f.modulus)
    if reply['full']:
        reply.update(exact=w*r)
        if w == 3:
            reply.update(order=1)
    elif w <= 3:
        scalar = _sparse(f,cols,h)
        if scalar:
            reply.update(exact=scalar['cost']*r, construction=[dict(scalar,repeat=r)])
        else:
            pts = _project(f,cols,h)
            k = 1
            while _selected(f,pts,k+1):
                k += 1
            a,tail = divmod(r,k)
            construction = [dict(_realize(f,cols,h,pts,b),repeat=n)
                            for n,b in [(a,k),(1,tail)] if n and b]
            reply.update(order=k, exact=2*r+a+int(bool(tail)), construction=construction)
    else:
        cert = reply['witness']
        a,tail = divmod(r,cert['size'])
        reply.update(upper=a*cert['cost']+w*tail)
    if 'capacities' in doc or 'prices' in doc:
        if 'order' not in reply:
            raise ValueError('allocation needs three rows and scalar cost three')
        from allocation import allocate
        reply['allocation'] = allocate(f,cols,h,r,reply['order'],doc)
    return reply


def main(path):
    import json
    import sys
    if path == '-':
        return solve(json.load(sys.stdin))
    with open(path,encoding='utf8') as src:
        return solve(json.load(src))


if __name__ == '__main__':
    import json
    import sys
    print(json.dumps(main(sys.argv[1]),separators=(',',':')))
