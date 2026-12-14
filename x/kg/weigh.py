"""Exact one-sided weights for a Boolean polynomial on paired sites.

Each term is [rational coefficient, left indices, right indices]. Weight tables
are indexed by left bit strings, most significant bit first. The solver uses
2**n left states, keeping the right-hand polynomials sparse.
"""
from collections import defaultdict
from fractions import Fraction


def rational(x):
    if type(x) not in (str,int):
        raise ValueError('expected an integer or rational string')
    try:
        return Fraction(x)
    except ZeroDivisionError as e:
        raise ValueError('zero denominator') from e


def number(x):
    return int(x) if x.denominator==1 else str(x)


def flags(n):
    return [1<<(n-i-1) for i in range(n)]


def mask(sites,bit):
    if not isinstance(sites,list) or any(type(i)!=int or not 0<=i<len(bit) for i in sites):
        raise ValueError('expected a list of zero-based site indices')
    return sum(bit[i] for i in set(sites))


def parse(d):
    if not isinstance(d,dict) or set(d)-{'n','terms','allow','weights','totals'}:
        raise ValueError('expected n, terms and optional allow, weights, totals')
    if 'n' not in d or 'terms' not in d:
        raise ValueError('missing n or terms')
    n = d['n']
    if type(n)!=int or n<1:
        raise ValueError('n must be a positive integer')
    bit = flags(n)
    allow = mask(d.get('allow',[]),bit)
    if not isinstance(d['terms'],list):
        raise ValueError('terms must be a list')
    terms = defaultdict(int)
    for row in d['terms']:
        if not isinstance(row,list) or len(row)!=3:
            raise ValueError('expected [coefficient, left sites, right sites]')
        k,left,right = row
        terms[mask(left,bit),mask(right,bit)] += rational(k)
    return bit,allow,{k:v for k,v in terms.items() if v}


def vector(raw,n,weight=False):
    if weight and isinstance(raw,str):
        if len(raw)!=n or set(raw)-set('01*'):
            raise ValueError('expected an n-character 01* weight')
        one = int(raw.replace('*','0'),2)
        live = int(raw.replace('0','1').replace('*','0'),2)
        return [int((v&live)==one) for v in range(1<<n)]
    if not isinstance(raw,dict):
        raise ValueError('expected a bitstring-indexed object')
    out = [0]*(1<<n)
    for s,k in raw.items():
        if not isinstance(s,str) or len(s)!=n or set(s)-set('01'):
            raise ValueError('invalid state '+str(s))
        val = rational(k)
        if weight and not 0<=val<=1:
            raise ValueError('weights must be between zero and one')
        out[int(s,2)] = val
    return out


def margins(d):
    """Minimize the number of PP centers from two reports on a 2 by 2 partition.

    The reports sum D = 1 - left_prime - right_prime, never the paired flags.
    Labels can be reassigned independently at all centers. Cell sizes stay fixed.
    """
    def pair(v):
        return isinstance(v,list) and len(v)==2
    if not isinstance(d,dict) or not {'m','row','col'}<=set(d):
        raise ValueError('expected m, row, col')
    m,r,c = d['m'],d['row'],d['col']
    if not pair(m) or not all(pair(v) for v in [*m,r,c]):
        raise ValueError('expected 2 by 2 sizes and two pairs of margins')
    if any(type(x)!=int for x in m[0]+m[1]+r+c) or min(m[0]+m[1])<0:
        raise ValueError('expected integer margins and nonnegative integer sizes')
    if sum(r)!=sum(c):
        raise ValueError('unequal report totals')
    # D = [[t,r0-t],[c0-t,t-delta]]. Each entry lies in [-m,m].
    delta = c[0]-r[1]
    a,b = m[0]
    u,v = m[1]
    lo = max(-a,r[0]-b,c[0]-u,delta-v)
    hi = min(a,r[0]+b,c[0]+u,delta+v)
    if lo>hi:
        raise ValueError('no physical assignment with these sizes and reports')
    # Sum of four negative parts has its minimum between the middle knots.
    t = min(hi,max(lo,sorted([0,r[0],c[0],delta])[1]))
    table = [[t,r[0]-t],[c[0]-t,t-delta]]
    out = dict(interval=[lo,hi],separate=min(r+c)>=0,table=table,
               pairs=sum(max(-x,0) for row in table for x in row))
    if out['separate'] and out['pairs']:
        for i in range(2):
            for j in range(2):
                excess = r[i]-c[1-j]-m[i][j]
                if excess>0:
                    out['cut'] = dict(row=i,column=1-j,capacity=m[i][j],
                                      opposite=[1-i,1-j],excess=excess)
    return out


def reduce_pairs(poly):
    """Unique extension using at most one side per site, equal when V OR W = 1."""
    out = defaultdict(int)
    for (l,r),c in poly.items():
        stack = [(l,r,c)]
        while stack:
            a,b,k = stack.pop()
            common = a&b
            if common:
                i = common&-common
                stack.extend([(a^i,b,k),(a,b^i,k),(a^i,b^i,-k)])
            else:
                out[a,b] += k
    return {key:v for key,v in out.items() if v}


def multiply(terms,w):
    # Subset Möbius inversion of the complete weight table.
    c = list(w)
    step = 1
    while step<len(w):
        for v in range(len(w)):
            if v&step:
                c[v] -= c[v^step]
        step *= 2
    out = defaultdict(int)
    for v,z in enumerate(c):
        if z:
            for (a,b),k in terms.items():
                out[a|v,b] += z*k
    return {key:v for key,v in out.items() if v}


def coefficients(poly,bit):
    sites = lambda a:[i for i,t in enumerate(bit) if a&t]
    return [[number(v),sites(a),sites(b)] for (a,b),v in sorted(poly.items())]


def solve(d,expand=False):
    bit,allow,terms = parse(d)
    n = len(bit)
    size = 1<<n
    word = lambda v:format(v,'0%db'%n)
    weights = vector(d['weights'],n,True) if 'weights' in d else None
    totals = vector(d['totals'],n) if 'totals' in d else None
    if expand and weights is None:
        raise ValueError('--expand requires weights')
    # Right monomials form a basis, so compare coefficients before sampling W.
    tab = []
    for v in range(size):
        row = defaultdict(int)
        for (l,r),k in terms.items():
            if v&l==l:
                row[r] += k
        tab.append({r:k for r,k in row.items() if k})
    graph = [[] for _ in range(size)]
    pinned = {}
    witness = {}
    equations = 0
    for v in range(size):
        for i,t in enumerate(bit):
            if v&t:
                continue
            u = v|t
            for r in sorted(tab[v].keys()|tab[u].keys()):
                if not r&t:
                    continue
                a,b = tab[v].get(r,0),tab[u].get(r,0)
                eq = [word(v),word(u),word(r),number(a),number(b)]
                if weights is not None and weights[v]*a!=weights[u]*b:
                    witness.setdefault(i,eq)
                if allow&t:
                    continue
                equations += 1
                if a*b>0:
                    graph[v].append((u,Fraction(a,b),eq))
                    graph[u].append((v,Fraction(b,a),eq))
                else:
                    if a:
                        pinned.setdefault(v,eq)
                    if b:
                        pinned.setdefault(u,eq)
    rays,blocked = [],[]
    factor = {}
    for root in range(size):
        if root in factor:
            continue
        factor[root] = Fraction(1)
        queue = [root]
        cause = None
        for v in queue:
            if v in pinned and cause is None:
                cause = dict(pin=pinned[v])
            for u,ratio,eq in graph[v]:
                new = factor[v]*ratio
                if u not in factor:
                    factor[u] = new
                    queue.append(u)
                elif factor[u]!=new and cause is None:
                    cause = dict(conflict=eq,at=word(u),assigned=number(factor[u]),
                                 required=number(new))
        if cause:
            blocked.append(dict(states=sorted(map(word,queue)),reason=cause))
            continue
        peak = max(factor[v] for v in queue)
        ray = dict(states={word(v):number(factor[v]/peak) for v in sorted(queue)})
        if totals is not None:
            ray['sum'] = number(sum(totals[v]*factor[v] for v in queue)/peak)
        rays.append(ray)
    out = dict(n=n,equations=equations,dimension=len(rays),rays=rays,blocked=blocked)
    if totals is not None:
        out['maximum'] = number(sum(max(0,rational(r['sum'])) for r in rays))
    if weights is not None:
        sites = sorted(witness)
        out['check'] = dict(collisions=sites,valid=all(allow&bit[i] for i in sites),
                            witnesses={str(i):witness[i] for i in sites})
        if totals is not None:
            out['check']['sum'] = number(sum(w*t for w,t in zip(weights,totals)))
        if expand:
            raw = multiply(terms,weights)
            out['product'] = coefficients(raw,bit)
            out['reduced'] = coefficients(reduce_pairs(raw),bit)
    return out
