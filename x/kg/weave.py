"""Small integer language for discovering a shared binary read on paired divisors.

The synthesizer sees sorted integers only. It never accepts a target coloring.
Every inconsistent linear system returns a subset of equations summing to 0=1.
"""
from collections import Counter, defaultdict, deque
from math import isqrt
import re


def parse(word):
    # & ties one residue table across several choices of stripped factor.
    match = re.fullmatch(r'([1-9]\d*(?:&[1-9]\d*)*)/%([1-9]\d*)\.\.([1-9]\d*)/\^([1-9]\d*)?',word)
    if not match:
        raise ValueError('expected e.g. 3&33/%1..256/^')
    factors = tuple(int(k) for k in match[1].split('&'))
    lo, hi = int(match[2]), int(match[3])
    if len(set(factors))!=len(factors) or not lo<=hi:
        raise ValueError('repeated factor or empty modulus range')
    return factors, range(lo,hi+1), int(match[4] or '1')


def pairs(rows, bound, factors):
    """Forward view. Keep both divisors in range, exactly once per unordered pair."""
    if (type(bound)!=int or bound<1 or not rows or any(type(n)!=int or n<1 for n in rows)
            or len(set(rows))!=len(rows)):
        raise ValueError('expected distinct positive integer rows and a positive bound')
    edges = []
    for a in factors:
        for i,n in enumerate(rows):
            if n%a:
                raise ValueError('factor must divide every row')
            w = n//a
            for d in range((w+bound-1)//bound,isqrt(w)+1):
                if w%d==0:
                    edges.append((a,i,d,w//d))
    return edges


def blind(edges, factors, count):
    """Reverse view. Equal one-end histograms force opposite bits at degree two."""
    cells = defaultdict(list)
    covered = set()
    for a,i,d,e in edges:
        covered.add((a,i))
        for t in (d,e):
            cells[a,t].append(i)
    absent = [[a,i] for a in factors for i in range(count) if (a,i) not in covered]
    wrong = [[a,t,len(ids)] for (a,t),ids in sorted(cells.items()) if len(ids)!=2]
    if absent or wrong:
        return dict(absent=absent, degree=wrong)
    return [(1<<i ^ 1<<j,1) for _,(i,j) in sorted(cells.items())]


def equations(edges, count, m):
    # Use dense indices for occupied residues only. Equal endpoints cancel.
    residues = sorted({t%m for _,_,d,e in edges for t in (d,e)})
    bit = {r:1<<(count+i) for i,r in enumerate(residues)}
    return [(1<<i ^ bit[d%m] ^ bit[e%m],0) for _,i,d,e in edges], residues


def positions(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits ^= low


def solve(system, count):
    """Eliminate residue variables before row variables. Track dependency witnesses."""
    pivots = {}
    for j,(bits,rhs) in enumerate(system):
        origin = 1<<j
        while bits:
            p = bits.bit_length()-1
            if p not in pivots:
                pivots[p] = bits,rhs,origin
                break
            b,c,w = pivots[p]
            bits,rhs,origin = bits^b,rhs^c,origin^w
        if not bits and rhs:
            return dict(conflict=list(positions(origin)))
    # Set free variables to zero for a representative. Keep the projected
    # dimension separately, since many different g's yield identical row bits.
    solution = 0
    for p,(b,c,_) in sorted(pivots.items()):
        solution |= (c ^ (bin(b & solution).count('1') & 1)) << p
    mask = (1<<count)-1
    out = dict(free=count-sum(p<count for p in pivots), rank=len(pivots),
               ones=list(positions(solution & mask)), g=list(positions(solution>>count)))
    if 0 in pivots:
        out['anchor'] = list(positions(pivots[0][2]))
    return out


def short_cycle(edges, m, minimum):
    """Shortest odd closed walk below minimum, via the two-sheet cover."""
    if minimum<=1:
        return None
    graph = defaultdict(set)
    for _,_,u,v in edges:
        graph[u%m].add(v%m)
        graph[v%m].add(u%m)
    best = None
    for v in sorted(graph):
        source = (v,0)
        queue = deque([(source,0)])
        pred = {source:None}
        while queue:
            u,depth = queue.popleft()
            if depth+1>=minimum:
                break
            for w in sorted(graph[u[0]]):
                t = (w,1-u[1])
                if t in pred:
                    continue
                pred[t] = u
                if t==(v,1):
                    best = []
                    while t is not None:
                        best.append(t[0])
                        t = pred[t]
                    minimum = len(best)-1
                    break
                queue.append((t,depth+1))
    return best


def synthesize(data, word, trace=False):
    if set(data)!={'rows','bound'} or not isinstance(data['rows'],list):
        raise ValueError('provide only rows and bound')
    factors, moduli, minimum = parse(word)
    rows = sorted(data['rows'])
    n = len(rows)
    edges = pairs(rows,data['bound'],factors)
    conditions = blind(edges,factors,n)
    out = dict(word=word, rows=rows, bound=data['bound'], pairs=len(edges))
    if isinstance(conditions,dict):
        return dict(out,unsupported=conditions)
    base = solve(conditions,n)
    if 'conflict' in base:
        return dict(out,blind_conflict=base['conflict'])
    out.update(cells=len(conditions),blind_free=base['free'],signatures={})
    rejects, short = {}, {}
    for m in moduli:
        extra,residues = equations(edges,n,m)
        candidate = solve(conditions+extra,n)
        if 'conflict' in candidate:
            rejects[str(m)] = candidate['conflict']
            continue
        cycle = short_cycle(edges,m,minimum)
        if cycle:
            short[str(m)] = cycle
            continue
        candidate.update(m=m, g=[residues[j] for j in candidate['g']])
        if 'first' not in out:
            out['first'] = candidate
        if candidate['free']==0 and 'forced' not in out:
            out['forced'] = candidate
        if base['free']!=1:
            if 'forced' in out:
                break
            continue
        # A connected two-colouring problem has exactly two orientations.
        # Search for a reversal and an ambiguous model before stopping.
        signal = 'both' if candidate['free'] else str(int(0 in candidate['ones']))
        out['signatures'].setdefault(signal,candidate)
        if len(out['signatures'])==3:
            break
    out.update(rejected=len(rejects),short=short)
    if trace:
        out['witnesses'] = rejects
    return out


def verify(result):
    """Check all negative certificates and replay the representative directly."""
    factors, _, minimum = parse(result['word'])
    rows = result['rows']
    edges = pairs(rows,result['bound'],factors)
    constraints = blind(edges,factors,len(rows))
    if isinstance(constraints,dict):
        return result.get('unsupported')==constraints
    def derives(system, ids, expected):
        bits = rhs = 0
        for j in ids:
            if type(j)!=int or not 0<=j<len(system):
                return False
            b,c = system[j]
            bits ^= b
            rhs ^= c
        return (bits,rhs)==expected
    if 'blind_conflict' in result:
        return derives(constraints,result['blind_conflict'],(0,1))
    for key,ids in result.get('witnesses',{}).items():
        extra,_ = equations(edges,len(rows),int(key))
        if not derives(constraints+extra,ids,(0,1)):
            return False
    for key,walk in result['short'].items():
        m = int(key)
        graph = {tuple(sorted((d%m,e%m))) for _,_,d,e in edges}
        if (len(walk)%2 or len(walk)-1>=minimum or walk[0]!=walk[-1] or
                any(tuple(sorted(pair)) not in graph for pair in zip(walk,walk[1:]))):
            return False
    readings = [result[k] for k in ('first','forced') if k in result]
    for c in readings+list(result['signatures'].values()):
        m, bits, ones = c['m'], set(c['g']), set(c['ones'])
        if 'anchor' in c:
            extra,_ = equations(edges,len(rows),m)
            if not derives(constraints+extra,c['anchor'],(1,int(0 in ones))):
                return False
        counts = Counter()
        for a,i,d,e in edges:
            if ((d%m in bits) ^ (e%m in bits)) != (i in ones):
                return False
            for t in (d,e):
                counts[a,t] += -1 if i in ones else 1
        if any(counts.values()):
            return False
    # Recompute the minima and nullities, not just membership of this solution.
    return synthesize(dict(rows=rows,bound=result['bound']),result['word'],
                      trace='witnesses' in result)==result
