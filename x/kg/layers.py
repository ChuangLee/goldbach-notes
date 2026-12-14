"""Signed margins as nested binary cuts. No LP solver is used by the checker."""
from hashlib import sha256
import json


def check_input(p):
    if not isinstance(p,dict) or set(p)!={'mode','m','row','col'} or p['mode']!='margins':
        raise ValueError('expected a signed margins case')
    r,c,m = p['row'],p['col'],p['m']
    if not all(isinstance(x,list) and x for x in (r,c,m)) or len(r)!=len(m) or any(
            not isinstance(t,list) or len(t)!=len(c) for t in m):
        raise ValueError('bad dimensions')
    if (any(type(x)!=int or x<0 for v in [r,c,*m] for x in v) or sum(r)!=sum(c)):
        raise ValueError('need nonnegative integral capacities and balanced nonnegative margins')
    return r,c,m


def identity(p):
    return sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def maxflow(n,edges):
    """Source 0, sink 1. Forward and reverse arcs are stored separately."""
    adj = [[] for _ in range(n)]
    to,left = [],[]
    for u,v,w in edges:
        if w<0:
            raise ValueError('infeasible margins')
        adj[u].append(len(to))
        adj[v].append(len(to)+1)
        to.extend([v,u])
        left.extend([w,0])
    while True:
        parent = [-1]*n
        parent[0] = -2
        queue = [0]
        for u in queue:
            for e in adj[u]:
                v = to[e]
                if left[e] and parent[v]==-1:
                    parent[v] = e
                    queue.append(v)
            if parent[1]!=-1:
                break
        if parent[1]==-1:
            return set(queue),left[1::2]
        path = []
        v = 1
        while v:
            e = parent[v]
            path.append(e)
            v = to[e^1]
        amount = min(left[e] for e in path)
        for e in path:
            left[e] -= amount
            left[e^1] += amount


def network(r,c,m,h):
    """Encode a deficit for each level and a reverse capacity between levels."""
    width = len(r)+len(c)
    top = h*sum(r)+1
    edges = []
    for k in range(h):
        a = 2+k*width
        b = a+len(r)
        edges.extend((0,a+i,x) for i,x in enumerate(r))
        edges.extend((b+j,1,x) for j,x in enumerate(c))
        if k:
            edges.extend((a+i,a+i-width,top) for i in range(width))
        for i,row in enumerate(m):
            for j,x in enumerate(row):
                edges.append((a+i,b+j,x))
                if k:
                    edges.append((b+j,a+i-width,x))
    return 2+h*width,edges


def charge(r,c,m,a,b):
    # Compute the support function directly, independently of the network.
    return (sum(x*y for x,y in zip(a,r))-sum(x*y for x,y in zip(b,c))-
            sum(cap*max(0,a[i]-b[j],b[j]-a[i]-1)
                for i,row in enumerate(m) for j,cap in enumerate(row)))


def breakdown(p,a,b):
    r,c,m = check_input(p)
    out = []
    for t in range(1,max(a+b)+1):
        s = [i for i,v in enumerate(a) if v>=t]
        u = [j for j,v in enumerate(b) if v>=t]
        cut = sum(r[i] for i in s)-sum(c[j] for j in u)-sum(
            m[i][j] for i in s for j,v in enumerate(b) if v<t)
        penalty = sum(m[i][j] for i,v in enumerate(a) if v<t
                      for j,w in enumerate(b) if w>t)
        out.append(dict(rows=s,cols=u,cut=cut,overlap=penalty))
    return out


def fill(r,c,m,a,b):
    # Equality in the pointwise lower bound determines an interval per cell.
    lo,hi = [],[]
    for i,row in enumerate(m):
        low,high = [],[]
        for j,x in enumerate(row):
            w = a[i]-b[j]
            low.append(x if w>0 else 0 if w==0 else -x)
            high.append(x if w>=0 else 0 if w==-1 else -x)
        lo.append(low)
        hi.append(high)
    t = 2+len(r)
    edges = [(0,2+i,x-sum(lo[i])) for i,x in enumerate(r)]
    edges += [(t+j,1,x-sum(row[j] for row in lo)) for j,x in enumerate(c)]
    edges += [(2+i,t+j,x-lo[i][j]) for i,row in enumerate(hi) for j,x in enumerate(row)]
    seen,flow = maxflow(t+len(c),edges)
    if sum(flow[:len(r)])!=sum(r)-sum(map(sum,lo)):
        raise ValueError('infeasible margins')
    it = iter(flow[len(r)+len(c):])
    return [[x+next(it) for x in row] for row in lo]


def verify(p,cert):
    """Check each depth with a cut and a feasible flow, then check joint attainment."""
    r,c,m = check_input(p)
    if not isinstance(cert,dict) or cert.get('input')!=identity(p):
        raise ValueError('wrong layer input')
    levels = cert.get('levels')
    if not isinstance(levels,list) or not 1<=len(levels)<=max(1,min(len(r),len(c))-1):
        raise ValueError('bad certificate depth')
    curve = [0]
    for h,v in enumerate(levels,1):
        if not isinstance(v,dict) or set(v)!={'a','b','flow'}:
            raise ValueError('bad level')
        a,b,f = v['a'],v['b'],v['flow']
        if (not all(isinstance(t,list) for t in (a,b,f)) or len(a)!=len(r)
                or len(b)!=len(c) or any(type(z)!=int or not 0<=z<=h for z in a+b)):
            raise ValueError('bad potential')
        n,arcs = network(r,c,m,h)
        if len(f)!=len(arcs):
            raise ValueError('bad flow length')
        balance = [0]*n
        for z,(i,j,u) in zip(f,arcs):
            if type(z)!=int or not 0<=z<=u:
                raise ValueError('capacity violation')
            balance[i] -= z
            balance[j] += z
        lower = charge(r,c,m,a,b)
        if any(balance[2:]) or lower!=h*sum(r)-balance[1]:
            raise ValueError('cut and flow disagree')
        curve.append(lower)
    table = cert.get('table')
    if (not isinstance(table,list) or len(table)!=len(m) or any(not isinstance(row,list)
            or len(row)!=len(c) or any(type(x)!=int or abs(x)>m[i][j]
            for j,x in enumerate(row)) or sum(row)!=r[i] for i,row in enumerate(table)) or
            list(map(sum,zip(*table)))!=c or sum(max(-x,0) for row in table for x in row)!=curve[-1]):
        raise ValueError('no attaining table')
    gains = [y-x for x,y in zip(curve,curve[1:])]
    if gains[-1]<0 or gains!=sorted(gains,reverse=True):
        raise ValueError('nonconcave depth values')
    parts = breakdown(p,a,b)
    if sum(v['cut']-v['overlap'] for v in parts)!=curve[-1]:
        raise ValueError('nested cuts disagree')
    return dict(curve=curve,gains=gains,depth=curve.index(curve[-1]),binary=curve[1],
                value=curve[-1],extra=curve[-1]-curve[1],parts=parts)


def solve(p):
    r,c,m = check_input(p)
    levels = []
    last = 0
    for h in range(1,max(1,min(len(r),len(c))-1)+1):
        n,edges = network(r,c,m,h)
        seen,flow = maxflow(n,edges)
        width = len(r)+len(c)
        labels = [sum(2+k*width+i in seen for k in range(h)) for i in range(width)]
        a,b = labels[:len(r)],labels[len(r):]
        levels.append(dict(a=a,b=b,flow=flow))
        value = charge(r,c,m,a,b)
        if value==last:
            break
        last = value
    cert = dict(input=identity(p),levels=levels,table=fill(r,c,m,a,b))
    return dict(verified=verify(p,cert),certificate=cert)
