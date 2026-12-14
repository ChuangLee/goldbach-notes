"""Signed cells with public exclusions. Only integer margins pass the solver boundary.

A cell with v forced doubles (both endpoints composite) and u unmarked
addresses permits -u <= E=D-v <= m-v. Its least pair count is (-E)+.
The directed costs are 0 forward and 1 backward. A nested sequence of
binary cuts certifies the answer independently of the augmenting paths.
"""
from itertools import product


def checked(p):
    if not isinstance(p,dict) or set(p)!={'m','row','col','closed','open'}:
        raise ValueError('need m, row, col, closed and open')
    r,c=p['row'],p['col']
    if not all(isinstance(s,list) and s and all(type(v)==int for v in s) for s in (r,c)):
        raise ValueError('need nonempty integer margins')
    if sum(r)!=sum(c):
        raise ValueError('unequal totals')
    a,b=len(r),len(c)
    m,v,u=p['m'],p['closed'],p['open']
    for t in m,v,u:
        if not isinstance(t,list) or len(t)!=a or any(
                not isinstance(row,list) or len(row)!=b or
                any(type(z)!=int or z<0 for z in row) for row in t):
            raise ValueError('invalid capacity table')
    A=[[x-y for x,y in zip(mm,vv)] for mm,vv in zip(m,v)]
    if any(x<y for aa,uu in zip(A,u) for x,y in zip(aa,uu)):
        raise ValueError('public classes overlap or exceed capacity')
    return ([x-sum(y) for x,y in zip(r,v)],[x-sum(y) for x,y in zip(c,zip(*v))],A,u)


def plain(p):
    if not isinstance(p,dict) or p.get('mode','margins')!='margins' or \
            not {'m','row','col'}<=p.keys() or set(p)-{'mode','m','row','col'}:
        raise ValueError('need ordinary margins without masks')
    return dict(m=p['m'],row=p['row'],col=p['col'],open=p['m'],
                closed=[[0]*len(p['col']) for _ in p['row']])


def forget(p):
    checked(p)
    return dict(mode='margins',m=p['m'],row=p['row'],col=p['col'])


def _flow(r,c,A,B):
    """Integral shortest augmentations, then independent residual distances."""
    a,b=len(r),len(c)
    n=a+b
    s,t=n,n+1
    arcs=[]
    def add(i,j,size,cost):
        arcs.extend(([i,j,size,cost],[j,i,0,-cost]))
    for i,j in product(range(a),range(b)):
        add(i,a+j,A[i][j],0)
        add(a+j,i,B[i][j],1)
    core=len(arcs)
    need=0
    for i,x in enumerate(r+[-y for y in c]):
        if x>0:
            add(s,i,x,0)
            need+=x
        elif x<0:
            add(i,t,-x,0)

    def paths(edges,dist):
        prev=[None]*len(dist)
        for _ in dist:
            changed=False
            for k,(i,j,cap,w) in enumerate(edges):
                if cap and dist[i] is not None and (dist[j] is None or dist[j]>dist[i]+w):
                    dist[j],prev[j]=dist[i]+w,k
                    changed=True
            if not changed:
                return prev,dist
        raise ArithmeticError('negative residual cycle')

    while need:
        prev,_=paths(arcs,[None]*n+[0,None])
        if prev[t] is None:
            raise ValueError('no common signed assignment')
        j=t
        path=[]
        while j!=s:
            k=prev[j]
            path.append(k)
            j=arcs[k][0]
        f=min(arcs[k][2] for k in path)
        for k in path:
            arcs[k][2]-=f
            arcs[k^1][2]+=f
        need-=f
    x=[arcs[k+1][2]-arcs[k+3][2] for k in range(0,core,4)]
    _,dist=paths(arcs[:core],[0]*n)
    return [x[k:k+b] for k in range(0,a*b,b)],[-d for d in dist]


def binary(r,c,A):
    """Optimize T column by column for a fixed S. Used on small panels only."""
    if len(r)>14:
        raise ValueError('binary enumeration limited to 14 rows')
    return max(sum(x*y for x,y in zip(s,r))-
               sum(min(v,sum(x*y for x,y in zip(s,col))) for v,col in zip(c,zip(*A)))
               for s in product((0,1),repeat=len(r)))


def _cuts(r,c,A,B,levels):
    a,b=len(r),len(c)
    last=set(range(a))
    prior=set(range(b))
    out=[]
    for k,(s,t) in enumerate(levels):
        if not s<=last or not t<=prior or (k and (s==last or t==prior)):
            raise ValueError('need strictly nested levels')
        gain=sum(r[i] for i in s)-sum(c[j] for j in t)
        gain-=sum(A[i][j] for i in s for j in range(b) if j not in t)
        fee=sum(B[i][j] for i in range(a) if i not in last for j in t)
        out.append(dict(rows=sorted(s),cols=sorted(t),cut=gain,fee=fee))
        last,prior=s,t
    return out


def _compress(r,c,A,B,dist):
    a,b=len(r),len(c)
    levels=[]
    for k in range(1,max(dist)+1):
        s={i for i in range(a) if dist[i]>=k}
        t={j for j in range(b) if dist[a+j]>=k}
        if levels and s==levels[-1][0]:
            continue
        if levels and t==levels[-1][1]:
            levels.pop()
        levels.append((s,t))
    return _cuts(r,c,A,B,levels)


def verify(p,cert):
    """Check a signed primal and the nested-cut expression without optimizing."""
    r,c,A,B=checked(p)
    a,b=len(r),len(c)
    if not isinstance(cert,dict) or set(cert)!={'residual','levels','value'}:
        raise ValueError('invalid certificate')
    x=cert['residual']
    if not isinstance(x,list) or len(x)!=a or any(
            not isinstance(row,list) or len(row)!=b or
            any(type(v)!=int or not -B[i][j]<=v<=A[i][j] for j,v in enumerate(row))
            for i,row in enumerate(x)):
        raise ValueError('bad primal shape or capacity')
    if list(map(sum,x))!=r or list(map(sum,zip(*x)))!=c:
        raise ValueError('bad primal margins')
    raw=cert['levels']
    if not isinstance(raw,list) or len(raw)>min(a,b):
        raise ValueError('bad level count')
    levels=[]
    for d in raw:
        if not isinstance(d,dict) or any(not isinstance(d.get(k),list) or
                any(type(i)!=int for i in d[k]) for k in ('rows','cols')) or \
                any(type(d.get(k))!=int for k in ('cut','fee')):
            raise ValueError('invalid cut record')
        levels.append((set(d['rows']),set(d['cols'])))
    if _cuts(r,c,A,B,levels)!=raw:
        raise ValueError('incorrect cut or fee')
    value=sum(max(-v,0) for row in x for v in row)
    if type(cert['value'])!=int or cert['value']!=value or \
            sum(d['cut']-d['fee'] for d in raw)!=value:
        raise ValueError('duality gap')
    return value


def solve(p):
    r,c,A,B=checked(p)
    x,y=_flow(r,c,A,B)
    out=dict(residual=x,levels=_compress(r,c,A,B,y),
             value=sum(max(-v,0) for row in x for v in row))
    verify(p,out)
    return out


def path(p):
    """Describe the whole fiber of an adjacent table with at most one chord."""
    r,c,A,B=checked(p)
    d=len(r)
    if d<3 or len(c)!=d or any(A[i][j] and i-j not in (0,1) and (i,j)!=(d-1,0)
                               for i,j in product(range(d),repeat=2)):
        raise ValueError('need square adjacent support plus optional last-to-first link')
    # K[k] is the ordinary lower edge plus the link, by prefix conservation.
    K=[sum(c[:k])-sum(r[:k]) for k in range(1,d)]
    intercept=[[0]*d for _ in range(d)]
    slope=[[0]*d for _ in range(d)]
    slope[-1][0]=1
    for k,v in enumerate(K):
        intercept[k+1][k]=v
        slope[k+1][k]=-1
    lo,hi=-B[-1][0],A[-1][0]
    for i in range(d):
        intercept[i][i]=r[i]-sum(intercept[i])
        slope[i][i]=-sum(slope[i])
        for j in range(d):
            w,z=intercept[i][j],slope[i][j]
            if z:
                ends=[(-B[i][j]-w)*z,(A[i][j]-w)*z]
                lo,hi=max(lo,min(ends)),min(hi,max(ends))
            elif not -B[i][j]<=w<=A[i][j]:
                raise ValueError('infeasible fixed cell')
    if lo>hi:
        raise ValueError('empty chord interval')
    def at(t):
        return [[x+t*y for x,y in zip(v,w)] for v,w in zip(intercept,slope)]
    def value(t):
        return sum(max(0,-x) for row in at(t) for x in row)
    # Each +1 slope contributes a decreasing hinge, each -1 an increasing hinge.
    # Negative constant cells are retained in value even on general input.
    knots=sorted(-intercept[i][j]*slope[i][j] for i,j in product(range(d),repeat=2)
                 if slope[i][j])
    down=sum(x==1 for row in slope for x in row)
    t=min(hi,max(lo,knots[down-1]))
    return dict(K=K,interval=[lo,hi],at=t,value=value(t),maximum=max(value(lo),value(hi)),
                ends=[at(lo),at(hi)],moving=sum(abs(v) for row in slope for v in row) if lo<hi else 0)

def inspect_support(p,cert):
    """Residual moves on distinct cells. Never count a reversal on the same arc."""
    verify(p,cert)
    r,c,A,B=checked(p)
    a,b=len(r),len(c)
    adj=[[] for _ in range(a+b)]
    x=cert['residual']
    for i,j in product(range(a),range(b)):
        if x[i][j]<A[i][j]:
            adj[i].append(a+j)
        if x[i][j]>-B[i][j]:
            adj[a+j].append(i)
    flexible=set()
    for u,row in enumerate(adj):
        for v in row:
            queue=[v]
            seen={v}
            for k in queue:
                for h in adj[k]:
                    if (k==v and h==u) or h in seen:
                        continue
                    seen.add(h)
                    queue.append(h)
            if u in seen:
                flexible.add((min(u,v),max(u,v)-a))
    # Dimension of the affine hull of the interval-constrained flow polytope.
    parent=list(range(a+b))
    def root(k):
        while k!=parent[k]:
            k=parent[k]
        return k
    dim=0
    for i,j in sorted(flexible):
        u,v=root(i),root(a+j)
        if u==v:
            dim+=1
        else:
            parent[u]=v
    return dict(dimension=dim,movable=[list(x) for x in sorted(flexible)],
                open_floor=min(map(min,B)),active_floor=min(map(min,A)),
                raw_floor=min(map(min,p['m'])))
