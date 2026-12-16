#!/usr/bin/env python3
"""Sensitivity of the finite 43 face. Exact dual bounds use only the standard library."""
from kuz_lp import *

def face(b,n0,h=0,k=0,reverse=False):
    """Compare d<t+h*u/8 and 6*x-d<2+2*(t+k*u/8)."""
    def hit(p,s):
        u,t=p[0],p[-1]
        x=b-s[-1]
        lo,hi=48*x-16*b-16*t-2*k*u,8*t+h*u
        return any(lo<8*sum(v)<hi for j in range(1,len(s)-1)
                   for v in combinations(s[:-1],j))
    C=[t for t in parts(b,3) if 2*t[-1]<b]
    Q=[t for t in parts(b,4) if 2*t[-1]<b]
    return [{n0+i*len(C)+j:1} for i,q in enumerate(Q) for j,c in enumerate(C)
            if hit(c,q)] if reverse else [
        {n0+i*len(C)+j:1} for i,q in enumerate(Q) for j,c in enumerate(C) if hit(q,c)]

def probe(b):
    n0,size,E,ineq=kuz(b)
    def value(rows):
        return 1+lp(n0,size,E+[rows],ineq,signed=False,cap=False).fun
    base=value([])
    new=face(b,n0)+face(b,n0,reverse=True)
    grid=[[h,k,value(face(b,n0,h,k))] for h,k in
          [(h,h) for h in range(1,9)]+[(8,0)]+[(0,k) for k in (2,3,4,5,6,8)]]
    print(json.dumps(dict(grid=b,base=base,both_original=value(new),cuts_h_k_g=grid,
          both_8=value(face(b,n0,8,8)+face(b,n0,8,8,reverse=True)))),flush=True)

def model(b,kind):
    n0,size,E,ineq=kuz(b)
    assert kind in ('cap2','half')
    if kind=='half':E.append(face(b,n0,4,4))
    return n0,size,E,ineq

def make(b,kind,builder=model):
    n0,size,E,ineq=builder(b,kind)
    res=lp(n0,size,E,ineq,signed=False,cap=kind=='cap2')
    scale=10**12
    def sparse(x):
        return [[i,m] for i,v in enumerate(x) if (m:=round(float(v)*scale))]
    return dict(grid=b,kind=kind,scale=scale,
                y=sparse(max(-v,0.) for v in res.ineqlin.marginals),z=sparse(res.eqlin.marginals))

def check(data,builder=model):
    b,kind,scale=data['grid'],data['kind'],data['scale']
    assert type(scale) is int and scale>0
    n0,size,E,ineq=builder(b,kind)
    y=dict(data['y']);z=dict(data['z'])
    assert all(type(m) is int and m>=0 for m in y.values())
    assert all(type(m) is int for m in z.values())
    it=iter(ineq())
    s,t,O,m=next(it)
    assert len(s)==len(t)==1 and m==1
    rem=[scale*O.get(i,0) for i in range(size)]
    def subtract(row,v):
        if v:
            for i,w in row.items():rem[i]-=v*w
    for i,row in enumerate(r for group in E for r in group):
        subtract(row,z.pop(i,0))
    assert not z
    charge=Fraction(0)
    j=0
    for sign in ([1,-1] if kind=='cap2' else [1]):
        if sign==-1:
            it=iter(ineq());next(it)
        for _,_,r,m in it:
            if not r:continue
            v=y.pop(j,0);j+=1
            if v:
                charge+=m*v
                subtract(r,v*sign)
    assert not y
    # Every coordinate is Gamma(C,C') or Gamma(Q,C). Row C is nonnegative
    # and has total mass nu(C)*sum nu because all V have column sum zero.
    rows=[(b,)]+list(parts(b,2))+list(parts(b,3))+[q for q in parts(b,4) if 2*q[-1]<b]
    mass={t:Fraction(b,prod(t)*prod(factorial(k) for k in Counter(t).values())) for t in rows}
    M=max(m for t,m in mass.items() if len(t)==3 and 2*t[-1]<b)*sum(mass.values())
    err=M*sum(map(abs,rem))/scale
    lower=1-charge/scale-err
    assert lower>0
    return dict(grid=b,kind=kind,variables=size,dual_used=[len(data['y']),len(data['z'])],
                rounding_cost_ceiling_e12=-(-err*10**12//1),g_lower_floor_e9=lower*10**9//1)

if __name__=='__main__':
    loc=Path(__file__).with_suffix('.dual.json')
    if '--probe' in sys.argv:
        for arg in sys.argv[2:]:probe(int(arg))
    else:
        if '--make' in sys.argv:
            data=[make(int(arg),kind) for arg in sys.argv[2:] for kind in ('cap2','half')]
            res=[check(x) for x in data]
            Path(loc.name).write_text(json.dumps(data,separators=(',',':'))+'\n')
        else:res=[check(x) for x in json.loads(loc.read_text())]
        print(json.dumps(res,indent=2))
