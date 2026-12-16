"""Synthesize and verify a single separating observation and a matching zero world.
Default replay uses integers and rational arithmetic. Only --make needs SciPy.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import json
from math import factorial, prod
from pathlib import Path
import sys
from licht93 import parts, licht, echelon, dot

BASE=Path(__file__).parent
CERT=BASE/'price93.cert.json'
S=10**17

def add(x,row,k):
    if not k: return
    for j,v in row.items():
        a=x.get(j,0)+k*v
        if a:x[j]=a
        elif j in x:del x[j]

class Quotient:
    """Original unknowns are rows of the extension T. Remaining free variables index its columns."""
    def __init__(self,n,eq):
        for p in echelon(eq):pass
        free=[j for j in range(n) if j not in p]
        self.free=free
        self.T=T=[{} for _ in range(n)]
        for i,j in enumerate(free):
            T[j]={i:1}
        for j,row in sorted(p.items()):
            den=row[j]
            for k,x in row.items():
                if k!=j:
                    assert k<j
                    add(T[j],T[k],-x//den if not x%den else F(-x,den))
    def project(self,row):
        out={}
        for i,v in row.items():add(out,self.T[i],v)
        return out
    def extend(self,v):
        return [dot(r,v) for r in self.T]

def sparse(v):
    return [[i,w] for i,x in enumerate(v) if (w:=round(float(x)*S))]
def values(l,n):
    out=[0]*n
    k=-1
    for i,v in l:
        assert type(i) is int and k<i<n and type(v) is int
        out[i]=v;k=i
    return out

class Price:
    """O, L, m, T, U define the task. No target signs from the primal enter the proposed observation."""
    def __init__(self,b):
        self.b=b
        n0,n,E,ineq=licht(b)
        self.eq=E[:12]
        self.n=n
        self.R=R=Quotient(n,self.eq)
        self.k=len(R.free)
        it=iter(ineq());s,t,o,m=next(it)
        assert len(s)==len(t)==1 and m==1
        self.orig=o
        self.O=R.project(o)
        self.L=[];self.m=[]
        self.rows=[]
        for s,t,r,m in it:
            if r and (a:=R.project(r)):
                self.L.append(a);self.m.append(m)
                self.rows.append((s,t,r))
        C=[t for t in parts(b,3) if 2*t[-1]<b]
        Q=[t for t in parts(b,4) if 2*t[-1]<b]
        def mass(t):return F(b,prod(t)*prod(factorial(z) for z in Counter(t).values()))
        self.addr={n0+i*len(C)+j:(q,c) for i,q in enumerate(Q) for j,c in enumerate(C)}
        self.mass=[mass(C[0])]*n
        for j,(q,c) in self.addr.items():self.mass[j]=mass(q)*mass(c)
        self.probes=[]
        for g in E[12:14]:
            assert all(len(r)==1 and list(r.values())==[1] and next(iter(r)) in self.addr for r in g)
            self.probes.append(set(next(iter(r)) for r in g if R.T[next(iter(r))]))
        self.new=sorted(set.union(*self.probes))
        self.F=[R.T[i] for i in self.new]
        self.w=[self.mass[i] for i in self.new]
        # A universal box for all coordinates z (each is a C-row entry).
        keys=[(b,)]+list(parts(b,2))+list(parts(b,3))+Q
        self.M=max(map(mass,C))*sum(map(mass,keys))

    def solve(self,mode):
        import numpy as np
        from scipy.optimize import linprog
        from scipy.sparse import csr_matrix
        assert mode in ('tv','relative','aggregate','fwd','rev')
        k=self.k
        tv=mode!='relative'
        rows=[{j:-x for j,x in r.items()} for r in self.L]+[self.O.copy()]
        rhs=list(self.m)+[-1]
        probes=list(zip(self.new,self.F,self.w))
        if mode=='aggregate':
            h={}
            for _,f,_ in probes:add(h,f,1)
            probes=[(-1,h,1)]
        elif mode in ('fwd','rev'):
            p=self.probes[mode=='rev']
            probes=[t for t in probes if t[0] in p]
        for i,(_,r,w) in enumerate(probes):
            for sign in (1,-1):
                y={j:sign*v for j,v in r.items()}
                y[k+i if tv else k]=-1 if tv else -w
                rows.append(y);rhs.append(0)
        n=len(probes) if tv else 1
        a=[];ind=[];off=[0]
        for r in rows:
            ind.extend(r.keys());a.extend(r.values());off.append(len(a))
        mat=csr_matrix((np.array(a,dtype=float),ind,off),shape=(len(rows),k+n))
        sol=linprog([0.]*k+[1.]*n,A_ub=mat,b_ub=np.array(rhs,dtype=float),
             bounds=[(None,None)]*k+[(0,None)]*n,method='highs-ipm',
             options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10,'ipm_optimality_tolerance':1e-11})
        assert sol.success,sol.message
        if mode not in ('tv','relative'):return sol.fun
        lam=-sol.ineqlin.marginals
        y=lam[:len(self.m)];t=lam[len(self.m)]
        u=lam[len(self.m)+1:]
        return dict(grid=self.b,mode=mode,v=sparse(sol.x[:k]),y=sparse(np.maximum(y,0)),
            tau=round(t*S),c=sparse(u[::2]-u[1::2]))

    def interior(self):
        # A strictly positive old observer counterexample, independent of the solver.
        d=next(x for x in json.loads((BASE/'kuz_lp.weights.json').read_text()) if x['grid']==self.b)
        a=values(d['vector'],self.n)
        v=[a[j] for j in self.R.free]
        assert self.R.extend(v)==a
        m=-dot(self.O,v)
        assert m>0
        return [F(x,m) for x in v]

    def check(self,d):
        mode=d['mode']; tv=mode=='tv'
        assert mode in ('tv','relative') and d['grid']==self.b
        t=d['tau'];assert type(t) is int and t>0
        c=values(d['c'],len(self.new));y=values(d['y'],len(self.m))
        assert min(y)>=0
        res={}
        add(res,self.O,t)
        for r,v in zip(self.L,y):add(res,r,-v)
        for f,v in zip(self.F,c):add(res,f,v)
        gap=t-sum(m*v for m,v in zip(self.m,y))-self.M*sum(map(abs,res.values()))
        norm=max(map(abs,c)) if tv else sum(abs(x)*m for x,m in zip(c,self.w))
        assert gap>0 and norm>0
        # For every old-feasible z: tau*g + c.Fz >= gap.
        lower=F(gap,norm)
        # Construct a nonnegative rational zero world from the solver's proposed free coordinates.
        v=values(d['v'],self.k);a=-dot(self.O,v);assert a>0
        v=[F(x,a) for x in v]
        mid=self.interior()
        eps=F(0)
        for r,m in zip(self.L,self.m):
            sl=m+dot(r,v);sm=m+dot(r,mid)
            assert sm>0
            if sl<0:eps=max(eps,-sl/(sm-sl))
        v=[(1-eps)*x+eps*x0 for x,x0 in zip(v,mid)]
        z=self.R.extend(v)
        assert dot(self.orig,z)==-1
        assert all(dot(row,z)==0 for g in self.eq for row in g)
        # Verify all original inequalities, including rows removed by projection.
        for s,u,r,m in licht(self.b)[3]():assert dot(r,z)+m>=0
        upper=sum(abs(z[i]) for i in self.new) if tv else max(abs(z[i])/w for i,w in zip(self.new,self.w))
        assert 0<lower<=upper and upper-lower<F(1,10**8),(float(lower),float(upper))
        hot=sorted(((abs(z[k]*v),k,v) for k,v in zip(self.new,c) if v),reverse=True)[:3]
        return dict(grid=self.b,mode=mode,variables=self.n,free=self.k,
              probes=len(self.new),paid=sum(bool(x) for x in c),
              signs=[sum(x>0 for x in c),sum(x<0 for x in c)],
              floor_1e10=lower*10**10//1,ceil_1e10=-(-upper*10**10//1),
              floor_g_if_zero_1e10=F(gap,t)*10**10//1,
              touch=[[*self.addr[i],v] for _,i,v in hot])

if __name__=='__main__':
    if '--make' in sys.argv:
        data=[]
        for b in map(int,sys.argv[2:]):
            t=Price(b)
            for mode in ('tv','relative'):
                d=t.solve(mode);data.append(d)
                print(t.check(d),file=sys.stderr,flush=True)
        CERT.write_text(json.dumps(data,separators=(',',':'))+'\n')
    elif '--drop' in sys.argv:
        for b in map(int,sys.argv[2:]):
            t=Price(b)
            print(json.dumps(dict(grid=b,**{m:t.solve(m) for m in ('aggregate','fwd','rev')})))
        sys.exit()
    cache={}
    out=[]
    for d in json.loads(CERT.read_text()):
        if d['grid'] not in cache:cache[d['grid']]=Price(d['grid'])
        out.append(cache[d['grid']].check(d))
    print(json.dumps(out,indent=2))
