"""Finite pointwise cone, primitive-coordinate accounting and maximin LP."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import math
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, bmat, eye
from pred import rosser, pruned, wheel, iroot, level


def atoms(cfg):
    classes, a, b, u, ts = cfg
    out = [('one',)]
    if u and 'I' in classes:
        out += [('wheel',a), ('L',a), ('U',a), ('BL',a), ('BU',a)]
    if 'T' in classes:
        out += [('lambda',)]
        if u and b:
            h = min(a,b)
            out += [('wheel',h), ('twheel',h)]
            for parity in (-1,1):
                out += [('PL',h,parity), ('PU',h,parity), ('PBL',h,parity), ('PBU',h,parity)]
    if 'D' in classes:
        out.extend(('D',u,t) for t in ts)
    if 'rawD' in classes:
        out.extend(('D',0,t) for t in ts)
    out.extend(('C',u,k) for k in (2,3,4) if f'C{k}' in classes and k<u)
    if 'tau' in classes:
        # tau=0 indicator is redundant at zero error, but its cost differs
        # from 1 minus three separately estimated indicators.
        out.extend(('tau',j) for j in range(5))
    return list(dict.fromkeys(out))


BRACKETS = {'L','U','BL','BU','PL','PU','PBL','PBU'}


@lru_cache(maxsize=None)
def tau_states(k):
    # Products (e+1) mod 4 over additive partitions of Omega. Bus 26
    # supplies the prime cell. Enumerating possible exponent profiles uses no prime tape.
    if k==1:
        return ((1,2),)
    def parts(n, maximum, acc):
        if n == 0:
            yield acc % 4
        for e in range(min(n,maximum),0,-1):
            yield from parts(n-e,e,acc*(e+1)%4)
    return ((1,0),) + tuple((0,r) for r in sorted(set(parts(k-2,k,3)) | {
        a for e in range(3,k+1) for a in parts(k-e,e,e+1)}))


def cell_value(atom, r, wi, wt, parity, k, sf, tau, raw, a):
    tag, *arg = atom
    if tag=='one': return 1
    if tag=='lambda': return parity
    if tag=='wheel': return wi if arg[0]==a else wt
    if tag=='twheel': return parity*(wi if arg[0]==a else wt)
    if tag in BRACKETS:
        value = r * (tag[0]!='P' or parity==arg[1])
        return -value if tag.endswith('U') else value
    if tag=='D':
        u,t = arg
        if u and not r: return 0
        return raw[t] if k is None else (-Q(t))**k
    if tag=='C': return int(r and k==arg[1])
    if tag=='tau': return sf if arg[0]==0 else int(tau==arg[0]-1)
    raise KeyError(atom)


@lru_cache(maxsize=256)
def cell_table(at, a, b, u):
    raw_ts = sorted({x[2] for x in at if x[0]=='D' and x[1]==0})
    use_tau = ('tau',0) in at
    K = max(12 if raw_ts else 4,u-1)
    masks = [(r,wi,wt) for r,wi,wt in product((0,1),repeat=3)
             if r<=wi<=wt and (a!=b or wi==wt)]
    rows = set()
    def add(r,wi,wt,k,par,t,raw):
        rows.add(tuple(cell_value(x,r,wi,wt,par,k,*t,raw,a) for x in at)+(int(k==1),))
    for r,wi,wt in masks:
        for k in range(1,(u-1 if r and u else K)+1):
            for t in (tau_states(k) if use_tau else ((0,0),)):
                add(r,wi,wt,k,(-1)**k,t,{})
        if r and u: continue
        for parity in (-1,1):
            first = K+1 if (-1)**(K+1)==parity else K+2
            ends = [(parity,) if t=='1' else (0,parity*Q(t)**first) for t in raw_ts]
            for vals in product(*ends):
                for t in (((1,0),(0,0),(0,1),(0,2),(0,3)) if use_tau else ((0,0),)):
                    add(r,wi,wt,None,parity,t,dict(zip(raw_ts,vals)))
    return tuple(sorted(rows))


def expand(atom, z, levels, local):
    tag,*arg = atom
    if tag=='one': return ((('I',1),1),)
    if tag=='lambda' or atom==('D',0,'1'): return ((('T',1),1),)
    if tag in ('D','C','tau'): return ((atom,1),)
    D = levels[arg[0]]
    if tag in ('wheel','twheel'):
        terms = wheel(z,D)
    elif 'B' in tag:
        terms = pruned(z,D,tag.endswith('U'),local)
    else:
        terms = rosser(z,D,tag.endswith('U'))
    if tag[0]=='P':
        half = -.5 if tag.endswith('U') else .5
        return tuple(v for d,mu in terms for v in ((('I',d),half*mu),(('T',d),half*mu*arg[1])))
    group = 'T' if tag=='twheel' else 'I'
    sign = -1 if tag.endswith('U') else 1
    return tuple(((group,d),sign*mu) for d,mu in terms)


def coefficient_map(at, x, n, u):
    levels = {p:level(n,p) for p in (0,1,2,3,4,5)}
    z = iroot(n,u) if u else 1
    out = {}
    for atom,c in zip(at,x):
        if c:
            for key,mu in expand(atom,z,levels,math.gcd(n,30030)):
                out[key] = out.get(key,0) + c*Q(mu)
    return {k:v for k,v in out.items() if v}


class Program:
    def __init__(self, cfg, data):
        self.cfg = cfg
        classes,a,b,u,ts = cfg
        self.at = atoms(cfg); at = self.at; h=len(at)
        self.rational = cell_table(tuple(at), a, min(a,b) if b is not None else -1, u)
        tab=np.array(self.rational,dtype=float)
        self.V,self.y = tab[:,:-1],tab[:,-1]
        # Compile each level pattern once. Equal row forms share an absolute-value variable.
        # Each underlying primitive retains its own |observed sum| before grouping.
        by_level = {}; forms = {}; scales = []; pos = np.zeros((data.n,h))
        needed = sorted({x[1] for x in at if x[0] in BRACKETS|{'wheel','twheel'}})
        sums = {}
        for i in range(data.n):
            z = data.zs[u][i] if u else 1
            lev = tuple(data.levels[p][i] for p in needed)
            local = math.gcd(data.ns[i],30030)
            hashkey = (z,lev,local)
            if hashkey not in by_level:
                coords = {}
                for j,atom in enumerate(at):
                    for key,val in expand(atom,z,dict(zip(needed,lev)),local):
                        coords.setdefault(key,np.zeros(h))[j] += val
                compiled=[]
                for key,v in coords.items():
                    ident = None
                    if key[0]!='I':
                        sgn = np.sign(v[np.flatnonzero(v)[0]])
                        ident=forms.setdefault(tuple(sgn*v),len(forms))
                    if key not in sums: sums[key]=data.sums(key)/data.pi
                    compiled.append((sums[key],v,ident))
                by_level[hashkey]=compiled
            costs={}
            for col,v,ident in by_level[hashkey]:
                pos[i] += col[i]*v
                if ident is not None: costs[ident]=costs.get(ident,0)+abs(col[i])
            scales.append(costs)
        F=np.array(list(forms),dtype=float).reshape(-1,h)
        E=np.zeros((data.n,len(F)))
        for i,row in enumerate(scales):
            for j,c in row.items(): E[i,j]=c
        self.T,self.F,self.E = pos,F,E
        self.bounds = [(0,None) if x[0] in BRACKETS else (None,None) for x in at]
        self.n=data.n
        self.sV,self.sF,self.sE,self.sT=map(csr_matrix,(self.V,F,E,pos))
        self.neg_eye=-eye(len(F),format='csr'); self.ones=csr_matrix(np.ones((self.n,1)))

    def solve(self,delta):
        h=len(self.at)
        if delta==0:
            A=bmat([[self.sV,None],[-self.sT,self.ones]],format='csr')
            rhs=np.r_[self.y,np.zeros(self.n)]; bounds=self.bounds+[(None,None)]
        else:
            A=bmat([[self.sV,None,None],[self.sF,self.neg_eye,None],[-self.sF,self.neg_eye,None],[-self.sT,delta*self.sE,self.ones]],format='csr')
            rhs=np.r_[self.y,np.zeros(2*len(self.F)+self.n)]
            bounds=self.bounds+[(0,None)]*len(self.F)+[(None,None)]
        obj=np.zeros(len(bounds)); obj[-1]=-1
        sol=linprog(obj,A_ub=A,b_ub=rhs,bounds=bounds,method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not sol.success: raise RuntimeError((self.cfg,delta,sol.message))
        return sol.x[:h],sol.x[-1]

    def scores(self, x):
        x=np.asarray(x,dtype=float); gain=self.T @ x; cost=self.E @ abs(self.F @ x)
        ratio=np.divide(gain,cost,out=np.where(gain>0,np.inf,0.),where=cost>1e-14)
        return gain,cost,ratio

    def certify(self,x):
        coeff=[Q(float(c)).limit_denominator(10**7) if abs(c)>1e-11 else Q(0) for c in x]
        # One exact intercept repair for the whole cone and all N.
        live=[(j,c) for j,c in enumerate(coeff) if c]
        spill=max([0]+[sum((c*r[j] for j,c in live),Q(0))-r[-1] for r in self.rational])
        coeff[0]-=spill
        return coeff

    def fit(self):
        x,m = self.solve(0)
        if m < 1e-9:
            return [Q(0)]*len(x), [Q(0)]*len(x), 0., 0., 0.
        nominal=self.certify(x); best=x
        low=max(0.,float(self.scores(best)[2].min()))
        if not np.isfinite(low): raise ArithmeticError('zero-cost positive certificate')
        # Generalised Dinkelbach steps, then a certified numerical upper bracket.
        for _ in range(18):
            cand,val=self.solve(low)
            if val<2e-10: break
            ratio=float(self.scores(cand)[2].min())
            if ratio<=low+1e-10: break
            best,low=cand,ratio
        high=low+max(2e-7,low*2e-7)
        cand,val=self.solve(high)
        if val>2e-9:
            while val>2e-9:
                high=2*high+0.001
                cand,val=self.solve(high)
            for _ in range(30):
                mid=(low+high)/2; cand,val=self.solve(mid)
                if val>2e-10: low=mid; best=cand
                else: high=mid
        robust=self.certify(best); rad=float(self.scores(robust)[2].min())
        return nominal,robust,float(self.scores(nominal)[0].min()),max(0.,rad),high
