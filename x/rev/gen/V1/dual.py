"""Outer bound for arbitrary divisor coefficients. A composite-only measure with
matching Type I sums obstructs *every* pointwise minorant at the reported radius.
The measure uses only m=N-p in the support of the requested N.
"""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import vstack, hstack, csr_matrix
from pred import lib, level, iroot, tau_table
from fractions import Fraction


def unrestricted_upper(n, classes, a, b, u, ts):
    lib.sieve(n); c=lib.ctx(n,'real'); m=c['m']; cm=~c['isp']; mc=m[cm]
    eq=[]; ev=[]; features=[]; fv=[]
    def put(row, target, known):
        mat,vals=(eq,ev) if known else (features,fv)
        if np.any(row) or target:
            mat.append(csr_matrix(row.astype(float))); vals.append(float(target))
    for d in range(1,(level(n,a) if 'I' in classes else 1)+1,2):
        mask=m%d==0; put(mask[cm],mask.sum(),True)
    if 'T' in classes:
        for d in range(1,level(n,b)+1,2):
            v=(m%d==0)*c['lam']; put(v[cm],v.sum(),False)
    rough=c['mf']>iroot(n,u) if u else np.ones(len(m),dtype=bool)
    for tag in ('D','rawD'):
        if tag in classes:
            for t in ts:
                v=(-float(Fraction(t)))**c['Om'].astype(float)
                if tag=='D': v*=rough
                put(v[cm],v.sum(),False)
    for j in (2,3,4):
        if f'C{j}' in classes:
            v=rough & (c['Om']==j); put(v[cm],v.sum(),False)
    if 'tau' in classes:
        sf,t=tau_table(lib._S['X']); t=t[m]
        for v in [sf[m],*(t==j for j in range(4))]: put(v[cm],v.sum(),False)
    A=vstack(eq,format='csr'); B=vstack(features,format='csr')
    # Collapse identical columns exactly. No rounded damped coordinate is used.
    raw=vstack((A,B),format='csc'); unique={}; cols=[]
    for j in range(raw.shape[1]):
        l,r=raw.indptr[j:j+2]; key=(raw.indices[l:r].tobytes(),raw.data[l:r].tobytes())
        if key not in unique:
            unique[key]=len(cols); cols.append(j)
    A=A[:,cols]; B=B[:,cols]; vals=np.array(fv); size=len(cols)
    eqmat=hstack((A,csr_matrix((len(eq),1))))
    err=csr_matrix(-abs(vals)[:,None]); ubmat=vstack((hstack((B,err)),hstack((-B,err))))
    obj=np.zeros(size+1); obj[-1]=1
    sol=linprog(obj,A_ub=ubmat,b_ub=np.r_[vals,-vals],A_eq=eqmat,b_eq=ev,bounds=(0,None),method='highs')
    if sol.status==2: return None
    if not sol.success: raise RuntimeError(sol.message)
    w=sol.x[:-1]; on=np.flatnonzero(w>0)
    return {'N':n,'delta':float(sol.fun),'composite_weights':[[int(mc[cols[j]]),float(w[j])] for j in on],
            'typeI_residual':float(max(abs(A@w-ev))),'error_residual':float(max(abs(B@w-vals)-sol.fun*abs(vals)))}


def rational_rows(n,cl,a,b,u,ts,ms):
    from pred import Data, exact_sum
    dat=Data(n,n,'real',[n]); s=lib._S; ks=s['Om'][ms].astype(int).tolist(); mf=s['mf'][ms]
    keys=[('I',d) for d in range(1,level(n,a)+1,2)]
    if 'T' in cl: keys += [('T',d) for d in range(1,level(n,b)+1,2)]
    for tag in ('D','rawD'):
        if tag in cl: keys.extend(('D',u if tag=='D' else 0,t) for t in ts)
    keys.extend(('C',u,k) for k in (2,3,4) if f'C{k}' in cl)
    if 'tau' in cl: keys.extend(('tau',j) for j in range(5))
    sf,tau=tau_table(n); z=iroot(n,u) if u else 1
    for key in keys:
        tag=key[0]
        if tag in ('I','T'):
            vals=[int(m%key[1]==0)*((-1)**k if tag=='T' else 1) for m,k in zip(ms,ks)]
        elif tag=='C': vals=[int(q>z and k==key[2]) for q,k in zip(mf,ks)]
        elif tag=='D': vals=[(-Fraction(key[2]))**k if not key[1] or q>z else 0 for q,k in zip(mf,ks)]
        else: vals=[int(sf[m]) if key[1]==0 else int(tau[m]==key[1]-1) for m in ms]
        yield key,{j:Fraction(v) for j,v in enumerate(vals) if v},exact_sum(dat,0,key)


def exact_transport(n,cl,a,b,u,ts,w):
    """Repair the sparse HiGHS solution over Q; store/check its actual radius."""
    ms=[m for m,x in w['composite_weights']]; approx=[x for m,x in w['composite_weights']]
    rows=list(rational_rows(n,cl,a,b,u,ts,ms)); rad=Fraction(w['delta']).limit_denominator(10**7)
    guess=[Fraction(x).limit_denominator(10**6) for x in approx]+[rad]
    def dot(v,x): return sum((c*x[j] for j,c in v.items()),Fraction())
    pivots={}
    for key,v,target in rows:
        v=v.copy()
        if key[0]!='I' and target:
            value=sum(float(c)*approx[j] for j,c in v.items()); err=w['delta']*abs(float(target))
            low,high=float(target)-err,float(target)+err
            if abs(value-low)<1e-7: v[len(ms)]=abs(target)
            elif abs(value-high)<1e-7: v[len(ms)]=-abs(target)
            else: continue
        residual=target-dot(v,guess); row=v.copy()
        while row:
            j=min(row); val=row[j]
            if j not in pivots:
                pivots[j]=({i:c/val for i,c in row.items() if i!=j},residual/val); break
            row.pop(j); co,r=pivots[j]; residual-=val*r
            for i,c in co.items():
                x=row.get(i,0)-val*c
                if x: row[i]=x
                else: row.pop(i,None)
        else:
            if residual: raise ArithmeticError(('inconsistent exact transport',n,key,residual))
    diff=[Fraction(0)]*len(guess)
    for j in sorted(pivots,reverse=True):
        co,r=pivots[j]; diff[j]=r-dot(co,diff)
    weights=[x+y for x,y in zip(guess,diff)][:-1]
    assert min(weights)>=0 and all(lib._S['isp'][n-m] and not lib._S['isp'][m] for m in ms)
    actual=Fraction(0)
    for key,v,target in rows:
        gap=abs(dot(v,weights)-target)
        if key[0]=='I' or not target: assert gap==0,(key,gap)
        else: actual=max(actual,gap/abs(target))
    if float(actual)>float(rad)+1e-7: raise ArithmeticError(('upper radius',actual,rad))
    return {'N':n,'classes':cl,'tenths':[a,b],'u':u,'t':ts,'delta':str(actual),
            'composite_weights':[[m,str(x)] for m,x in zip(ms,weights) if x]}
