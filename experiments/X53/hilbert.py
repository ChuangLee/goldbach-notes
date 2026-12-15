"""Joint truncated additive test, HILBERT.md. Input records are (p,j,z-vector).
Vectors can specify exact prime powers independently, absent powers mean zero.
The same dimension must be used in all rows.  No scipy dependency.
"""
from pathlib import Path
import sys, json
from math import log
import numpy as np
from weights import table


def powers(B):
    pr=table(B)[1]
    for p in map(int,np.flatnonzero(pr)):
        j,q=1,p
        while q<=B:
            yield p,j,q
            j,q=j+1,q*p


def fit(B, records, center, H=1., audit=False):
    center=np.asarray(center,dtype=float)
    if B<2 or H<=0 or center.ndim!=1 or not len(center):
        raise ValueError('B >= 2, H > 0, nonempty vector')
    byq={p**j:v for p,j,v in records}
    P,J,Q=map(np.array,zip(*powers(B)))
    if len(byq)!=len(records) or not set(byq).issubset(Q):
        raise ValueError('duplicate or unknown power')
    valid=set(zip(P,J))
    for p,j,v in records:
        if (p,j) not in valid or len(v)!=len(center):
            raise ValueError('invalid power or dimension')
    z=np.array([byq.get(int(q),np.zeros_like(center)) for q in Q],dtype=float)/H
    c=center/H
    l=np.log(Q)
    w=1./Q
    logw=l*w
    l2w=logw*l
    dim=len(c)
    def terms(a):
        r=z-l[:,None]*a
        r2=np.einsum('ij,ij->i',r,r)
        q=np.sqrt(1+r2)
        return r,r2,q,float(w@(r2/(1+q)))
    a=(logw@z)/np.sum(l2w)
    for i in range(100):
        r,r2,q,v=terms(a)
        grad=-(logw/q)@r
        if np.linalg.norm(grad)<=1.e-11*max(1.,np.sqrt(np.sum(l2w))):
            break
        Hess=np.eye(dim)*np.sum(l2w/q) - r.T@((l2w/q**3)[:,None]*r)
        step=np.linalg.solve(Hess,grad)
        k=0
        while k<80 and terms(a-step)[3]>v-0.1*grad@step+2.e-15*max(1.,v):
            step/=2
            k+=1
        if k==80:
            raise ArithmeticError('line search did not decrease')
        a-=step
    else:
        raise ArithmeticError('check input scale and accuracy')
    m=a*log(B)+(w*(1.-1./P)*(r2<=1))@r
    pieces=np.array([a@a, w@np.minimum(1.,r2),(m-c)@(m-c)])
    out=dict(B=B,H=H,dim=dim,powers=len(P),steps=i,slope=(a*H).tolist(),
             local=(H**2*pieces).tolist(),estimate=H**2*min(1.,sum(pieces)),
             coordinate_cost=H**2*(w@np.minimum(1.,r*r).sum(axis=1)),
             gradient=float(np.linalg.norm(grad)))
    if audit:
        A=np.zeros((B+1,dim))
        for p,q,x in zip(P,Q,z):
            A[q::q]+=x
            A[p*q::p*q]-=x
        err=A[1:]-c
        out['measured']=float(H**2*np.minimum(1.,np.einsum('ij,ij->i',err,err)).mean())
    return out


def rounded(x):
    if isinstance(x,dict):
        return {k:rounded(v) for k,v in x.items()}
    if isinstance(x,list):
        return [rounded(v) for v in x]
    if isinstance(x,(float,np.floating)):
        return round(float(x),10)+0.
    return x


def main():
    tests=[]
    for B,dim,p in [(4096,1,47),(4096,8,47),(65536,24,107)]:
        c=[0.]*dim
        # Same rare power in every coordinate and the first excluded power.
        s=fit(B,[(p,1,[70.]*dim)],c,audit=True)
        assert abs(s["measured"]-(B//p-B//(p*p))/B)<1e-12
        t=fit(B,[(p,2,[70.]*dim)],c,audit=True)
        assert abs(t["measured"]-(B//(p*p)-B//(p**3))/B)<1e-12
        a=np.array([(-1)**i*(1+i%3)/(10*dim) for i in range(dim)])
        data=[]
        for r,j,q in powers(B):
            x=a*log(q)
            if q in (9,25,p):
                x=x+np.arange(1,dim+1)/(20*dim)
            data.append((r,j,x.tolist()))
        u=fit(B,data,a*log(B),audit=True)
        # Same broken law at the same address as a control on unrestricted readings.
        tests.append(dict(single=s,square=t,drift=u,without_additivity={"old":0,"change_one_address":1/B}))
    return tests


if __name__=='__main__':
    if len(sys.argv)>1:
        result=fit(**json.loads(Path(sys.argv[1]).read_text()))
    else:
        result=main()
    print(json.dumps(rounded(result),ensure_ascii=False,separators=(',',':')))
