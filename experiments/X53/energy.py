"""Read Gram matrices on the original integer table and the Dickman constant.
Only Python >=3.9 and numpy. Uses interval arithmetic on exact fractions for u*.
"""
import json
from fractions import Fraction as F
from math import log
from pathlib import Path
import numpy as np
from weights import table

plan = json.loads(Path(__file__).with_name("energy-plan.json").read_text())


def interval_log(x, terms=48):
    y=(x-1)/(x+1)
    assert 0<=y<=F(1,2)
    l=sum(2*y**(2*i+1)/(2*i+1) for i in range(terms))
    return (l,l+2*y**(2*terms+1)/((2*terms+1)*(1-y*y)))


def interval_rho(x,terms=40):
    z=x-2
    assert 0<=z<=F(1,2)
    lo,hi=interval_log(x)
    c=F(0)
    v=F(0)
    for i in range(1,terms+2):
        c=(F(1,i)+c)/2
        if i==terms+1:
            err=c*z**(i+1)/(i+1)
        else:
            v+=(-1)**(i-1)*c*z**(i+1)/(i+1)
    return (1-hi+v-err,1-lo+v+err)


def slope(x):
    a,b=interval_rho(x)
    c,d=interval_log(x-1)
    return 2*x*a-(x-1)*(1-c),2*x*b-(x-1)*(1-d)


def peak():
    # The analytical proof of uniqueness needs only the two signs in this bracket.
    digits=12
    m=10**digits
    a=F(2188611747084,m)
    b=a+F(1,m)
    assert slope(a)[0]>0>slope(b)[1]
    low=interval_rho(b)[0]*(a-1)**2
    high=interval_rho(a)[1]*(b-1)**2
    return {"scale":m,"u":[int(a*m),int(b*m)],"height":[int(low*m),int(high*m)+1]}


def gram(rows, d):
    # Enumerate only pairs of nonzero valuations, including multiplicities.
    z=np.zeros((d,d))
    for row in rows:
        for i in row:
            for j in row:
                z[i,j]+=1.
    return z


def peak_list(B, P, pr, index, targets):
    # No target factorization. Generate j*r and test membership of N-j*r.
    T=[0]*len(P)
    top=[]
    for i,r in enumerate(P):
        if r==2:
            continue
        h=sum(2*B-j*r in targets for j in range(B//r+1,2*B//r+1,1))
        T[i]=h/(B//r)
        if 3*r>B and 3*r<=2*B and 2*B-3*r in targets:
            if 2*r>B:
                top.append([r,3])
            elif 3*r>B and 5*r<=2*B and 2*B-5*r in targets:
                top.append([r,3,5])
    assert sorted(r[0] for r in top)==[P[i] for i,z in enumerate(T) if z==1.]
    return sorted(T,reverse=True),top


def rounded(v):
    return round(float(v),8)+0.


def solve(B,full):
    n=2*B
    sp,pr,_=table(n)
    P=[int(i) for i in np.flatnonzero(pr[:B+1])]
    index={p:i for i,p in enumerate(P)}
    D=len(P)
    Frow=[[] for _ in range(n+1)]
    for x in range(2,n+1):
        p=int(sp[x])
        Frow[x]=Frow[x//p]+([index[p]] if p<=B else [])
    A=gram(Frow[1:B+1],D)
    U=np.linalg.cholesky(A)
    # Gram on ordinary prime columns only is positive definite, since p is a row.
    Uinv=np.linalg.solve(U,np.eye(D))
    def eig(G):
        T=Uinv@G@Uinv.T
        return np.linalg.eigvalsh((T+T.T)/2.)[::-1]
    R=[p for p in P if 2<p<B]
    subsets={"all":R}
    if full:
        subsets.update(mid=[p for p in R if 2*p>B], switched=[p+2 if (p//2)%2 and p+2<B
                       else p-2 if not (p//2)%2 and p>=5 else p for p in R])
    rec={}
    for name,R0 in subsets.items():
        assert len(set(R0))==len(R0) and all(2<p<B and p%2 for p in R0)
        G=gram([Frow[n-p] for p in R0],D)
        reduced=[p for p in R0 if not pr[n-p]]
        G2=gram([Frow[n-p] for p in reduced],D)
        assert np.array_equal(G,G2)
        lam=eig(G)
        diag,top=peak_list(B,P,pr,index,set(R0))
        a=sum(len(v)==2 for v in top)
        c=len(top)-a
        outliers=int(np.count_nonzero(lam>1+1e-9))
        kp=np.array([[4*a/3,4*np.sqrt(a*c)/(3*np.sqrt(2))],
                    [4*np.sqrt(a*c)/(3*np.sqrt(2)),151*c/60]])/B
        rec[name]=dict(gt1=outliers,rank=int(a>0)+int(c>0),
            equal1=int(np.count_nonzero(np.abs(lam-1)<1e-9)),
            actual=[rounded(x-1) for x in lam[:outliers]],
            approx=[rounded(z) for z in np.linalg.eigvalsh(kp)[::-1] if z>0],
            rows=len(R0),removed=len(R0)-len(reduced),maxeig=rounded(lam[0]),
            diag=rounded(diag[0]),gap=rounded(max(abs(lam-diag))),near_one=int(np.sum(lam>5/6)),
            predicted=len(top),single=sum(len(v)==2 for v in top),
            joint=sum(len(v)==3 for v in top),witness=top[:3])
    data=dict(B=B,d=D,subsets=rec)
    if full:
        data["all_comp"]=rounded(eig(gram([Frow[x] for x in range(4,n+1) if not pr[x]],D))[0])
        data["odd_upper"]=rounded(eig(gram([Frow[x] for x in range(B+1,n+1) if x%2 and not pr[x]],D))[0])
        x=next((r for r in P if 2*r>B and 3*r<=2*B),0)
        if x:
            assert [a for a in range(x,n+1,x) if not pr[a]]==[2*x,3*x]
        data["one_prime"]=x
        # On all q in (n/2,n], every prime creates an isolated unit column.
        # Prime columns beyond B may therefore be removed without factorization.
        g=gram([Frow[n-p] for p in subsets['all']],D)
        den=gram(Frow[1:n+1],D)
        Qinv=np.linalg.solve(np.linalg.cholesky(den),np.eye(D))
        z=Qinv@g@Qinv.T
        data['comp_radius']=rounded(np.linalg.eigvalsh((z+z.T)/2.)[-1])
        # u3 + u5 = 2 u2.
        Rpin=np.eye(D)[:,:]
        Rpin[index[5],:]=0
        Rpin[index[5],index[2]]=2
        Rpin[index[5],index[3]]=-1
        Rpin=np.delete(Rpin,index[5],axis=1)
        Vpin=np.linalg.solve(np.linalg.cholesky(Rpin.T@den@Rpin),Rpin.T)
        zz=Vpin@g@Vpin.T
        data['pinned_radius']=rounded(np.linalg.eigvalsh((zz+zz.T)/2.)[-1])
        assert data['pinned_radius'] <= data['comp_radius']+1e-6
        # A single change on a composite cannot obey multiplicativity.
        if x:
            assert sorted(Frow[3*x])==sorted([index[3],index[x]])
            data["relax_at_3r"]={"address":3*x,"E":0,"upper_odd":1}
    return data


if __name__=="__main__":
    out={"peak":peak()}
    lo,hi=plan["scan_B"]
    scan=[solve(B,False) for B in range(lo,hi+1)]
    bad=[x for x in scan if x['subsets']['all']['near_one']!=x['subsets']['all']['predicted']]
    out["scan"]={"count":len(scan),"rank_failed":sum(x["subsets"]["all"]["gt1"]!=x["subsets"]["all"]["rank"] for x in scan),"failed":len(bad),"first":bad[:1],"last":bad[-1:]}
    for key in ("training","transfer"):
        out[key]=[solve(B,True) for B in plan[key]]
    print(json.dumps(out,separators=(',',':')))
