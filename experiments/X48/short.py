"""Signed test asking only pairs with one short least prime. Exact label adversaries."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
from audit import trial
from bounds import Audit,below,above,x22
from majority import batches
from real import root,dec
import json
import subprocess
import sys


def constants():
    g=Audit().g
    a,b=g.sieve(8)
    h,H=x22.log_interval(2)
    r,R=[v-1 for v in g.mass(8)]
    d,D=r-H,R-h
    ordinary=d*(d+12*h-10)
    v=1-h-Q(1,factorial(7))
    w2=D*(D+12*H-10)-(12*h+10)*v-v*v
    gain=a-b*H-b*D/11
    # Also record thresholds requiring no numerical integration of A3.
    mass=[]
    for y in ['.31','.318','.329','.330','1/3','.355','.374']:
        u=1/Q(y)
        t=x22.log_interval(u-1)[1]+max(Q(0),u-3)**2/4
        mass.append(dict(gamma=y,h_upper=above(t),G=below(1-t*t)))
    assert Q(mass[2]['G'])*Q('.998')>Q('.49') and gain>0 and ordinary>0 and w2<0
    return dict(a=below(a),b=above(b),h=above(H),d_upper=above(D),d_lower=below(d),
        G_HH_lower=below(gain),ordinary_lower=below(ordinary),W2_upper=above(w2),
        exceptions=mass)


def apply(tab,u,v):
    w=[r[:] for r in tab]
    def change(i,j,x):
        w[i][j]+=x
        w[j][i]+=x
    change(0,0,-u-v)
    change(1,1,-u)
    change(0,1,2*u+v)
    change(1,3,-v)
    change(0,3,v)
    assert all(min(r)>=0 for r in w)
    assert w[2]==tab[2] and list(map(sum,w))==list(map(sum,tab))
    def Z(t,i):return sum(t[i][:3])
    assert Z(w,0)==Z(tab,0)-v and Z(w,1)==Z(tab,1)+v
    assert w[0][0]-w[1][1]==tab[0][0]-tab[1][1]-2*v
    return w


def tables(n,cut):
    lo=range(n//3+1,(2*n-1)//3+1)
    cls=defaultdict(list)
    z={}
    for x in lo:
        f=trial(x)
        z[x]=0 if len(f)==1 else 1 if f[0]**3>n else 2 if f[0]**8>n else 3
        cls[x%210].append(x)
    def table(a,rot=False):
        m=[[0]*4 for i in range(4)]
        for c in cls.values():
            for x,w in zip(c,c[1:]+c[:1] if rot else c):
                m[a[n-x]][a[w]]+=1
        return m
    t=table(z)
    w=z.copy()
    u=v=0
    for c in cls.values():
        p,h=[[x for x in c if 2*x<n and z[x]==z[n-x]==i] for i in [0,1]]
        o=[x for x in c if z[x]==1 and z[n-x]==3]
        for x,y in zip(p,h+o):
            w[x],w[y]=w[y],w[x]
            if z[n-y]==3:v+=1
            else:u+=1
        assert Counter(w[x] for x in c)==Counter(z[x] for x in c)
    f=apply(t,u,v)
    assert table(w)==f
    assert all(z[x]==w[x] and z[n-x]==w[n-x] for x in lo if z[x]==2)
    return [t,table(z,True),u,v]==cut


def measure(n,t,r,u,v):
    m,norm=[sum(a) for a in t],sum(map(sum,t))
    assert m==list(map(sum,r))==list(map(sum,zip(*r)))
    assert all(t[i][j]==t[j][i] for i in range(4) for j in range(4))
    def rate(c):
        p,h,s,_=c
        value=12*h+s-10*p
        return dict(score=value,ok=value>=0,rate=dec(Q(value,max(1,p+h+s))))
    zero=t[0][0]//2
    same=apply(t,u,0)
    outer=apply(t,u,v)
    assert u+v<=zero
    def check(a):
        m=a[2]
        assert a[0][0]-a[1][1]==sum(a[0][:3])-sum(a[1][:3])-m[0]+m[1]
        assert 11*(m[0]-m[1])+rate(m)['score']==sum(m[:3])
    for a in [t,same,outer]:check(a)
    return dict(N=n,real=t,rot210=r,real_test=rate(t[2]),rotated_test=rate(r[2]),
            ordinary_sign=12*m[1]+m[2]-10*m[0],moves=[u,v],
            PP_after=[same[0][0],outer[0][0]],HH_after=same[1][1],
            inside=(u==zero),extended=(u+v==zero),length=norm)


def run(binary):
    lists={k:v for k,v in batches().items() if k!='small'}
    lists['fresh']=[2**24+2*(677*i+181) for i in range(8)]+[
        6*3100081,30030*631,17**6-1,17**6+1]
    small=[64,86,100,210,312,432,630,770,1610,2246,8128,13566,40018]
    ns=small+sum(lists.values(),[])
    assert len(ns)==len(set(ns)) and all(n%2==0 for n in ns)
    raw=''.join(f'{n} {root(n,Q(1,8))} {root(n,Q(1,3))}\n' for n in ns)
    output=subprocess.run([binary],input=raw,text=True,check=True,capture_output=True)
    results=[]
    for line in output.stdout.splitlines():
        n,*a=line.split()
        n=int(n)
        m=[list(map(int,a[i:i+4])) for i in range(0,32,4)]
        data=[m[:4],m[4:],int(a[-2]),int(a[-1])]
        if n in small:assert tables(n,data)
        results.append(measure(n,*data))
    assert [r['N'] for r in results]==ns
    def stats(L):
        z=[r for r in results if r['N'] in L]
        return dict(size=len(z),passed=sum(r['real_test']['ok'] for r in z),
          rotation=sum(r['rotated_test']['ok'] for r in z),
          ordinary=sum(r['ordinary_sign']>=0 for r in z),
          inside=sum(r['inside'] for r in z),extended=sum(r['extended'] for r in z),
          first_bad=next((r['N'] for r in z if not r['real_test']['ok']),None),
          first_good=next((r['N'] for r in z if r['real_test']['ok']),None))
    return dict(certificate=constants(),checked=small,original=stats(sum(list(lists.values())[:-1],[])),
                fresh=stats(lists['fresh']),cases=results)


if __name__=='__main__':
    print(json.dumps(run(sys.argv[1]),separators=(',',':')))
