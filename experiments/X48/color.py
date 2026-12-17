"""Third roots of unity on shifted residue signs; exact tests on the layers."""
from fractions import Fraction as Q
from itertools import product
import json
import sys
import subprocess
from bounds import K, Audit, above, below
from real import root,dec
from pathlib import Path
from math import sqrt


def neutral(v):
    _,b,c,d=v
    return Q(4*b+2*c+3*d,8)


def certificate(a):
    u=Q(22,5)
    t=Q(4,15)
    m=a.mass(u)[0]
    lo,hi=a.g.mass(u)
    A,B,C=a.shape(u)
    x,y=[neutral([0,A[i],B[i],C[i]]) for i in (0,1)]
    debit=K*(B[1]/4+C[1]/8)
    one=Q(1,2)-debit/m
    res=[]
    for v in [8,9,10,11,12]:
        l,h=a.g.sieve(v)
        theta=(h*y+debit-m/2)/(l*lo-m)
        gain=2*((Q(1,2)-t)*m-debit+t*l*lo-h*y)
        assert gain==2*(t-theta)*(l*lo-m)
        # W2 t=1: V=r_v z+v(Z_u)*|v(R_v)|; T=r_v B-|v(R_v)|*lambda(B).
        # discard the positive extra V and use 1-rho(v-1) >= 1-1/(v-1)!
        # rho(7) <= 1/7! at every v >= 8.
        rr=a.g.mass(v)[1]-1
        w=y/lo-Q(5039,5040)*(A[0]/2-B[1]/4+3*C[0]/8)/(rr*hi)
        assert w<t
        res.append(dict(v=v,a_lower=below(l),b_upper=above(h),theta_upper=above(theta),
                        G_lower=below(gain),W2_upper=above(w)))
    tests=[]
    for k in range(1,5):
        p=Q(sum(sum(s)%3==0 for s in product([-1,1],repeat=k)),2**k)
        assert p==(1+2*Q(-1,2)**k)/3
        tests.append(str(p))
    return dict(u=str(u),theta=str(t),neutral_probability=tests,
                neutral_ordinary=[below(x),above(y)],Z_mass=[below(lo),above(hi)],
                neutral_ratio_independent=[below(x/hi),above(y/lo)],
                debit_upper=above(debit),prime_side_sparse_floor=below(one),
                G_if_prime_side_35pct=below(2*((Q(1,2)-Q(7,20))*m-debit)),
                reflected=res)


def run(path,out):
    ns=[1048582,16777230,67108926]+[2**23+2*(223*i+41) for i in range(8)]
    t=[f"{n} {root(n,Q(1,10))} {root(n,Q(5,22))}" for n in ns]
    answer=subprocess.run([path],input='\n'.join(t)+'\n',text=True,capture_output=True,check=True)
    raw=[]
    results=[]
    for line in answer.stdout.splitlines():
        n,p,i,*v=list(map(int,line.split()))
        counts,rep,a=v[:4],v[4],v[5:]
        h=sum(counts)
        assert h>0 and len(a)==p and max(a)<=h-counts[0]
        k=neutral(counts)
        # The difference of 15(4u2+2u3+3u4) and 32V is integral.
        assert 8*k==sum(b*w for b,w in zip(counts,[0,4,2,3]))
        sig=sum((8*b-8*k)**2 for b in a)/(64*p*h*h)
        raw.append([n,p,i,counts,rep,a])
        results.append(dict(N=n,prime=p,rotation=i,cells=counts,collisions=rep,
                indicator=dec(k/h),pass_aggregate=bool(15*k>=4*h),
                pass_colors=sum(15*b>=4*h for b in a),min=dec(Q(min(a),h)),
                mean=dec(Q(sum(a),p*h)),max=dec(Q(max(a),h)),rms=dec(sqrt(float(sig)))))
    assert len(results)==8*len(ns)
    out=Path(out)
    (out/'colors.jsonl').write_text(''.join(json.dumps(r,separators=(',',':'))+'\n' for r in raw))
    (out/'color.json').write_text(json.dumps(dict(certificate=certificate(Audit()),observations=results),
                                             indent=2)+'\n')


if __name__=='__main__':
    run(*sys.argv[1:])
