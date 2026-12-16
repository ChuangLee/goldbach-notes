"""同一份真实六行组上检验事先固定的表与见到频率后才选择的表。"""
from pathlib import Path
from math import isqrt,cos,pi,sqrt,log
from decimal import Decimal,localcontext
from hashlib import sha256
import random,json,sys
import true_table

ROOT=Path(__file__).resolve().parent
SCALE=1<<125
def avg(xs):return sum(xs)/len(xs)
def rms(xs):return sqrt(avg([x*x for x in xs]))
def rounded(x):return round(x,8)
def get_groups(X,N,m,P,ok):
    keep=[]
    check0=true_table.check
    def collect(six,X,u):
        a,b=check0(six,X,u)
        p,q,r,P1,Q1,R1,_,_=six
        if max(p,q,r)<=isqrt(X):
            assert min(P1,Q1,R1,p*q,p*r,q*r)>isqrt(X)
            keep.append(((p,p*P1),(q,q*Q1),(r,r*R1)))
        return a,b
    try:
        true_table.check=collect
        out=true_table.boxes(X,N,P,ok,{},m,'greedy',0)
    finally:
        true_table.check=check0
    return out,keep

def case(X,N,m,P,ok):
    out,groups=get_groups(X,N,m,P,ok)
    with localcontext() as ctx:
        ctx.prec=55
        R=int(Decimal(X).ln()**12)
        cache={}
        def log_accurate(n):
            if n not in cache:cache[n]=Decimal(n).ln()
            return cache[n]
        phases=[[int(SCALE*log_accurate(p)/log_accurate(n)) for p,n in g] for g in groups]
    T=len(phases)
    assert 2*T<=out['used_pairs']
    def row(freq):
        return [sum(cos(2*pi*((freq*t)%SCALE)/SCALE) for t in g)/3 for g in phases]
    rng=random.Random(97000637+N)
    def freq():
        while True:
            d=abs(rng.randrange(R)-rng.randrange(R))
            if d>0:return d
    first=freq()
    once=row(first)
    mask=[int(x>0) for x in once]
    def chosen(r):return avg([v*x for v,x in zip(r,mask)])
    n=256
    null=[];held=[];leaky=[];random_freq=[]
    for _ in range(n):
        j=freq();r=row(j);random_freq.append(j)
        null.append(avg(r));held.append(chosen(r));leaky.append(avg([max(v,0) for v in r]))
    d=dict(X=X,N=N,bins=m,U=out['U'],zero_rows=3*T,max_G_rows=2*T,max_before_cut=out['used_pairs'],
        groups_sha=out['sha256'],R=R,first=first,first_chosen=rounded(chosen(once)),
        m1_null=rounded(avg(row(1))),fixed_selected_g=rounded(1-avg(mask)),
        fixed_selected_hash=sha256(bytes(mask)).hexdigest(),trials=n,
        frequencies_sha=sha256(repr(random_freq).encode()).hexdigest(),
        fresh_null_rms=rounded(rms(null)),fresh_held_rms=rounded(rms(held)),
        fresh_null_worst=rounded(max(map(abs,null))),fresh_held_worst=rounded(max(map(abs,held))),
        fresh_per_freq_chosen_mean=rounded(avg(leaky)),
        fresh_null_success=sum(abs(v)<0.05 for v in null),
        fresh_held_success=sum(abs(v)<0.05 for v in held),
        fresh_chosen_success=sum(abs(v)<0.05 for v in leaky))
    print(N,T,d['m1_null'],d['first_chosen'],d['fresh_null_rms'],d['fresh_held_rms'],d['fresh_per_freq_chosen_mean'],
        d['fresh_null_success'],d['fresh_held_success'],d['fresh_chosen_success'])
    return d

def main():
    path=ROOT/'random_probe.json'
    cases=[(65536,102400,1),(131072,202000,1),(262144,405400,1),(524288,807600,2),(1048576,1615460,3),(1048576,1647030,3)]
    P=true_table.primes(max(n for x,n,m in cases));ok=bytearray(P[-1]+1)
    for p in P:ok[p]=1
    records=[case(x,n,m,P,ok) for x,n,m in cases]
    if '--verify' in sys.argv:
        assert records==json.loads(path.read_text())
    else:
        path.write_text(json.dumps(records,indent=2)+'\n')
if __name__=='__main__':main()
