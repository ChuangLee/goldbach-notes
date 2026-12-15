"""Finite integer experiments. Every selected address has a genuine prime first endpoint."""
from array import array
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
import json
import sys


def table(X):
    F=array('I',range(X+1))
    for d in range(2,isqrt(X)+1):
        if F[d]==d:
            for t in range(d*d,X+1,d):
                if F[t]==t:
                    F[t]=d
    return F


def factors(x,F):
    out=[]
    while x>1:
        out.append(F[x])
        x//=F[x]
    return out


def column(fs,U):
    divisors=[1]
    for f in fs:
        divisors.extend([d*f for d in divisors if d*f<=U])
    b={}
    for d in sorted(divisors,reverse=True):
        t=1-sum(w for e,w in b.items() if e%d==0)
        if t:
            b[d]=t
    return b


def rows(X,N,U,F,k=1,z=2):
    assert U>=isqrt(X) and X>2*U and N%2==0
    groups=[(defaultdict(list),[]) for _ in range(k)]
    full=[]
    for x in range((X//2+1)|1,X+1,2):
        p=N-x
        if not (X<2*p<=2*X and F[p]==p):
            continue
        full.append(x)
        fs=factors(x,F)
        if fs[0]<=z or len(set(fs))!=len(fs):
            continue
        supply,smooth=groups[((2*x-X)*k-1)//X]
        if fs[-1]>U:
            d=x//fs[-1]
            assert d<=U and column(fs,U)=={d:1}
            supply[d].append(x)
        else:
            smooth.append((x,column(fs,U)))
    return full,groups


def improve(group,rounds=12):
    supply,smooth=group
    G=len(supply[1])
    load=Counter()
    active={}
    benefit=[(x,1 if b[1]<0 else -1,b) for x,b in smooth if b.get(1)]
    neutral=[(x,b) for x,b in smooth if not b.get(1)]
    def cost(d):
        return max(1,(1<<16)//max(1,len(supply[d])))
    benefit.sort(key=lambda e:-abs(e[2][1])/sum(abs(t)*cost(d) for d,t in e[2].items()))
    def update(x,s,b):
        assert x not in active
        active[x]=s
        for d,t in b.items():
            load[d]+=s*t
    def fits(op,b):
        return all(abs(load[d]+op*t)<=len(supply[d]) for d,t in b.items())
    gains=[]
    for i in range(rounds):
        prices=Counter()
        for x,s,b in benefit:
            if x in active:
                continue
            if fits(s,b):
                update(x,s,b)
            else:
                for d,t in b.items():
                    if abs(load[d]+s*t)>len(supply[d]):
                        prices[d]+=s*t*abs(b[1])
        gains.append(-load[1])
        if -load[1]==G or i+1==rounds:
            break
        attempts=[]
        for x,b in neutral:
            if x in active:
                continue
            gain=sum(t*prices[d]*cost(d) for d,t in b.items())
            if gain:
                attempts.append((-abs(gain),x,1 if gain<0 else -1,b))
        for _,x,s,b in sorted(attempts):
            if fits(s,b) and any(load[d]*t*s<0 and abs(load[d])==len(supply[d]) for d,t in b.items()):
                update(x,s,b)
    used=len(active)
    kinds=Counter((int(not b.get(1)),active[x]) for x,b in smooth if x in active)
    for d,t in load.items():
        assert abs(t)<=len(supply[d])
        for x in supply[d][:abs(t)]:
            assert x not in active
            active[x]=-1 if t>0 else 1
    assert sum(active.values())==0
    return active,gains,dict(smooth=used,units=len(active)-used,neutral_positive=kinds[(1,1)],
                             neutral_negative=kinds[(1,-1)])


def checksum(data):
    return sha256(json.dumps(data,separators=(',',':')).encode()).hexdigest()


def run(X,N,U,k=1,z=2,witness_path=None):
    F=table(X)
    full,groups=rows(X,N,U,F,k,z)
    signed={}
    stats=[]
    for group in groups:
        chosen,gains,detail=improve(group)
        assert signed.keys().isdisjoint(chosen)
        signed.update(chosen)
        stats.append(dict(G=len(group[0][1]),gains=gains,**detail))
    plus=sorted(x for x,s in signed.items() if s==1)
    minus=sorted(x for x,s in signed.items() if s==-1)
    assert len(plus)==len(minus)
    common=[x for x in full if x not in signed and F[x]!=x]
    before=sum(F[x]==x for x in full)
    reduced=sum(F[x]==x for x in plus)
    assert reduced==sum(r['gains'][-1] for r in stats)
    assert all(F[x]!=x for x in minus)
    totals=[[0]*U for _ in range(k)]
    for d in range(1,U+1):
        differences=[0]*k
        for x in range((X//2//d+1)*d,X+1,d):
            j=((2*x-X)*k-1)//X
            differences[j]+=signed.get(x,0)
            if X<2*(N-x)<=2*X and F[N-x]==N-x:
                totals[j][d-1]+=1
        assert not any(differences)
    if witness_path is not None:
        assert before==reduced and k==1
        doc=dict(X=X,N=N,U=U,z=z,exclusive_E_x=plus,exclusive_F_x=minus,
                 A_d_original=totals[0],first_d=1,
                 common_rule='Every composite original x outside the two exclusive lists.')
        Path(witness_path).write_text(json.dumps(doc,separators=(',',':'))+'\n')
    return dict(X=X,N=N,U=U,k=k,z=z,full=len(full),subset_size=len(common)+len(plus),
                exclusive_each=len(plus),shared=len(common),G=before,G_E=reduced,G_F=0,
                remaining_in_012=before-reduced,bins=stats,full_vector_hash=checksum(totals),
                exclusive_hash=checksum([plus,minus]))


def symbolic():
    """Check star and quintuple signs with integer exponent labels, independent of primes."""
    base=[180,190,200,210,220]
    all_labels={i:v for i,v in enumerate(base)}
    def fresh(exp):
        i=len(all_labels)
        all_labels[i]=exp
        return i
    def bcol(ids):
        ds=[frozenset(t) for j in range(len(ids)+1) for t in combinations(ids,j)
            if sum(all_labels[i] for i in t)<=501]
        return {d:sum((-1)**(len(e)-len(d)) for e in ds if d<=e) for d in ds}
    Q=bcol(range(5))
    assert Q[frozenset()]==6
    change=Counter({d:-v for d,v in Q.items()})
    def bad():
        return sum(v*(-1)**len(d)<0 for d,v in change.items() if d)
    initial=bad()
    def star(center,ids):
        col=bcol(ids)
        assert col[frozenset()]==0 and col[frozenset([center])]==-2
        assert all((-1)**len(d)*v>=0 for d,v in col.items())
        change.update(col)
    for i,j in combinations(range(5),2):
        t=(1000-base[i]-base[j])//2
        star(i,[i,j,fresh(t-1),fresh(t+1)])
    after_pairs=bad()
    for i in range(5):
        for _ in range(2):
            t=(1000-base[i])//3
            star(i,[i,fresh(t-2),fresh(t),fresh(1000-base[i]-2*t+2)])
    assert change[frozenset()]==-6 and initial==15 and bad()==0
    return dict(source='synthetic exponent labels',scale=1000,cutoff=501,quintuple=base,
                star_count=20,delta_first=change[frozenset()],bad_without_stars=initial,
                bad_after_pair_stars=after_pairs,bad_final=bad())


if __name__=='__main__':
    path=sys.argv[1] if len(sys.argv)>1 else None
    cases=[(1600,2400,40),(1600,2566,40),(400000,641012,632),
           (1000000,1648552,1000),(1000000,1648552,1050),(1000000,1648552,1100),
           (1000000,1648552,1050,4),(1000000,1648552,1050,1,5),
           (1200000,1931126,1100),(4000000,6421946,2060)]
    data=[run(*case,witness_path=path if case==(1000000,1648552,1050) else None) for case in cases]
    print(json.dumps(dict(symbolic=symbolic(),tables=data),indent=2))
