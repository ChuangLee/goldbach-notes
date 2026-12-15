"""Exhibit actual subtable switches and a full switch with only rough P2 insertions."""
from collections import defaultdict
from math import isqrt
from hashlib import sha256
import json
from pathlib import Path
import sys

from carry import setup, observe, decode


def factors(n,F):
    out=[]
    while n>1:
        p=F[n]
        out.append(p)
        n//=p
    return out


def eligible(X,N,F):
    U=isqrt(X)
    G=[]
    triples=[]
    pairs=[]
    single=defaultdict(list)
    fake=defaultdict(list)
    full=[]
    for x in range((X//2+1)|1,X+1,2):
        p=N-x
        if not (X<2*p<=2*X):
            continue
        if F[p]==p:
            full.append(x)
            fs=factors(x,F)
            if len(fs)==1:
                G.append(x)
            if len(fs)==3 and fs[0]<fs[1]<fs[2]<=U and fs[0]*fs[1]>U:
                triples.append((x,fs))
            if len(fs)==2 and fs[0]<fs[1]<=U:
                pairs.append((x,fs))
            if len(fs)==2 and fs[0]<=U<fs[1]:
                single[fs[0]].append(x)
        elif F[p]**12 > X and F[p] < p//F[p] == F[p//F[p]]:
            fs=factors(x,F)
            if len(fs)==2 and fs[0]<=U<fs[1]:
                fake[fs[0]].append(x)
    return full,G,triples,pairs,single,fake


def fingerprint(X,values):
    data=set(values)
    assert len(data)==len(values)
    return [sum(x in data for x in range((X//2//d+1)*d,X+1,d)) for d in range(1,isqrt(X)+1)]


def assign(G,triples,pairs,supply):
    old=[]
    new=[]
    single_used=0
    first=None
    left=len(G)
    for table in (triples,pairs):
        for x,fs in table:
            n=len(fs)-1
            if n>left or not all(supply[f] for f in fs):
                continue
            left-=n
            added=[supply[f].pop() for f in fs]
            removed=[x]+G[left:left+n]
            if first is None:
                first=[removed,added]
            old+=removed
            new+=added
            single_used+=n==1
            if not left:
                break
    return old,new,single_used,first


def run(X,N,witness_path=None):
    F=setup(X)
    full,G,triples,pairs,single,fake=eligible(X,N,F)
    report=dict(X=X,N=N,full=len(full),G=len(G),triple_pool=len(triples),pair_pool=len(pairs))
    witness=dict(X=X,N=N,original_prime_rows_x=full)
    for label,pool in [('real',single),('P2',fake)]:
        old,new,pair_count,first=assign(G,triples,pairs,pool)
        source=old if label=='real' else full
        dest=new if label=='real' else sorted(set(full).difference(old))+new
        assert len(old)==len(new)==len(set(old))==len(set(new))
        assert set(old)<=set(full) and set(old).isdisjoint(new)
        if label=='P2':
            assert set(full).isdisjoint(new)
        f=fingerprint(X,source)
        assert f==fingerprint(X,dest)
        assert all(F[N-x]==N-x for x in source)
        assert all(F[x]!=x for x in new)
        if label=='real':
            assert all(F[N-x]==N-x for x in new)
        else:
            assert all(len(factors(N-x,F))==2 and F[N-x]**12>X for x in new)
        before=sum(F[x]==x for x in source)
        after=sum(F[x]==x for x in dest)
        out=dict(size=len(source),changed=len(old),pair_switches=pair_count,
                 before=before,after=after,example_x=first,
                 histogram_sha256=sha256(str(f).encode()).hexdigest())
        if X<=100000:
            summary=[]
            for rows in (source,dest):
                c,r,t=observe(X,N,[N-x for x in rows],F)
                g,k,_=decode(X,c,r)
                assert g==sum(F[x]==x for x in rows)
                summary.append([c,t,k,g])
            assert summary[0][0]==summary[1][0]
            out['marked_C_terms_carry_G']=summary
        witness[label]=dict(removed_x=old,inserted_x=new,A_d=f,first_d=1,
                            source_is_full=label=='P2',before=before,after=after)
        report[label]=out
    if witness_path is not None:
        Path(witness_path).write_text(json.dumps(witness,separators=(',',':'))+'\n')
    return report


if __name__=='__main__':
    cases=[(1600,2400),(10000,15000),(65536,98304),(100000,158122),
           (250000,390000),(400000,641012),(600000,974482),(1000000,1501500)]
    path=sys.argv[1] if len(sys.argv)>1 else None
    print(json.dumps([run(*a, path if a==(400000,641012) else None) for a in cases],indent=2))
