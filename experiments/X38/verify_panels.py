"""Certify every prefix with a reflected prime bit vector and public costs."""
from collections import Counter
from hashlib import sha256
from math import prod
import numpy as np

from verify_boxes import emit,read,sieve


def bits(v):
    return int.from_bytes(np.packbits(v,bitorder='little').tobytes(),'little')


def addresses(z):
    return sha256(z.astype('<u4').tobytes()).hexdigest()


def check(r):
    s=r['spec']
    x,m,u=s['x'],s['x']//2,s['shift']
    v=5*x//4
    delta=s.get('lower',0)
    P=sieve(v)
    L=np.zeros(m,dtype=bool)
    L[delta:]=P[:m-delta]
    allow=np.ones(v+1,dtype=bool)
    allow[:m]=False
    allow[v-1:]=False
    p=2
    while p**s['k']<=x:
        if P[p]:
            allow[u%p::p]=False
        p+=1
    Y=np.flatnonzero(allow)
    assert r['eligible']==len(Y) and r['support']==addresses(Y)
    # The truth is consulted only in this audit. The count is identical on
    # both displacements, and only the prime arm has prime upper labels.
    B=np.flatnonzero(P[m:v-1])+m
    b=len(B)
    if u:
        B=np.sort(np.random.default_rng(x+443).choice(Y,b,replace=False))
    assert b==r['count'] and addresses(B)==r['hidden'] and allow[B].all()
    permitted=bits(allow[m:v-1])
    active=np.zeros_like(allow)
    active[B]=True
    hidden=bits(active[m:v-1])
    words=bits(L[::-1])
    summaries={}
    for policy,t in r['answers'].items():
        order=t['probes']
        assert len(set(order))==len(order)==32 and all(x<=n<=v and not n%2 for n in order)
        if policy in ('teacher','student','learned'):
            lo,hi,d,a=r['teacher' if policy=='teacher' else 'proposed']['range']
            assert x==lo and hi==v and all(j%d==a for j in order)
        remaining=permitted
        totals=[]
        actual=0
        observed=[]
        for n in order:
            # Prime p is at m-1-p. Align with y-m where y = n-p.
            cover=words<<(n-x+1)
            remaining&=~cover
            lb=max(0,b-remaining.bit_count())
            upper=(cover&hidden).bit_count()
            actual+=upper
            observed.append(upper)
            assert 0<=lb<=actual
            totals.append(lb)
        assert totals==t['lower']
        paid=next((i for i,n in enumerate(totals,1) if n),33)
        assert t['paid']==paid
        # Reconstruct the advertised single-query zero assignment and
        # evaluate its full quadratic, with both possible upper endpoints.
        n=order[0]
        bad=np.zeros(v+1,dtype=bool)
        lower=np.flatnonzero(L)
        bad[n-lower]=True
        y=np.flatnonzero((allow&~bad)[n//2+1:])[:b]+n//2+1
        if len(y)==b:
            zero=np.zeros_like(P)
            zero[:m]=L
            zero[y]=True
            assert not (zero[:n+1]&zero[n::-1]).any()
            assert t['zero']==addresses(y)
        else:
            assert t['zero'] is None
        summaries[policy]=[paid,actual,observed[0],int(t['zero'] is not None)]
    return summaries


def run():
    reports={}
    for tag in ['panels','transfer']:
        doc=read(tag)
        stats=Counter()
        checks=[]
        observed={}
        for r in doc['records']:
            s=r['spec']
            key=s['x'],s['shift']
            if s.get('lower',0):
                assert observed[key]==r['support']
            else:
                observed[key]=r['support']
            answer=check(r)
            for arm,(n,a,first,ok) in answer.items():
                stats.update(panels=1,queries=32,failed=int(n==33),singleton_zeros=ok)
                stats[arm]+=min(n,32)
            checks.append(answer)
        print(tag,dict(stats))
        reports[tag]=dict(stats=stats,checks=checks)
    rejected=read('bad-shift')['rejected']
    corrected=[r for r in read('transfer')['records'] if r['spec'].get('lower')]
    assert len(rejected)==len(corrected)==12
    assert all(r['spec']==t['spec'] and r['support']!=t['support'] for r,t in zip(rejected,corrected))
    emit('panel-audit',reports)


if __name__=='__main__':
    run()
