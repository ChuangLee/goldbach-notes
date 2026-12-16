"""Finite WORDS scores, exact and greedy matching, and line/edge accounting."""
from math import exp, log, tanh, log1p, fsum
from pathlib import Path
from collections import Counter
import json,sys


def signaltable(start,length,H):
    def omega(x):
        return exp(-1/x) if x>0 else 0.
    def B(n):
        d=n
        ps=[]
        p=2
        while p*p<=d:
            if d%p==0:
                d//=p
                if p<=H or d%p==0:
                    return 0.
                ps.append(p)
            p=3 if p==2 else p+2
        if d>1:
            if d<=H:
                return 0.
            ps.append(d)
        if len(ps)<2:
            return 0.
        divs=[(1,1)]
        for p in ps:
            divs += [(a*p,-mu) for a,mu in divs]
        answer=short=0.
        for m,mu in divs:
            s=log(m)/log(n)
            w=omega(.4-s)
            chi=w/(w+omega(s-.3))
            short+=mu*(1-s)*chi
            if 1<m<n:
                answer+=mu*log(n//m)/log(n)*(1-chi)
        assert abs(answer+short)<1e-10
        return answer
    return [B(n) for n in range(start,start+length)]


def exact_matching(neighbors,nB):
    right=[-1]*nB
    def try_add(u,seen):
        for v in neighbors[u]:
            if seen[v]:
                continue
            seen[v]=True
            if right[v]==-1 or try_add(right[v],seen):
                right[v]=u
                return True
        return False
    for u in range(len(neighbors)):
        try_add(u,[False]*nB)
    return sum(n>=0 for n in right)


def check(X,H,A,J,thresholds):
    l=log(log(X))
    a=[tanh(x/l) for x in A]
    b=[tanh(x/l) for x in J]
    n,m=len(a)-H+1,len(b)-H+1
    # Traverse each anti-diagonal with a rolling sum.
    scores=[]
    for line in range(n+m-1):
        u=max(0,line-m+1)
        v=line-u
        score=fsum(log1p(-a[u+i]*b[v+H-1-i]) for i in range(H))
        while u<n and v>=0:
            if (u+v)%17==0:
                direct=fsum(log1p(-a[u+i]*b[v+H-1-i]) for i in range(H))
                assert abs(score-direct)<1e-9
            scores.append((u,v,score))
            if u==n-1 or v==0:
                break
            score+=log1p(-a[u+H]*b[v-1])-log1p(-a[u]*b[v+H-1])
            u,v=u+1,v-1
    assert len(scores)==n*m
    reports=[]
    for c in thresholds:
        edges=[(u,v) for u,v,z in scores if z>c]
        neighbors=[[] for _ in range(n)]
        left,right=set(),set()
        for u,v in edges:
            neighbors[u].append(v)
            if u not in left and v not in right:
                left.add(u)
                right.add(v)
        assert all(u in left or v in right for u,v in edges)
        nu=exact_matching(neighbors,m)
        maxline=max(Counter(u+v for u,v in edges).values(),default=0)
        assert maxline<=nu and len(left)<=nu<=2*len(left)
        reports.append(dict(raw_threshold=c,edges=len(edges),greedy=len(left),maximum=nu,
                            largest_fixed_sum=maxline))
    return dict(X=X,test_H=H,windows=[n,m],nonzero=[sum(abs(z)>1e-10 for z in f) for f in (A,J)],
                max_Z=round(max(z for _,_,z in scores),8),
                log_R=round(log(fsum(exp(z) for _,_,z in scores)/(n*m)),8),tests=reports)


def run():
    data=[]
    for j,H in [(17,13),(20,19),(24,29)]:
        X=1<<j
        start=X//8
        L=202
        a=signaltable(start,L,H)
        b=signaltable(X-start-L+1,L,H)
        t=check(X,H,a,b,[.02,.03,.05,.07])
        t['mode']='true_reduced_H'
        t['segments_start']=[start,X-start-L+1]
        data.append(t)
    X=1<<20
    A=[float(i%4==0 or 115<=i<186) for i in range(510)]
    J=[-1. if 230<=i<301 else float(i%4==0) for i in range(510)]
    t=check(X,45,A,J,[.5,1.,2.])
    t['mode']='dense_patch_toy'
    data.append(t)
    return data


if __name__=='__main__':
    data=run()
    if sys.argv[1:]==['--verify']:
        assert json.loads(Path(__file__).with_suffix('.json').read_text())==data
        print('ok')
    else:
        print(json.dumps(data,indent=2))
