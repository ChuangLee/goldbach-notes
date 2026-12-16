#!/usr/bin/env python3
"""X55 固定和地址实验，对照 ADAPTIVE.md。运行 python3 -B adaptive.py > adaptive.json。"""
from collections import Counter
from math import gcd, isqrt, lcm, log, prod
import json


def sieve(limit):
    v=bytearray([1])*(limit+1)
    v[:2]=b'\0\0'
    for k in range(2,isqrt(limit)+1):
        if v[k]:
            v[k*k::k]=bytes((limit-k*k)//k+1)
    return v


def primality(v,m):
    return m>=2 and bool(v[m])


def picked(v,r,D,t,exact_class=False):
    """选择只用小端的素性和 N mod D，不使用 N-p 的素性。"""
    out=[]
    for p in range(3,D**3+1,2):
        if p >= len(v):raise AssertionError((r,D,t,p))
        if not v[p] or gcd(r-p,D)!=1 or gcd(p,D)!=1:continue
        if exact_class and out and (p-out[0])%D:continue
        out.append(p)
        if len(out)>=t:return tuple(out)
    raise AssertionError((r,D,t))


def passes(v,N,pr):
    return bool(v[pr] and v[N-pr])


def match_data(n,bases,t,v):
    X=1<<n
    Q=prod(bases)
    phi=prod(p-1 for p in bases)
    menus={r:picked(v,r,Q,t,True) for r in range(0,Q,2)}
    assert max(map(max,menus.values()))<X//2
    blocks={}
    for r in menus:
        blocks.setdefault(len(range(X+(r-X)%Q,2*X,Q)),[]).append(r)
    rotate={r:b[(i+1)%len(b)] for b in blocks.values() for i,r in enumerate(b)}
    prior=tuple(p for p in range(3,100,2) if v[p])[:t]
    stats=[]
    for name in ('fixed','adaptive','rotate_classes'):
        first=[0]*(t+1)
        raw=0
        paired=0
        multiplicity=Counter()
        # 轮换只交换同样大小的类，真实地址上的菜单边际也完全相等
        for r in range(0,Q,2):
            menu=prior if name=='fixed' else menus[rotate[r] if name=='rotate_classes' else r]
            multiplicity[menu]+=len(range(X+(r-X)%Q,2*X,Q))
            for N in range(X+(r-X)%Q,2*X,Q):
                fs=[i for i,p in enumerate(menu,1) if passes(v,N,p)]
                first[fs[0] if fs else 0]+=1
                raw+=len(fs)
                paired+=len(fs)*(len(fs)-1)//2
        if name=='adaptive': saved=multiplicity
        if name=='rotate_classes': assert saved==multiplicity
        assert sum(first)==X//2
        stats.append(dict(method=name,first=first,ordered_by_query=raw,
                          unordered_hit_intersections=paired,
                          any_fraction=1-first[0]/(X//2),lower_count=raw-paired))
    return dict(n=n,Q=Q,t=t,classes=Q//2,any_tail=X%Q,one_query_density_main=Q/(phi*log(X)),
                max_p=max(map(max,menus.values())),results=stats)


def finite_control(N,v,simulate=False):
    """混用相互重叠的模数。第三问为两端同时变化的 affine pair。"""
    history=[]
    pairs=[]
    def read(d):
        history.append((d,N%d))
        return N%d
    def ask(p):
        pairs.append((p,N-p))
        return False if simulate else passes(v,N,p)
    r=read(6)
    if ask((5,7,11)[r//2]):return True
    s=read(5 if r else 7)
    if ask((13,17,19,23,29,31,37)[s]):return True
    read(4 if s%2 else 8)
    if ask(N//2+1):return True
    if ask((41,43,47,53)[(s+r)%4]):return True
    if ask((59,61,67)[(s*r+1)%3]):return True
    if not simulate:return False
    D=lcm(*(m for m,_ in history))
    r=N%D
    J=(N-r)//D
    rows=[]
    for i,(p,q) in enumerate(pairs):
        u=D//2 if i==2 else 0
        rows.append((u,p-u*J,D-u,q-(D-u)*J))
    return D,r,tuple(rows)


def merge_crt(first,modulus,value,prime):
    nxt=((value-first)*pow(modulus,-1,prime))%prime
    return first+modulus*nxt,modulus*prime


def wreck(X,D,r,rows,v,z):
    j0=(X-r+D-1)//D
    j1=(2*X-r+D-1)//D
    assert j1>j0
    pending=set(range(len(rows)))
    selected={}
    R,M=0,1
    leftover=None
    for ell in range(2,1000):
        if not v[ell] or D%ell==0:continue
        if ell>z and leftover is None:leftover=len(pending)
        roots={}
        for i in sorted(pending):
            a,b,c,d=rows[i]
            u,w=(a,b) if a%ell else (c,d)
            assert u%ell
            h=(-w*pow(u,-1,ell))%ell
            roots.setdefault(h,[]).append((i,u,w))
        if ell>z and not pending:break
        h=max(roots,key=lambda x:len(roots[x])) if roots else 0
        R,M=merge_crt(R,M,h,ell)
        for i,u,w in roots.get(h,[]):
            selected[i]=(u,w,ell)
            pending.remove(i)
    assert not pending and leftover is not None
    J=range(j0+(R-j0)%M,j1,M)
    bad=0
    first=None
    leakage=0
    for j in J:
        assert all((u*j+w)%p==0 for u,w,p in selected.values())
        if any(u*j+w==p for u,w,p in selected.values()):
            leakage+=1
            continue
        N=D*j+r
        assert not finite_control(N,v)
        bad+=1
        if first is None:first=N
    assert leakage<=len(rows)
    assert bad>=(j1-j0)//M-len(rows)
    return dict(D=D,r=r,H=j1-j0,M=M,j_residue=R,hard_after_sieving=leftover,
                guaranteed=max(0,(j1-j0)//M-len(rows)),bad=bad,first=first,lost_equals=leakage)


def adaptive_test(n,v):
    X=1<<n
    counts=Counter()
    actual=0
    for N in range(X,2*X,2):
        D,r,rows=finite_control(N,v,True)
        j=(N-r)//D
        assert all((a+c)==D and b+d==r for a,b,c,d in rows)
        union=any(passes(v,N,a*j+b) for a,b,c,d in rows)
        assert union==finite_control(N,v)
        actual+=union
        counts[(D,r,rows)]+=1
    assert len(set((D,r) for D,r,rows in counts))==len(counts)
    classes=[]
    exact=wrong=0
    for (D,r,rows),amount in sorted(counts.items()):
        assert (D,r,rows)==finite_control(r,v,True)
        res=wreck(X,D,r,rows,v,7)
        assert amount==res['H']
        classes.append(res)
        exact+=amount
        wrong+=amount*(2520//D)
    assert exact==X//2 and wrong>exact
    assert sum(k['bad'] for k in classes)<=exact-actual
    return dict(n=n,modalities=sorted(set(k['D'] for k in classes)),leaves=len(classes),N=exact,
        wrong_allow_multiples_to_2520=wrong,hit=actual,miss=exact-actual,
        CRT_constructed=sum(k['bad'] for k in classes),CRT_guaranteed=sum(k['guaranteed'] for k in classes),
        stats=classes)


def equal_boundary(v):
    rows=[(2,1),(1,4),(3,2)]
    ell=5
    first=[(a,b,j,a*j+b) for a,b in rows for j in range(9) if (a*j+b)%ell==0]
    assert len([(a,b,j,m) for a,b,j,m in first if v[m]])==3
    return dict(ell=ell,hits=first,prime_equal=[z for z in first if v[z[-1]]])


if __name__=='__main__':
    v=sieve(2**21)
    out=dict(status='数值',refs=['OAI-D1','Selberg','GRH-AP','CRT-exact'],adaptive=adaptive_test(20,v),
        equal_boundary=equal_boundary(v),
        primorial=[match_data(n,bases,4,v) for n,bases in
                   [(13,(2,3,5)),(17,(2,3,5,7)),(20,(2,3,5,7,11))]])
    print(json.dumps(out,ensure_ascii=False,indent=2))
