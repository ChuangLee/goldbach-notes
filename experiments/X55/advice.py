#!/usr/bin/env python3
"""两位任意读数与四个单问策略。先固化全部选择和漏点证书，再读大端素性。"""
from fractions import Fraction
from math import gcd,isqrt,prod
from collections import Counter
from hashlib import sha256
from adaptive import merge_crt,sieve
import json

SMALL=(2,3,5,7,11)
P=prod(SMALL)
NEXT=(13,17,19,23)


def program(N,i):
    # 两级策略只读取模 d0 和可能附加的一个小模
    d0,trigger,addon=((6,0,5),(10,4,7),(14,2,11),(22,14,3))[i]
    D=d0*addon if N%d0==trigger else d0
    r=N%D
    for p in range(31+i*40,1000,2):
        if gcd(r-p,D)==1 and all(p%q for q in range(2,isqrt(p)+1)):
            return D,r,p
    raise AssertionError('空表')


def fixed_table():
    expected=[Fraction(0) for _ in range(4)]
    observed=[0]*4
    loads=Counter()
    rows={}
    for N in range(0,P,2):
        answers=[program(N,i) for i in range(4)]
        assert len({p for _,_,p in answers})==4
        rem=[]
        for i,(D,r,p) in enumerate(answers):
            assert D%2==0 and P%D==0 and gcd(r-p,D)==1
            expected[i]+=prod(Fraction(ell-1,ell) for ell in SMALL if D%ell)
            if gcd(N-p,P)==1:
                rem.append(p)
                observed[i]+=1
        loads[len(rem)]+=1
        rows[N]=(tuple(p for D,r,p in answers),tuple(rem))
    assert observed==expected
    return rows,dict(marginal_survival=observed,exact_marginal_expectation=[str(e) for e in expected],
        joint_histogram=dict(loads),mean_left=str(sum(expected)/(P//2)),
        wrong_using_only_joint_D=4,kept_small_leaves=sum(c for r,c in loads.items() if r<=2))


def forced_misses(X,rows,cap=2):
    seen=set()
    branches=0
    for r,(menu,rem) in rows.items():
        if len(rem)>cap:continue
        def recurse(y,M,pending,i):
            nonlocal branches
            if not pending:
                branches+=1
                for N in range(X+(y-X)%M,2*X,M):
                    assert N not in seen and N%P==r
                    assert all(1<gcd(N-p,M)<N-p for p in menu)
                    seen.add(N)
                return
            ell=NEXT[i]
            for h in sorted({p%ell for p in pending}):
                u,z=merge_crt(y,M,h,ell)
                recurse(u,z,[p for p in pending if p%ell!=h],i+1)
        recurse(r,P,rem,0)
    return branches,seen


def run(n,rows):
    X=1<<n
    branches,bad=forced_misses(X,rows)
    v=sieve(2*X)
    true_hits=moved=0
    by_word=[0]*4
    selected=Counter()
    labels=sha256()
    for r,(menu,rem) in rows.items():
        codes=[]
        flags=[]
        for N in range(X+(r-X)%P,2*X,P):
            f=sum(v[N-p]<<i for i,p in enumerate(menu))
            assert N not in bad or not f
            for i in range(4):by_word[i]+=(f>>i)&1
            code=(f&-f).bit_length()-1 if f else 0
            assert bool(f)==bool(f&(1<<code))
            true_hits+=bool(f)
            flags.append(f)
            codes.append(code)
            selected[code]+=1
        # 在相同完整菜单内循环挪动标签。每张菜单和各标签的边际同时不变。
        moved+=sum(bool(f&(1<<c)) for f,c in zip(flags,codes[1:]+codes[:1]))
        labels.update(bytes(codes))
    assert sum(selected.values())==X//2
    return dict(n=n,count=X//2,word_hits=by_word,best_fixed=max(by_word),
                arbitrary_two_bits=true_hits,rotate_in_leaf=moved,
                selected_histogram=dict(selected),guaranteed_misses=len(bad),
                sample=min(bad,default=None),terminal_paths=branches,
                label_hash_by_even_residue=labels.hexdigest())


if __name__=='__main__':
    rows,info=fixed_table()
    data=[run(n,rows) for n in (19,21,23)]
    print(json.dumps(dict(status='数值',refs=['CRT-exact','Mertens'],
        common_primorial=P,word_count=4,queries_per_word=1,small_sieve=info,experiments=data),
        ensure_ascii=False,indent=2))
