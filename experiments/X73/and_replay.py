"""AND.md. Exact finite checks, including all column strategies in both examples."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import math
import json
import numpy as np


def parity(x):
    return bin(x).count("1") & 1


def replay(case, seed):
    L, r, D = case["L"], case["r"], case["checks"]
    forms = case["forms"]
    checks = []
    M = 1 << r
    for form in forms:
        ij = [j for j in range(L) if (form >> (r*j)) % M]
        assert len(ij) == 2
        i,j = ij
        checks.append((i,j,(form>>(r*i))%M,(form>>(r*j))%M))
    words = np.array([sum(parity(form & u) << j for j,form in enumerate(forms))
                      for u in range(1 << (r*L))])
    assert len(set(words)) == case["code_size"]
    rng=np.random.default_rng(seed)
    trials = list(range(1<<D)) if D<=12 else list(map(int,rng.integers(0,1<<D,400)))
    def distance(target):
        return min(bin(int(w)^target).count("1") for w in words)
    target = max(trials,key=distance)
    dist=distance(target)
    assert dist > D/10
    d=case["dual_distance"]
    total_small = 0
    for k in range(1,d):
        for S in combinations(range(D),k):
            mask = sum(1<<j for j in S)
            consistent = np.flatnonzero((target^words)&mask==0)
            assert len(consistent) == len(words)//(1<<k)
            witness = int(consistent[0])
            for j in S:
                l,h,a,c = checks[j]
                u,v = (witness>>(r*l))%M,(witness>>(r*h))%M
                assert parity(a&u)^parity(c&v)==(target>>j)&1
                # The same global witness wins every column at once.
                for y in range(M):
                    B = [parity(y & ((witness>>(r*i))%M)) for i in range(L)]
                    assert B[l]==parity(y&u) and B[h]==parity(y&v)
            total_small += 1
    assert total_small==sum(math.comb(D,k) for k in range(1,d))
    # b_l is an arbitrary Boolean function on M questions. Its 2**M possibilities
    # are bit masks. Unary Walsh agreement table per function mask.
    labels=np.array([sum(parity(y&u)<<y for y in range(M)) for u in range(M)])
    choices=1<<M
    allmask=choices-1
    agree=allmask ^ (np.arange(choices)[:,None]^labels[None,:])
    weight=np.array([bin(i).count("1") for i in range(choices)])
    assert np.max((weight[agree] > 3*M/4).sum(1))==1
    T=[]
    for j,(l,h,a,c) in enumerate(checks):
        pay=np.zeros((2,choices,choices),dtype=np.int16)
        for u in range(M):
            for v in range(M):
                sign = parity(a&u)^parity(c&v)
                scores=weight[agree[:,u,None]&agree[None,:,v]]
                pay[sign] = np.maximum(pay[sign],scores)
        assert np.max(pay.sum(0))<=3*M//2
        T.append((l,h,pay[(target>>j)&1]))
    best=-1
    best_point=None
    count=1<<(M*L)
    for start in range(0,count,8192):
        ids=np.arange(start,min(start+8192,count))
        strategies = (ids[None,:]>>(np.arange(L)[:,None]*M)) % choices
        total=np.zeros(len(ids),dtype=np.int16)
        for l,h,A in T:
            total+=A[strategies[l],strategies[h]]
        idx=total.argmax()
        if total[idx]>best:
            best=int(total[idx])
            best_point=int(ids[idx])
    full=F(best,D*M)
    assert 1-F(dist,2*D)<=full<=1-F(dist,4*D)
    # Were Walsh uniqueness removed, set every omega and b to +1.
    for l,h,a,c in checks:
        assert {parity(a&u)^parity(c&v) for u in range(M) for v in range(M)}=={0,1}
    # Exact BHHS expectation by hypergeometric split vs pair inclusion probability.
    size=d-1
    half=math.lcm(D,M)
    N=2*half
    split=sum(F(math.comb(half,i)*math.comb(half,size-i),math.comb(N,size)) *
                  F(N**2*i*(size-i),size**2*half**2) for i in range(size+1))
    assert split==F(N*(size-1),size*(N-1))
    return {
        "input_L_r_D":[L,r,D],"full_columns":M,"target_bits":target,
        "dual_distance":d,"distance":dist,"small_nonempty_row_sets":total_small,
        "free_game_subvalue":"1","full_opt":str(full),
        "full_opt_upper":str(1-F(dist,4*D)),
        "column_strategies_enumerated":count,"winning_strategy_id":best_point,
        "induced_normalization_check":[N,size,str(split)],
        "removed_orthogonality_full_opt":"1",
    }


def bad_estimator():
    z=[F(3,4),F(3,4)]
    y=[F(1),F(0)]
    Pz,Py=sum(z)/2,sum(y)/2
    mean=F(0)
    for Qz,Qy in zip(z,y):
        old=abs(Pz-Qz)
        loss=Pz-(Py if Qy>Qz else Pz)
        new=Pz-Qz+((Qy-Py) if Qy>Qz else (Qz-Pz))
        assert new>=loss and old==0
        mean+=loss/2
    assert mean==F(1,8)
    return {"old_rhs":"0","loss_first_event":"1/4","expected_loss":str(mean)}


if __name__=="__main__":
    data=json.loads(Path(__file__).with_name("code_replay.json").read_text())
    print(json.dumps({"original":replay(data["original"],7516),
        "transfer":replay(data["transfer"],7829),
        "lemma_8_12":bad_estimator()},sort_keys=True,indent=2))
