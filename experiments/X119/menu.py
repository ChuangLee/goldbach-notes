"""X119. Two selectable bits on genuine pairs, at most two bit probes per run.

From the repository root: python3 -B experiments/X119/menu.py
All early choices below are independent of the table. Enumeration uses exact integers.
"""
from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import product, combinations
import json

PRIMES = (5, 7, 11)
BASE = 131358
TRANSFER = 2**20
MISSING = 197722


def label(x):
    for p in (2, 3, *PRIMES):
        if x % p == 0:
            return PRIMES.index(p) if p in PRIMES and x > p else None
    return None


def table(N):
    witnesses = defaultdict(list)
    for x in range(N//3, N//2):
        i, j = label(x), label(N-x)
        if i is not None and j is not None:
            s = 1 if (N-x) % 4 == 1 else -1
            witnesses[s,i,j].append(x)
    return witnesses


def u(s,j,mode):
    return s if mode=='s' else s*(1 if j == mode else -1)


# Available masks: s itself, and individual signed indicators u_0 and u_1.
# Conditional average of the two choices equals s times the indicator j==p.
MASKS = {0: (('s',1),(0,1)), 1: (('s',1),(1,1)), 2: ((0,-1),(1,-1))}
BITS = ('s','i','j','t','z','k')


def seeds():
    """36 equally likely public instructions. Each runtime gets two answers."""
    for p, c, d, e in product(range(3),range(2),range(3),(-1,1)):
        mask, sign = MASKS[p][c]
        yield p, mask, sign, 'i' if d==0 else 'z', e


def predict(row, coin):
    s,i,j,t,z,k = row
    p, mask, sign, which, e = coin
    a = sign*u(s,j,mask)
    # The second question tests a subset of a single field.
    v = ((i if which=='i' else z)-p-1) % 3
    b = (1 if v==1 else -1) if which=='i' else (1 if v==0 else -1 if v==2 else e)
    return a*b


def target(row):
    s,i,j,t,z,k = row
    return s if z==i else -s if z==(i+1)%3 else 0


def old_witness(rows):
    """Stronger old reader: two entire fields, both adaptively chosen.

    Zero conditional sign for every transcript of such a tree. Also covers
    arbitrary old binary recodings, field repetitions and randomized trees.
    """
    for a,b in combinations(range(len(BITS)),2):
        m=Counter()
        for r in rows:
            m[r[a],r[b]] += target(r)
        assert not any(m.values()),(a,b,m)
    return len(list(combinations(BITS,2)))


def one_row(keys):
    # Single-bit claims for arbitrary scalar rules use the median argument in MENU.
    # Finite replay checks that each pair of columns has a common representative.
    common={}
    for s in (-1,1):
        cells=[{j for ss,ii,j in keys if ss==s and ii==i} for i in range(3)]
        assert all(cells)
        common[s] = [sorted(a&b) for a,b in combinations(cells,2)]
    return all(all(z) for z in common.values())


def solo_selectors(keys):
    # When u_p is fixed for all time, an old i query can reproduce the simulated
    # j, and a single s query reproduces u_p on those representatives.
    out=[]
    for p in (0,1):
        v=[min(j for j in range(3) if j not in (p,i)) for i in range(3)]
        for i,s in product(range(3),(-1,1)):
            assert (s,i,v[i]) in keys and u(s,v[i],p)==-s
        out.append(v)
    return out


def run(N):
    w=table(N)
    full = {(s,i,j) for s,i,j in product((-1,1),range(3),range(3)) if i!=j}
    rec=dict(N=N, counts=[[s,i,j,len(xs)] for (s,i,j),xs in sorted(w.items())],
             witnesses=[[xs[0],N-xs[0],*key] for key,xs in sorted(w.items())],
             pairwise_overlap=one_row(w))
    if N==MISSING:
        assert N%7==0 and not rec['pairwise_overlap']
        # For i=1 the pair (1,0) survives because 5 can precede 7.
        # For i=2, j is forced to zero. For i=0 it cannot be zero.
        support={(0,1),(0,2),(1,0),(1,1),(2,0)}
        assert set(w)=={(s,i,j) for s in (-1,1) for i,j in support}
        def local_target(s,i,j):
            return -s if i==0 else s if i==2 else 1
        hard=[(s,i,j) for s,i,j in w if (i,j) in {(0,1),(2,0)}]
        for a in range(3):
            m=Counter()
            for r in hard:
                m[r[a]] += local_target(*r)
            assert not any(m.values())
        # Use u_0 one third of the time and a one-bit randomized
        # indicator of i=1 (unbiased outside) two thirds of the time.
        assert min(local_target(s,i,j)*(u(s,j,0)+2*(i==1)) for s,i,j in w)==1
        rec.update(first_wrong_pair=[1,0],solo_breaks=True,
                   one_question_new='2/3',one_question_old='1/2')
        return rec
    assert not any(N%p==0 for p in PRIMES)
    assert set(w)==full and rec['pairwise_overlap']
    rows=[a+b for a,b in product(w,repeat=2) if target(a+b)]
    assert len(rows)==96
    views=old_witness(rows)
    wins=Counter(sum(predict(r,seed)==target(r) for seed in seeds()) for r in rows)
    assert wins=={20:96}
    # Only the proof uses the latent j, to verify what each seed mixture reveals.
    assert all(sum(sign*u(s,j,mask) for mask,sign in MASKS[p]) == 2*s*(j==p)
               for s,i,j in w for p in range(3))
    # A fixed input state is chosen before the coin. Reversing the order loses it.
    assert all(min(predict(r,coin)*target(r) for r in rows)==-1 for coin in seeds())
    # Repeated physical originals with the same report must have the same effect.
    nphys=sum(len(w[r[:3]])*len(w[r[3:]]) for r in rows)
    # A single fixed OLD strategy wins more often than our new protocol
    # under uniform sampling of physical pairs. The gain is minimax only.
    natural=sum(len(w[r[:3]])*len(w[r[3:]]) for r in rows
                if r[0]*(1 if r[4]==0 else -1)==target(r))
    assert 9*natural>5*nphys
    rec.update(physical_old_s_z0=[natural,nphys],n_records=sum(map(len,w.values())))
    rec.update(solo_selectors=solo_selectors(w),actual_ordered_pairs=nphys,
               support=len(rows),full_field_checks=views,coin_count=len(list(seeds())),
               correct_on_every_input=min(wins),old_worst='1/2',new_guarantee=str(Q(20,36)),
               query_limit=2,raw_right_joint_allowed='old can run identical protocol')
    return rec


if __name__ == '__main__':
    print(json.dumps([run(N) for N in (BASE,TRANSFER,MISSING)],sort_keys=True,indent=1))
