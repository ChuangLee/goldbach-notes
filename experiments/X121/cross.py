"""Cross-check the three independent examples on the observable in each note.
The pump check uses finite-time uniformization; the argument for arbitrary
control words is by symmetry in transplant/PUMP.md, not by sampling.
"""
from itertools import permutations,combinations,product
from collections import Counter
from math import isqrt,fsum,exp
import json


def aging():
    n=4849846
    cards=(3,5,7,11,13,17,19)
    X=((547,2861,13567,35531,113051,21319),(911,859,13567,35531,113051,21319))
    Y=((20749,135851,1429,1871,113051,21319),(17291,48907,2381,1123,13567,35531))
    for side in X+Y:
        assert all(all(p%d for d in range(2,isqrt(p)+1)) for p in side)
        hits=[{q for q in cards if (n-p)%q==0} for p in side]
        assert sorted(map(len,hits))==[3,3,4,4,4,4]
        assert [sum(q in h for h in hits) for q in cards]==[3,3,3,3,2,4,4]
    def read(case,active):
        return tuple(sum(all((n-p)%q for q in active) for p in group) for group in case)
    for j in range(8):
        assert Counter(read(X,u) for u in combinations(cards,j))==Counter(read(Y,u) for u in combinations(cards,j))
    out=[]
    for case in [X,Y]:
        hist=Counter()
        for order in permutations(cards):
            w=''.join('1' if len(set(read(case,order[:j])))==2 else '0' for j in range(8))
            hist[w]+=1
            assert ('0' in w.strip('0'))==(w[2:5]=='101')
        out.append([hist['00101000'],sum(c for w,c in hist.items() if w[3:5]=='11')])
    assert out==[[0,288],[48,144]]
    return out


def ballots(n):
    m=n-1
    all_edges=[(i,j) for i in range(n) for j in range(i+1,n) if (i,j)!=(0,m)]+[(m,0)]
    def voter(S,reverse):
        edges=[(j,m) for j in range(1,m) if j not in S]
        p,q=S[1:3]
        move=[(0,p),(p,q)]
        if q==m:
            move+=[(0,next(i for i in range(1,m) if i!=p))]
        edges+=move[::-1] if reverse else move
        for i in range(2,len(S)-1):
            edges+=[(S[i],S[i+1]),(0,S[i])]
        edges+=[(m,0)]
        edges+=[e for e in all_edges if e not in edges]
        assert Counter(edges)==Counter(all_edges)
        return edges
    def answer(edges,mask):
        path=[]
        for i,j in edges:
            if mask>>i&1:
                mask&=~(1<<j)
            path.append(mask&(1|1<<m))
        assert mask.bit_count()==1
        return mask,path
    cases=0
    for mask in range(1,1<<n):
        S=[i for i in range(n) if mask>>i&1]
        if not (min(S)==0 and max(S)==m and len(S)>=3):
            continue
        left,right=voter(S,False),voter(S,True)
        for t in range(1,1<<n):
            a,b=answer(left,t),answer(right,t)
            assert (a!=b)==(t==mask)==(a[0]!=b[0])
            if t==mask:
                assert (a[0]==1<<m)==(len(S)%2==1)
        cases+=1
    assert cases==2**(n-2)-1
    return dict(items=n,trigger_sets=cases,tests=cases*(2**n-1))


def pump(bits,skip=None):
    d=len(bits)
    size=6*d+2
    def u(i,r):
        return 6*i+r
    def mid(i,w,a):
        return 6*i-4+2*w+a
    e=(u(d,0),u(d,1))
    edges=[e]
    for i in range(1,d+1):
        for w,a in product(range(2),repeat=2):
            k=mid(i,w,a)
            edges+=[(u(i-1,a),k),(k,u(i,w^a))]
    assert max(Counter(t for edge in edges for t in edge).values())<=4
    # Q has rows for source states. Propagate both the probability vector and
    # the expected integral along each oriented edge using a single augmented
    # generator. The Poisson step has mean at most 4.
    def step(state,mode,duration):
        m=[1]*size
        if mode==0:
            m[0]=2
        if 1<=mode<=d:
            for a in range(2):
                m[mid(mode,bits[mode-1],a)]=2
        term=state
        prob=exp(-4*duration)
        val=[p*prob for p in term]
        for k in range(1,42):
            advance=term[:]
            for idx,(i,j) in enumerate(edges):
                c=2 if mode==d+1 and idx==0 else 1
                flux=c*(term[i]/m[i]-term[j]/m[j])/4
                advance[i]-=flux
                advance[j]+=flux
                advance[size+idx]+=flux
            term=advance
            prob*=4*duration/k
            val=[a+b*prob for a,b in zip(val,term)]
        return val
    word=[(0,1)]*12+[(i,.4) for i in range(1,d+1)]
    word=word+[(d+1,.15)]+word[::-1]
    word=[pair for pair in word if pair[0]!=skip]
    q=[1/size]*size
    for _ in range(1300):
        state=q+[0.]*len(edges)
        for mode,t in word:
            state=step(state,mode,t)
        freq=state[:size]
        norm=fsum(freq)
        assert abs(norm-1)<1e-12
        freq=[x/norm for x in freq]
        if max(abs(a-b) for a,b in zip(q,freq))<2e-14:
            return state[size:]
        q=freq
    raise ArithmeticError("no fixed point at this tolerance")


def check_pump(d):
    base=pump([0]*d)[0]
    assert (-1)**d*base>1e-10
    for bits in product(range(2),repeat=d):
        assert abs(pump(bits)[0]-(-1)**sum(bits)*base)<1e-11
    for skip in range(d+2):
        assert max(map(abs,pump([0]*d,skip)))<1e-11
    return dict(depth=d,terminal_at_zero=round(base,11),all_signs=2**d,deletions=d+2)


def steering():
    boundaries={}
    for n in (4,6):
        v=list(product((1,-1),repeat=n))
        w=[s for s in v if s.count(-1)%2==0]
        assert len({s[:-1] for s in w})==2**(n-1)
        sizes=[]
        for assignments in (v,w):
            def visible(ids,sign):
                return Counter(tuple(s[i]*s[(i+1)%n]*(sign if i==0 else 1)
                                     for i in ids) for s in assignments)
            sizes.append(min(len(ids) for r in range(1,n+1) for ids in combinations(range(n),r)
                             if visible(ids,1)!=visible(ids,-1)))
        assert sizes==[n,n//2]
        boundaries[n]=sizes
    overlap=Counter((s,s+t,t) for s,t in product((1,-1),repeat=2)) & Counter(
        (-s,s-t,t) for s,t in product((1,-1),repeat=2))
    assert sum(overlap.values())==2
    return dict(order=boundaries,multiple_common=sorted(overlap))


def experiment():
    return dict(counter=steering(),physics=aging(),choice=[ballots(n) for n in (4,6,8)],
                pump=[check_pump(n) for n in (1,2)])


if __name__=="__main__":
    print(json.dumps(experiment(),separators=(",",":")))
