"""Exact one-cell parity oracle; no access to the hidden word in recover()."""
from collections import Counter
from math import lcm
import json
from pathlib import Path
from random import Random


def parity(word, query):
    d, q, r = query
    support = word & (word >> d)
    if q >= support.bit_length():
        return (support>>r)&1
    mask = ((1 << (q*((support.bit_length()+q-1)//q)))-1)//((1 << q)-1)
    return (support & (mask << r)).bit_count() & 1


def questions(L, mods):
    """Core queries by layer, followed by candidates for the last bit."""
    for m in range(1, L//2+1):
        d = L-m
        q = next((q for q in mods if m % q), None)
        if q is not None:
            yield m, [(d,q,0)] + ([(d,q,m%q)] if m<d else [])
        else:
            yield m, [(d,mods[0],0)] if m<d else []


def cells(L, mods):
    for d in range(L+1):
        for q in mods:
            for r in range(min(q, L-d+1)):
                yield d, q, r


def recover(L, mods, ask):
    """Only ask(d,q,r) gives a bit. Comparing hypothetical words is local."""
    mods = tuple(sorted(set(mods)))
    M = lcm(*mods)
    assert mods and min(mods)>0 and 1<=L<3*M
    candidates = [1 | (1<<L)]
    for m, qs in questions(L, mods):
        d = L-m
        bits = [ask(query) for query in qs]
        next_words = []
        for w in candidates:
            if m == M:
                pair = (bits[0]^parity(w,qs[0])) if m<d else None
                for t in (0,1):
                    plus = ((t^pair)<<d) if m<d else 0
                    next_words.append(w | (t<<m) | plus)
            else:
                z = w | ((bits[0]^parity(w,qs[0])) << d)
                if m<d:
                    z |= (bits[1]^parity(w,qs[1])) << m
                next_words.append(z)
        candidates = next_words
    if len(candidates)==1:
        return candidates[0], None
    a,b = candidates
    q = next(query for query in cells(L,mods) if parity(a,query)!=parity(b,query))
    return (a if ask(q)==parity(a,q) else b), (a,b,q)


def positions(w):
    return [i for i in range(w.bit_length()) if (w>>i)&1]


def run_word(L,mods,word):
    transcript = []
    def ask(query):
        reply = parity(word,query)
        transcript.append((query, reply))
        return reply
    decoded, decision = recover(L,mods,ask)
    assert word==decoded and len(transcript)==L-1
    assert len(set(q for q,_ in transcript))==L-1
    return decision,transcript


def minimal(L,mods):
    """Find a small subset of first transcripts forcing different last queries.
    This test concerns only the prescribed prefix.
    """
    pool = set(cells(L,mods))
    witness=[]
    for mid in range(1<<(L-1)):
        w = 1 | (mid<<1) | (1<<L)
        decision, transcript = run_word(L,mods,w)
        a,b,chosen=decision
        stay={q for q in pool if parity(a,q)!=parity(b,q)}
        if stay!=pool:
            pool=stay
            witness.append(dict(a=positions(a),b=positions(b),chosen=chosen,
                                remaining=len(pool)))
        if not pool:
            break
    return dict(L=L,mods=mods,universal_last=sorted(pool),witness=witness)


def collision(mods):
    M=lcm(*mods)
    a=1 | (1<<M) | (1<<(3*M))
    b=1 | (1<<(2*M)) | (1<<(3*M))
    assert all(parity(a,q)==parity(b,q) for q in cells(3*M,mods))
    return dict(L=3*M,a=positions(a),b=positions(b))


def exact_length(mods,L):
    M=lcm(*mods)
    assert L>=3*M
    if L%M==0:
        a,b={0,M,L},{0,L-M,L}
        target=M
    else:
        h=L-3*M
        a={x+t for x in (0,M,3*M) for t in (0,h)}
        b={x+t for x in (0,2*M,3*M) for t in (0,h)}
        target=M+h
    assert max(a)==max(b)==L
    assert target in {x+y for x in a for y in a}
    assert target not in {x+y for x in b for y in b}
    for q in mods:
        assert Counter((x%q,y-x) for x in a for y in a)==Counter((x%q,y-x) for x in b for y in b)


def combined():
    """At the first shared diameter, each individual modulus admits a collision."""
    out = []
    for q, aa, bb in ((2,(0,2,3,5,6,9),(0,3,4,6,7,9)),(3,(0,3,9),(0,6,9))):
        a = sum(1<<x for x in aa)
        b = sum(1<<x for x in bb)
        assert all(parity(a,c)==parity(b,c) for c in cells(9,(q,)))
        c = next(c for c in cells(9,(5-q,)) if parity(a,c)!=parity(b,c))
        out.append(dict(hidden_by=q,a=aa,b=bb,split=c))
    return out


def suite(mods):
    M=lcm(*mods)
    hist=Counter()
    example=None
    total=0
    for L in range(1,3*M):
        for mid in range(1<<(L-1)):
            word = 1 | (mid<<1) | (1<<L)
            decision,transcript=run_word(L,mods,word)
            total+=1
            if decision and L==3*M-1:
                a,b,q=decision
                hist[q]+=1
                if example is None or q[0]>example['last'][0]:
                    example=dict(a=positions(a),b=positions(b),last=q,
                                 trace=transcript,actual=positions(word))
    return dict(mods=mods,M=M,tested=total,boundary=collision(mods),
                last_L=3*M-1,hist=[[q,n] for q,n in sorted(hist.items())],
                example=example)


if __name__=='__main__':
    cases=[suite(mods) for mods in ((1,), (2,), (3,), (4,), (5,), (2,3))]
    last=[minimal(L,(2,3)) for L in (15,16,17)]
    rng=Random(127)
    larger=[]
    for mods in [(4,6),(8,9),(3,4,5)]:
        M=lcm(*mods)
        lengths=[2*M-1,2*M,2*M+1,3*M-1]
        for L in lengths:
            for _ in range(64):
                word=1 | (rng.getrandbits(L-1)<<1) | (1<<L)
                run_word(L,mods,word)
        larger.append(dict(mods=mods,lengths=lengths,per_length=64,boundary=collision(mods)))
    for c in cases+larger:
        M=lcm(*c['mods'])
        for L in range(3*M,6*M+1):
            exact_length(c['mods'],L)
        c['integer_collision_range']=[3*M,6*M]
    report = dict(order='distance, modulus, residue',combined=combined(),
                  tests=sum(c['tested'] for c in cases),
                  cases=cases,extra=larger,fixed_last=last)
    Path(__file__).with_name('bits.json').write_text(json.dumps(report,indent=1)+'\n')
    print('Exhaustive',report['tests'],'additional',sum(i['per_length']*len(i['lengths']) for i in larger))
    for c in cases:
        print(c['mods'], c['last_L'], c['hist'])
    for x in last:
        print(x['L'],x['universal_last'],len(x['witness']))
