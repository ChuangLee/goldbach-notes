"""Independently verify shift masks, decoder, price and deletion witnesses."""
from itertools import product
from math import gcd,isqrt
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/'M60'
sys.path.insert(0,str(OLD))
from verify_words import sieve, verify


def read(path):
    return json.loads(path.read_text())


def dot(weights,mask):
    return sum(a*b for a,b in zip(weights,mask))


def columns(masks):
    return [[int(bool(m & (1<<i))) for m in masks] for i in range(9)]


def segmented(values,limit):
    """Exact sieve on all [n_i+1,n_i+limit]. Never cross out the prime itself."""
    masks = [0]*(limit+1)
    ps = list(sieve(isqrt(max(values)+limit)))
    for i,x in enumerate(values):
        live = bytearray(b'\1')*(limit+1)
        for p in ps:
            if p*p>x+limit:
                break
            j = max((-x)%p,p*p-x)
            if j<=limit:
                live[j::p] = bytes(1+(limit-j)//p)
        for j in range(1,limit+1):
            masks[j] |= live[j]<<i
    return masks


def smaller_moduli(cols,cap):
    # Multiplication by a unit preserves separation. Retain one vector per
    # orbit of the first nonzero coefficient, a divisor of the modulus.
    counts = {}
    for q in range(2,cap):
        seen = 0
        for w in product(range(q),repeat=len(cols[0])):
            a = next((v for v in w if v),0)
            if not a or gcd(a,q)!=a:
                continue
            seen += 1
            u = dot(w,cols[-1])%q
            if u==0:
                continue
            bits = 1
            for col in cols[:-1]:
                v = dot(w,col)%q
                bits |= ((bits<<v)|(bits>>(q-v))) & ((1<<q)-1)
                if bits & ((bits<<u)|(bits>>(q-u))):
                    break
            else:
                raise AssertionError((q,w))
        counts[q] = seen
    return counts


def audit(name,entry,words):
    a = entry['masks']
    cols = columns(a)
    w,q = ([1,-2,-1,1,1],6) if name=='five' else ([1,2,-1,-1,2,-2],10)
    lift = [dot(w,col) for col in cols]
    traces = {}
    recover = [set(),set()]
    mixed = {}
    for z in range(512):
        x = [1-(z>>i&1) for i in range(9)]
        s = tuple(sum(v for v,r in zip(x,c) if r) for c in zip(*cols))
        assert dot(w,s)==dot(lift,x)
        recover[x[8]].add(dot(w,s)%q)
        traces[z] = s
        mixed.setdefault(s,set()).add(x[8])
    assert not recover[0]&recover[1] and all(len(b)==1 for b in mixed.values())
    report = dict(w=w,coeff=lift,modulus=q,zero=sorted(recover[0]),one=sorted(recover[1]),
                  ruled_out=smaller_moduli(cols,q),cells=len(mixed),
                  examples=[[v,words['N'][v],traces[v]] for v in (54,310)])
    if name=='five':
        z = [2,-1,-1,0,1,0,-1,1]
        assert all(dot(z,c[:-1])==c[-1] for c in zip(*cols))
        report['column_lift'] = z
    if name=='six':
        assert traces[54]==(2,)*6
        # Both signed integral and strict fractional substitutes keep the anchor at zero.
        z = [0,-1,2,1,1,0,1,-1,0]
        assert all(dot(z,c)==2 and sum(c[:-1])==4 for c in zip(*cols))
        report['signed'] = z
        drop = []
        for j in range(6):
            v = next(t for t in range(256,512) if all(b==2 for i,b in enumerate(traces[t]) if i!=j))
            drop.append([j,v,words['N'][v],traces[v]])
        report['drop'] = drop
        assert all(u+v==4 for u,v in zip(traces[256],traces[511]))
        # Two distinct actual words per side, equal totals but a different anchor sum.
        out = {k:tuple(x+y for x,y in zip(traces[k[0]],traces[k[1]]))
               for k in ((0,54),(329,384))}
        assert out[0,54]==out[329,384]
        report['two_panel'] = [[0,54],[329,384],out[0,54]]
        report['mean_no_anchor'] = [256,511]
    return report


def certify():
    s = read(HERE/'shifts.json')
    old = read(OLD/'words.json')
    checked = verify(read(OLD/'frozen.json'),old)
    assert checked['N_mod_210']==[200] and checked['primes']==4608
    exact = segmented(old['order'],max(s['six']['h']))
    first = {}
    for h in range(2,len(exact),2):
        m = exact[h]
        if (m&255).bit_count()==4:
            first.setdefault(m,h)
    expected = read(HERE/'design.json')
    assert [[v,k] for k,v in first.items()]==expected['first_candidates']
    result = {}
    for key in ('five','six'):
        e = s[key]
        assert e['order']==old['order']
        assert e['h']==[first[m] for m in e['masks']]==expected[key]['h']
        result[key] = audit(key,e,old)
    c = s['chain']
    chain = segmented(c['order'],max(c['h']+c['backup']))
    assert [chain[h] for h in c['h']+c['backup']]==c['masks']+c['masks'][:5]
    return result


if __name__=='__main__':
    print(json.dumps(certify(),separators=(',',':')))
