"""Share 18 sieves across 512 words. Positions correspond to a fixed CRT class."""
from math import isqrt
import json
from search import passes
from cube import HERE, primes


def pack(values):
    """Compress one byte per 0/1 into bits in little endian order."""
    n = int.from_bytes(values,'little')
    for shift in (7,14,28):
        n |= n>>shift
    return int.from_bytes(n.to_bytes(len(values),'little')[::8],'little')


def survivors(start,size,t,sieve):
    live = bytearray(b'\1')*size
    for p,a in sieve:
        j = (t-start)*a%p
        live[j::p] = bytes((size-1-j)//p+1)
    return pack(live)


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def solve(s,rough,answers,values):
    starts = [0]
    step = 1
    for p in primes(rough):
        bad = {(n-d)%p for n in values for d in (0,2)}
        starts = [r for u in starts for r in range(u,step*p,step) if r%p not in bad]
        step *= p
    if not starts:
        raise ValueError('local obstruction')
    sieve = [(p,pow(step,-1,p)) for p in primes(20000) if p>rough]
    needed = {z: [n-2*((z>>i)&1) for i,n in enumerate(values)]
              for z,n in enumerate(answers) if not n}
    for r in sorted(starts):
        initial = s['lo']+(r-s['lo'])%step
        for start in range(initial,s['hi']+1,step*2000000):
            if not needed:
                return
            size = min(2000000,(s['hi']-start)//step+1)
            live = {t:survivors(start,size,t,sieve) for t in {t for offsets in needed.values() for t in offsets}}
            for z,offsets in list(needed.items()):
                mask = live[offsets[0]]
                for t in offsets[1:]:
                    mask &= live[t]
                for j in indices(mask):
                    N = start+j*step
                    if (isqrt(N)==isqrt(N+2) and all(passes(N-t) for t in offsets)
                            and all(not passes(N-(2*n-2-t)) for t,n in zip(offsets,values))):
                        answers[z] = N
                        del needed[z]
                        break


def all_words(s):
    values = [n for n,_ in s['rows']]+[3]
    answers = [None]*(1<<len(values))
    solve(s,13,answers,values)
    first = answers.count(None)
    if first:
        solve(s,7,answers,values)
    if any(n is None for n in answers):
        raise ValueError('incomplete word search')
    return dict(order=values, rough=7, step=210, missed_at_13=first,N=answers)


if __name__=='__main__':
    print(json.dumps(all_words(json.loads((HERE/'frozen.json').read_text())),separators=(',',':')))
