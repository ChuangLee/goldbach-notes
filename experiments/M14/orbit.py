"""Three masks. A forbidden sum is a mutable symbol with the same move as a prime."""
import sys
import json
import numpy as np
from scipy.fft import rfft,irfft
from pathlib import Path
from band import Band

here=Path(__file__).resolve().parent


def play(b,row,steps=96,word='012',inject=None,seed=None,observe=None):
    # 2i+1 + 2j+1 = 2s  iff  i+j+(1-s) = 0. Work mod N in the
    # middle half of the sum domain so there are no wrapped triples.
    n=b.N
    u=b.P//2
    sums=np.arange(n//4,3*n//4+1)
    arena=[u,u,(1-sums)%n]
    on=np.asarray(row['x'])>0
    if seed is None:
        seed=(sums>n//2-row['k'])&(sums<=n//2)
    masks=[on.copy(),on.copy(),seed.copy()]
    if inject is not None:
        masks[2][n//4-inject]=False
    def key():
        return tuple(np.packbits(s,bitorder='little').tobytes() for s in masks)
    def spectrum(i):
        v=np.zeros(n)
        v[arena[i][masks[i]]]=1.
        return rfft(v)
    z=[spectrum(i) for i in range(3)]
    def turn(i):
        free=irfft(z[(i+1)%3]*z[(i+2)%3])[(-arena[i])%n]<.5
        assert not np.any(masks[i]&~free)
        masks[i]^=free
        z[i]=spectrum(i)
    if observe is not None:
        observe(masks)
    seen={}
    trace=[]
    best=None
    for t in range(steps+1):
        state=key()
        if state in seen:
            break
        seen[state]=t
        mass=[int(m.sum()) for m in masks]
        trace.append(mass)
        outside=np.flatnonzero(masks[2]&(abs(sums-n//2)>=row['k']))
        score=min(mass[:2])*len(outside)
        if best is None or score>best[0]:
            best=(score,t,state)
        if t<steps:
            for i in word:
                turn(int(i))
                if observe is not None:
                    observe(masks)
    cycle=t-seen[state]
    return dict(N0=n,D=row['D'],cap=row['cap'],k=row['k'],word=word,inject=inject,
                period=cycle or None,trace=trace,index=best[1],score=best[0],
                bits=[s.hex() for s in best[2]])


if __name__=='__main__':
    for row in map(json.loads,(here/'worlds.jsonl').read_text().splitlines()):
        b=Band(row['N0'])
        for inject in [None,0]:
            out=play(b,row,inject=inject)
            print(json.dumps(out,separators=(',',':')),flush=True)
