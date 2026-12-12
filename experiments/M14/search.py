"""Select and mutate periodic reflection parameters on small folded worlds."""
from pathlib import Path
import json
import sys
import numpy as np
from fold import Band,Fold,Tape

# Each integer word supplies the metric, initial signal, run length and three
# (reflection step, row radius) instructions. Replay never needs a fitted world.
def decode(gene):
    i,j,s,*p=gene
    w=(.18,.27,.4,.55,.72,1.)[i]
    word=((5,12,27,51,100)[s],[(x/100,y/100) for x,y in zip(p[::2],p[1::2])])
    return w,j/100,word


def execute(b,k,cap,seed,steps,gene,root,cache):
    g=Fold(b,k)
    base=min(128,2**(k.bit_length()-1))
    w,mix,word=decode(gene)
    if w not in cache:
        cache.clear()
        cache[w]=Tape(b,w)
    sol=np.load(root/f'{b.N}-{base}-A2.npy')[:-1]
    x,v,i=cache[w].evolve(g,cap,2.,seed,steps,init=1+mix*(sol-1),word=word,quiet=True)
    return x,dict(N0=b.N,k=k,cap=cap,seed=seed,steps=steps,gene=gene,
                  score=float(v),iteration=i,tau=float(np.max(abs(b.M@x-b.cnt)/np.sqrt(b.cnt))))


def train(root,cap,gen):
    b=Band(4096)
    rng=np.random.default_rng(105+cap)
    start=16 if cap==2 else 28
    cache={}
    archive=[]
    for i in range(gen):
        if i<6:
            a=int(rng.integers(42,111))
            gene=[i,0 if i%2==0 else 100,2,a,195,a,195,a,195]
        else:
            gene=archive[rng.integers(min(5,len(archive)))]['gene'].copy()
            for _ in range(int(rng.integers(1,5))):
                j=int(rng.integers(len(gene)))
                low=[0,-20,0,25,164,25,164,25,164][j]
                high=[6,151,5,134,209,134,209,134,209][j]
                gene[j]=int(rng.integers(low,high))
        k=start if not archive else max(start,archive[0]['k']+int(archive[0]['tau']<=2+1e-8))
        _,r=execute(b,k,cap,i,1900,gene,root,cache)
        archive.append(r)
        # Favor the last success, and the closest failures at the current edge.
        archive.sort(key=lambda r:(r['k']+(r['tau']<=2+1e-8),-r['score'],-r['iteration']),reverse=True)
        print(json.dumps(r),flush=True)


if __name__=='__main__':
    train(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
