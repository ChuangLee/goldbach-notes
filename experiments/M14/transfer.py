"""Replay one learned program and ablate the pulse, warm start and labels."""
import sys
import json
from pathlib import Path
import numpy as np
from search import Band,execute


def winner(root,cap):
    with (root/f'evo{cap}.jsonl').open() as f:
        return max((r for r in map(json.loads,f) if r['tau']<=2+1e-8),
                   key=lambda r:r['k'])


def run(root,N,cap,keys,steps,source,controls):
    b=Band(N)
    cache={}
    train=winner(root,cap)
    if source>=0:
        train=json.loads((root/f'evo{cap}.jsonl').read_text().splitlines()[source])
    for k in keys:
        for case in controls:
            gene=train['gene'].copy()
            if case=='flat':
                gene[3:]=[round(sum(gene[3::2])/3),round(sum(gene[4::2])/3)]*3
            if case=='cold':
                gene[1]=0
            M=b.M
            if case=='perm':
                # Keep the intervals, permute the AP column labels within each leaf.
                H=int(2*np.sqrt(N))
                ids=np.arange(b.n)
                rng=np.random.default_rng(14)
                for a in np.unique(b.P//H):
                    ix=np.flatnonzero(b.P//H==a)
                    ids[ix]=rng.permutation(ix)
                b.M=M[:,ids].tocsr()
                cache.clear()
            x,r=execute(b,k,cap,train['seed'],steps,gene,root/'sol',cache)
            if case=='perm':
                b.M=M
                cache.clear()
            r.update(case=case,source=train['seed'])
            if r['tau']<=2+1e-8 and case!='perm':
                np.save(root/f"hit-{N}-{k}-{cap}-{r['seed']}-{case}.npy",x)
            print(json.dumps(r),flush=True)


if __name__=='__main__':
    root,N,cap,ks,steps,source,cases=sys.argv[1:]
    run(Path(root),int(N),int(cap),list(map(int,ks.split(','))),int(steps),int(source),cases.split(','))
