"""Compact the frontiers, selected programs and replayable pure vectors."""
import json
from pathlib import Path
import sys
import numpy as np
from fold import Band,Fold,Tape
from transfer import winner,execute

here=Path(__file__).resolve().parent


def read(root,name):
    return list(map(json.loads,(root/(name+'.jsonl')).read_text().splitlines()))


def write(name,rows):
    with (here/(name+'.jsonl')).open('w') as f:
        for r in rows:
            print(json.dumps(r,separators=(',',':'),allow_nan=False),file=f)


def decode(row):
    return np.array(row['x'],float)/row['scale']


def check(row,b):
    x=decode(row)
    g=Fold(b,row['k'])
    g.check(x)
    assert x.max()<=row['cap']
    tau=float(np.max(abs(b.M@x-b.cnt)/b.tol(row['D'],1)))
    assert tau<=(2. if row['D']=='A' else 1.)+1.e-7
    return tau


def verify():
    rows=read(here,'worlds')
    for N in (4096,16384,65536):
        b=Band(N)
        for r in rows:
            if r['N0']==N:
                print(r['N0'],r['D'],r['cap'],r['k'],check(r,b))


def pack(root):
    leaf=read(root,'leaf')
    tree=[]
    trials=[]
    worlds=[]
    for cap in (2,4):
        train=read(root,f'evo{cap}')
        assert len(train)==120
        trials.extend(dict(r,case='train') for r in train)
        trials.extend(read(root,f'mid{cap}'))
        trials.extend(read(root,f'large{cap}'))
    for name in ['seam4','seam16','seam65','g4','g16','g65']:
        trials.extend(dict(r,case=name) for r in read(root,name))
    for N in (4096,16384,65536):
        b=Band(N)
        for r in read(root,f'tree{N}'):
            s,=[v for v in leaf if all(r[x]==v[x] for x in ('N0','D','tau','cap'))]
            r['leaf_only']=s['first_excluded']
            assert r['leaf_only'] is None or r['first_excluded']<=r['leaf_only']
            tree.append(r)

        def save(D,k,cap,x,how):
            row=dict(N0=N,D=D,k=k,cap=cap,how=how,scale=10**8,x=np.rint(x*10**8).astype(int).tolist())
            row['tau']=check(row,b)
            worlds.append(row)
        if N==4096:
            for cap in (2,4):
                r=winner(root,cap)
                x,_=execute(b,r['k'],cap,r['seed'],r['steps'],r['gene'],root/'sol',{})
                save('A',r['k'],cap,x,r)
        else:
            case='cold' if N==16384 else 'full'
            save('A',20,2,np.load(root/f'hit-{N}-20-2-33-{case}.npy'),case)
            a,steps=(.9,2500) if N==16384 else (.85,1000)
            x,_,_=Tape(b,.4).evolve(Fold(b,64),4.,1.995,0,steps,a,quiet=True)
            save('A',64,4,x,dict(weight=.4,tau=1.995,alpha=a,steps=steps,seed=0))
        k,cap=(256,4) if N==65536 else (32,2)
        save('G',k,cap,np.load(root/f'G-{N}-{k}-{cap}.npy'),'grun')
    assert len(tree)==45 and len(worlds)==9
    write('tree',tree)
    write('trials',trials)
    write('worlds',worlds)
    verify()


if __name__=='__main__':
    if len(sys.argv)==1:
        verify()
    else:
        pack(Path(sys.argv[1]))
