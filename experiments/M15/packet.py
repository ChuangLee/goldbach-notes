"""Reduce the final operation to one join. Save a standalone, address-free packet."""
from grow import HERE,make,encode,json,np,run,audit


def dump(name,data):
    (HERE/name).write_text(json.dumps(data,separators=(',',':'),allow_nan=False)+'\n')


def packet(r):
    n=r['N']
    P,labels,L,W=encode(n,make())
    full=[L[labels.tolist().index(v)] for v in r['selected']]
    B,_,_=run(len(P),full[:-1])
    a=full[-1]
    _,idx,counts=np.unique(B[tuple(a.T)],return_index=True,return_counts=True)
    assert len(idx)==2
    partial=full[:-1]+[a[idx]]
    # Only these arrays enter the independent reverse pass.
    obj=dict(n=len(P),ops=[t.tolist() for t in partial],
             masks=[np.flatnonzero(m).tolist() for m in W])
    dump('packet%d.json'%len(P),obj)
    S,D,h=run(len(P),partial)
    axis=audit(P,S,D,[])
    sizes=np.bincount(B.ravel())[B]
    touched=(sizes!=np.bincount(S.ravel())[S]).sum(1)
    star=int(touched.argmax())
    return dict(N=n,halves=counts.tolist(),before=int(len(np.unique(B))),after=axis,
                pivot=star,decoded=int(P[star]),changed=int(touched[star]),history=h)


def probe():
    P,_,_,_=encode(4096,make())
    out={}
    for name,offsets in [('powers',[u for j in range(10) for u in (2**j,-2**j)]),
                         ('bilateral',[u for p in sorted(P)[:16] for u in (3*p,-3*p)]),
                         ('extras',[v for v in make() if v<0])]:
        _,_,letters,_=encode(4096,offsets)
        S,_,_=run(len(P),letters)
        out[name]={}
        for t in [4096,5762]:
            _,counts=np.unique(S[np.triu(np.add.outer(P,P)==t)],return_counts=True)
            out[name][t]=sorted(counts.tolist(),reverse=True)
    return out


if __name__=='__main__':
    rows=list(map(json.loads,(HERE/'birth.jsonl').read_text().splitlines()))
    dump('trigger.json',dict(controls=probe(),changes=[packet(r) for r in rows]))
