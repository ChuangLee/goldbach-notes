"""Check the held addresses against the pre-submitted group.py selectors."""
import json,sys
from math import prod,log2,isqrt
from collections import Counter
from extra import HERE,once,transfer
import group

TESTS=['old','single','group','prefix1','prefix4','prefix16','prefix64']


def trial(n,L):
    r,d=once(n,L,4 if L==14 else 5)
    info=dict(N=n,L=L,profiles=r['profiles'],rows=r['rows'])
    if r.get('missing') or not r.get('cost'):
        return dict(info,reason='missing initial questionnaire')
    R=1<<(L//2)
    full,_=transfer.source(str(n))
    ids=[k for k,t in full.items() if t[0]>=R]
    anchor,=set(r['query'])&set(ids)
    if len(ids)<2:
        return dict(info,reason='insufficient prices of one')
    proposed=group.design(n,ids,anchor)
    # Verify independently that the prices, old profiles and ALL of the
    # public menu agree on this group. Inspect the full factors only here.
    measured={k for k,c,a,w in d['rows'] if c==1 and a=={'1':1} and not any(w)}
    assert len(measured)==1 and measured<=set(ids)
    applied=dict(old=proposed['old'],single=proposed['single'],group=proposed['group'])
    applied.update(zip(TESTS[3:],proposed['pilots']))
    for k in [anchor,*[k for k in applied.values() if k]]:
        assert transfer.inspect(str(n),full[k])==(1,{1:1})
        assert not any(transfer.marks(str(n),full[k]))
    assert R**3>max(n-int(p) for p in ids)
    Y={p:(-1)**len(full[p]) for p in ids}
    prime=sum(v<0 for v in Y.values())
    loses=proposed['isolated']-prime
    # Verify isolated composites by independently counting the multiplicity
    # of each prime in the ground-truth factorization.
    occ=Counter(q for i in ids for q in full[i])
    err=[p for p in ids if len(full[p])>1 and all(occ[q]==1 for q in full[p])]
    assert len(err)==loses
    assert len(set(full[p][0] for p in err))==loses
    assert all(R<=full[p][0]<=isqrt(n) for p in err)
    sep={name:int(v is not None and Y[v]!=Y[anchor]) for name,v in applied.items()}
    witness={k:full[k] for k in [anchor,applied['group'],applied['old'],applied['single']] if k}
    return dict(info,anchor=anchor,price=r['cost'],chosen=proposed,success=sep,
                add=1,prime=prime,isolated_composites=loses,witness=witness,
                random=[sum(y!=Y[anchor] for y in Y.values()),len(ids)-1])


def collect():
    runs=[trial(n,L) for n,L in group.held()]
    summary={k:sum(t.get('success',{}).get(k,0) for t in runs) for k in TESTS}
    summary.update(cases=len(runs),absent=sum('reason' in t for t in runs),
                   count=sum(t['chosen']['count'] for t in runs if 'chosen' in t),
                   primes=sum(t.get('prime',0) for t in runs),
                   extra=sum(t.get('isolated_composites',0) for t in runs))
    return dict(summary=summary,runs=runs)


if __name__=='__main__':
    out=collect()
    raw=json.dumps(out,ensure_ascii=False,indent=2)+'\n'
    dst=HERE/'group.json'
    if '--check' in sys.argv:
        assert dst.read_text()==raw
    else:
        dst.write_text(raw)
    print(out['summary'])
    for row in out['runs']:
        if 'reason' in row or not row['success']['group']:
            print('failed',row['N'],row.get('witness'))
