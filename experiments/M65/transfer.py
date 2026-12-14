"""Frozen-rule transfer. No optimization or refitting is available here."""
from hashlib import sha256
from minimal import HERE,keep,json,sys,write,m
from sample import FIXED

FROZEN='0c1baac323b575ae03b21b4a48c281bb00ca53b4986cda2da0499ede1421478d'
NS=[2**26+2*j for j in range(1,33)]


def rules():
    raw=(HERE/'proofs.json').read_bytes()
    if sha256(raw).hexdigest()!=FROZEN:
        raise ValueError('changed rule family')
    return {str(p['mask']):p['rules'] for p in json.loads(raw)['positive'] if len(keep(p['mask']))==6}


def score(g,bank):
    v={}
    for key,items in bank.items():
        r=m.retain(m.report(g,'mixed',5),keep(int(key)))
        v[key]=max(m.minor2(r,rule['weights'])['integer_lower'] for rule in items)
    v['fixed']=m.minor(m.report(g,'total',5),FIXED)['integer_lower']
    assert max(v.values())<=g[0][0]
    return v


def test(doc):
    bank=rules()
    assert [d['N'] for d in doc]==NS
    out=dict(frozen=FROZEN)
    for world in ['actual','shift210']:
        rows=[score(d[world],bank) for d in doc]
        out[world]={k:dict(positive=sum(d[k]>0 for d in rows),minimum=min(d[k] for d in rows),
                           first_failure=next((n for n,d in zip(NS,rows) if d[k]==0),None))
                    for k in rows[0]}
    return out


def run():
    bank=rules()
    if '--generate' in sys.argv or '--live' in sys.argv:
        from hitrows import matrices
        data=[dict(N=n,actual=g,shift210=s) for n in NS for g,s in [matrices(n,7)]]
        if '--generate' in sys.argv:
            write('octave.json',data)
    doc=json.loads((HERE/'octave.json').read_text())
    if '--live' in sys.argv:
        assert doc==data
    out=test(doc)
    if '--generate' in sys.argv:
        write('transfer.json',out)
    else:
        assert out==json.loads((HERE/'transfer.json').read_text())
    print(out)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    run()
