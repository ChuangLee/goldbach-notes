"""Expose the failures of a geometric template and of a model check."""
from collections import Counter
from fractions import Fraction
import sys,json
from extra import HERE,once,quotient,transfer,zero


def signed(pair,data):
    return sum(s*n*data[k] for s,bag in zip([1,-1],pair) for k,n in bag.items())


def holes(short=False):
    first={}
    if not short:
        for n in range(514,8794,2):
            report,d=once(n,14,4)
            if report.get('missing'):
                first.setdefault(report['rank'],n)
        assert first=={1:3258,2:8792}
    out=[]
    for N in [3258,8792]:
        r,data=once(N,14,4)
        opt=quotient.optimize(data)
        ids=opt['query']
        assert opt['complete'] and r['missing']
        Y={i:w[-2] for i,c,a,w in data['rows']}
        rows=transfer.source(str(N))[0]
        check=quotient.observe(data,ids,{k:Y[k] for k in ids})
        assert not check['recoverable'] and int(check['delta'])==signed(check['bags'],Y)
        cuts=[]
        for i in ids:
            z=quotient.observe(data,[j for j in ids if j!=i])
            assert not z['complete']
            cuts.append([i,z['rival']['residual_row']])
        out.append(dict(instance=r,addresses={k:rows[k] for k in ids},result=opt,
                        obstruction=check['delta'],drop=cuts))
    return out


def real(N,L):
    case=str(N)
    transfer.SPECS[case]=dict(N=N,L=L,m=4 if L==14 else 5)
    rows,geo=zero.make(case)
    return rows,geo


def assess(r):
    n,L=r['N'],r['L']
    data,geo=real(n,L)
    supplied=r['query']
    # The call gets no untrimmed factors, parity or answers.
    g=quotient.guard(data,supplied)
    assert g['unconstrained'] and g['model_rank']==len(supplied)
    fresh=g['extra'][0]
    assert fresh['price']==1
    rows=transfer.source(str(n))[0]
    Y={i:(-1)**len(v) for i,v in rows.items()}
    # Mimic the held-out correction on every row initially requested.
    prices={i:c for i,c,a,w in data['rows']}
    design=quotient.uncalibrated(data)
    old=[f'w{j}' for j in range(len(design.columns))]
    extended=[]
    for i,c,a,w in data['rows']:
        b=a|{k:v for k,v in zip(old,w) if v}
        extended.append([i,c,b,[Y[i]]])
    more=dict(columns=['parity'],rows=extended)
    known=quotient.observe(more,supplied)
    assert not known['complete'] and known['rank']==1 and known['visible']==0
    values=known['rival']
    h={k:quotient.number(v) for k,v in values['kernel'].items()}
    theta=quotient.number(values['weights']['parity'])
    def error(i,b):
        return sum(h.get(k,0)*v for k,v in b.items())+theta*Y[i]
    assert theta and all(not error(i,b) for i,c,b,w in extended if i in supplied)
    assert any(error(i,b) for i,c,b,w in extended)
    observed=signed(fresh['test'],Y)
    # Find the cheapest extension when the *alternative* column is known.
    # A price-one row with the same old profile and a different sign suffices.
    same=next(i for i in supplied if prices[i]==1)
    candidates=[i for i in prices if prices[i]==1]
    opposite=next(i for i in candidates if Y[i]!=Y[same])
    assert set(rows[same]).isdisjoint(range(geo['R']))
    assert set(rows[opposite]).isdisjoint(range(geo['R']))
    ext=supplied+[opposite]
    after=quotient.observe(more,ext,{i:Y[i] for i in ext})
    assert after['complete'] and not after['recoverable']
    return dict(N=n,L=L,addresses=len(rows),asked=len(supplied),cost=r['cost'],
                old_model_rank=g['model_rank'],checks=len(g['checks']),
                predictable=g['available'],blind=fresh,blind_gap=observed,
                zeros=len(candidates),odd=sum(Y[i]<0 for i in candidates),
                paid_with_alternative=after['cost'],comparison=after['bags'],
                examples={k:rows[k] for k in [same,fresh['id'],opposite]})


def collect(short=False):
    extra=json.loads((HERE/'extra.json').read_text())
    trials=[assess(r) for r in extra['cases']]
    return dict(holes=holes(short),trials=trials,
                summary=dict(blind=sum(bool(t['blind_gap']) for t in trials),
                             priced=len(trials),saturated=sum(not t['checks'] for t in trials)))


if __name__=='__main__':
    out=collect('--quick' in sys.argv)
    raw=json.dumps(out,ensure_ascii=False,indent=2)+'\n'
    dst=HERE/'failures.json'
    if '--check' in sys.argv:
        assert dst.read_text()==raw
    else:
        dst.write_text(raw)
    print(out['summary'])
    print('miss',[(t['N'],t['zeros'],t['odd']) for t in out['trials'] if not t['blind_gap']])
    for r in out['holes']:
        opt=r['result']
        print(r['instance']['N'],len(opt['query']),opt['cost'],opt['layers'])
