"""Independent arithmetic audit and second synthesis after enlarging the pool."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import prod,isqrt
from pathlib import Path
from functools import lru_cache
import json,sys

from check_permutation import primes
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import mixtures


def verify(x):
    N=x['N']
    assert N%2==0
    P=primes(isqrt(N))
    @lru_cache(None)
    def split(n):
        r=[]
        for q in P:
            if q*q>n:
                break
            while n%q==0:
                r.append(q)
                n//=q
        if n>1:
            r.append(n)
        return tuple(r)

    ds=set()
    cross={}
    raw=[]
    address=set()
    for i,f in enumerate(x['rows']):
        n=prod(f)
        p=N-n
        assert 2*p<N<3*p and split(p)==(p,) and list(split(n))==f
        assert len(set(f))==len(f) and p not in address
        address.add(p)
        div=sorted(prod(k) for a in range(len(f)+1) for k in combinations(f,a))
        ds.update(div)
        short=[d for d in div if d**8<=N**3]
        if i<x['stage']:
            assert len(f)<=4
            assert len(short)-1 in {1:[0],2:[0,1],3:[2],4:[4]}[len(f)]
        else:
            assert len(short)-1 in {3:[1],5:[5]}[len(f)]
        q=max(f)
        live=q*q>N
        escape=None
        if live:
            for t in range(1,N//q+1,2):
                u=N-t*q
                r=split(u)
                if not r or r[-1]**2<=N or not N%r[-1]:
                    escape=[t,u,list(r)]
                    break
        raw.append(dict(n=n,p=p,order=len(f),visible=short,white=live,
                        escape=escape,second=live and escape is None,truth=int(split(n)==(n,))))
        for d in div:
            cross.setdefault(d,[]).append(i)

    weights=sorted(x['tests'],key=Fraction)
    out={}
    for name in weights:
        z=Fraction(name)
        first,second=map(set,x['tests'][name])
        assert len(first)==len(second)==len(x['tests'][name][0])==len(x['tests'][name][1])
        assert first.isdisjoint(second)
        union=first|second
        assert (max(union)<x['stage'])==(z!=-1)
        signs=[(i in first)-(i in second) for i in range(len(raw))]
        def report(d):
            return [sum(signs[j] for j in cross[d]),
                    sum(signs[j]*z**raw[j]['order'] for j in cross[d])]
        d=next(d for d in sorted(ds) if any(report(d)))
        assert d**8>N**3
        gap=sum(row['truth']*s for row,s in zip(raw,signs))
        assert gap
        out[name]=dict(size=len(first),gap=gap,first=d,difference=list(map(str,report(d))),
                       left=sorted(Counter(raw[j]['order'] for j in first).items()),
                       right=sorted(Counter(raw[j]['order'] for j in second).items()))
    return raw,dict(N=N,rows=len(raw),stage=x['stage'],counts=out,
                    all_divisors=len(ds),short_divisors=len([d for d in ds if d**8<=N**3]))


def design(public,z,more=()):
    # No generator or outcome labels. Each report has a single row sum.
    cols=set()
    rows={}
    extra={}
    for i,(r,w) in enumerate(public):
        order,ds=r
        a={}
        for d in ds:
            a['U/'+str(d)]=1
            if z!='1':
                a['Z/'+str(d)]=str(Fraction(z)**order)
        cols.update(a)
        for name in more:
            value=w[name] if name in w else Fraction(name)**order
            a[name]=str(int(value) if type(value)==bool else value)
            extra[name]=1
        rows[str(i)]=a
    return dict(rows=rows,known=sorted(cols),cost=extra)


def play(raw,stats):
    public=[((r['order'],r['visible']),dict(W1=r['white'],W2=r['second'])) for r in raw]
    goal=[r['truth'] for r in raw]
    weights=sorted(stats['counts'],key=Fraction)
    def tryit(z,n,extra=()):
        data=design(public[:n],z,extra)
        return mixtures.solve(data,{str(i):t for i,t in enumerate(goal[:n])})
    stage=stats['stage']
    first={z:tryit(z,stage) for z in weights}
    assert [z for z in weights if first[z]['possible']]==['-1']
    n=len(raw)
    assert not tryit('-1',n)['possible']
    singles={z:tryit('-1',n,[z]) for z in weights+['W1','W2'] if z not in ('1','-1')}
    # Scan all joint first-step tests, including A_1(W1).
    names=sorted({d for (o,ds),w in public for d in ds})
    join={}
    for d in names:
        question='W1/'+str(d)
        data=design(public,'-1')
        for i,((o,ds),w) in enumerate(public):
            data['rows'][str(i)][question]=int(w['W1'] and d in ds)
        data['cost'][question]=1
        join[str(d)]=mixtures.solve(data,{str(i):t for i,t in enumerate(goal)})['possible']
    return dict(first=[z for z in weights if first[z]['possible']],formula=first['-1']['formula'],
                lost_after_growth=True,global_choices=[z for z in singles if singles[z]['possible']],
                supplement={z:r['formula'] for z,r in singles.items() if r['possible']},
                cross=join,W2_errors=[i for i,r in enumerate(raw) if r['second']!=r['truth']])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('keep assertions enabled')
    raw,stats=verify(json.loads((HERE/'ten.json').read_text()))
    out=play(raw,stats)
    print(stats)
    print(out['first'],out['global_choices'],[k for k,v in out['cross'].items() if v],out['W2_errors'])
    txt=json.dumps(dict(audit=stats,choice=out,rows=raw),sort_keys=True,indent=2)+'\n'
    path=HERE/'ten-audit.json'
    if '--check' in sys.argv:
        assert path.read_text()==txt
    else:
        path.write_text(txt)
