"""Recompile from the same public information, on every possible mixture.

The candidate generator receives neither cycle names, permutation signs
nor outcome labels. The explicit short formula is checked separately.
"""
from pathlib import Path
from itertools import combinations
from math import prod
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import mixtures


def propose(N,signals):
    tags=set()
    table={}
    for i,w,f in signals:
        x={}
        if w:
            x['w']=1
        for k in range(len(f)+1):
            for t in combinations(f,k):
                d=prod(t)
                if d**10<=N**7:
                    tags.add(d)
                    x[str(d)]=1
        table[i]=x
    return dict(rows=table,known=['w']+list(map(str,sorted(tags))),
                cross=[['w',{str(d):d for d in sorted(tags) if d>1}]])


def explicit(source,result):
    # Eliminate each unknown block size via its conditional readout.
    N=source['N']
    groups=[{q:set(k) for k,q in block['slot']} for block in source['groups']]
    marker=313
    anchor=next(iter(groups[0][marker]))
    for row in result['rows']:
        f=row['factors']
        i=row['group']
        m=source['groups'][i]['m']
        w=int(row['white'])
        short=[q for q in f if len(groups[i][q])<=m-2]
        assert all(q**10<=N**7 for q in short)
        a=sum(len(groups[i][q]) for q in short)
        k=sum(q*q>N for q in short)
        # i=0 (size five) is the only size class outside the reference.
        # Recover its r-coordinate using one joint report.
        z=0
        if i==0:
            j=sum(anchor in groups[i][q] for q in short)
            star=int(marker in f)
            rem=[q for q in f if q!=marker and len(groups[i][q])<=m-3] if star else []
            assert all((marker*q)**10<=N**7 for q in rem)
            k2=sum(q*q>N for q in rem)
            v=(m-1)*star-(m-2)*(star*w-k2)-sum(len(groups[i][q]) for q in rem)
            z=j-v
        estimate=4-3*w+3*k-a+z
        assert estimate==int(row['prime'])
    return True


def transfer(high,low):
    # Fresh abstract cycles. Large masks depend on size, not primality.
    # Read every single short cycle and marker-conditioned subcycle.
    from permutation import patterns
    cases=[high,low,low]
    rows={}
    truth={}
    keys={'total','large'}
    allowed={}
    for g,m in enumerate(cases):
        marker=(0,)
        def key(c):
            return str(g)+'/'+','.join(map(str,c))
        allowed[key(marker)]=1
        for i,cycles in enumerate(patterns(m)):
            a={'total':1}
            if any(len(c)*2>m for c in cycles):
                a['large']=1
            for c in cycles:
                if len(c)<=m-2:
                    a[key(c)]=1
                if marker in cycles and c!=marker and len(c)<=m-3:
                    a['fix/'+key(c)]=1
            keys.update(a)
            j=f'{g}-{i}'
            rows[j]=a
            truth[j]=int(len(cycles)==1)
    data=dict(rows=rows,known=sorted(keys),cross=[['large',allowed]])
    out=mixtures.solve(data,truth)
    assert out['possible'] and len(out['query'])==1
    return dict(groups=cases,rows=len(rows),features=len(keys),rank=out['rank'],
                query=out['query'],cuts=len(out['cuts']),terms=len(out['formula']))


def main():
    result=json.loads((HERE/'permutation-audit.json').read_text())
    data=propose(result['N'],[(str(r['n']),r['white'],r['factors']) for r in result['rows']])
    truth={str(r['n']):int(r['prime']) for r in result['rows']}
    before=mixtures.solve(dict(data,cross=[]),truth)
    out=mixtures.solve(data,truth)
    assert not before['possible']
    assert out['query']==['["w","313"]']
    assert explicit(json.loads((HERE/'permutation.json').read_text()),result)
    fresh=transfer(6,5)
    return dict(input=data,target=truth),dict(old=before,plan=out,explicit=True,transfer=fresh)


if __name__=='__main__':
    a,b=main()
    for f,v in [('joint-address',a),('synthesis',b)]:
        raw=json.dumps(v,sort_keys=True,ensure_ascii=False,indent=2)+'\n'
        path=HERE/(f+'.json')
        if '--check' in sys.argv:
            assert path.read_text()==raw
        else:
            path.write_text(raw)
    print(len(a['input']['rows']),len(a['input']['known']))
    print(b['plan']['query'],b['plan']['rank'],len(b['plan']['cuts']))
    print(b['transfer'])
