"""Select ten integer rows with no calibration data. See second-plan.json."""
from functools import lru_cache
from itertools import combinations
from math import prod
from pathlib import Path
import json,sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE/'reviews'),str(HERE.parents[1]/'x/kg')]
import transfer
import quotient


def make(case):
    rows,_=transfer.source(case)
    L=transfer.SPECS[case]['L']
    if L%2 or 'N' not in transfer.SPECS[case]:
        raise ValueError('integer windows with even L only')
    R=1<<(L//2)
    first={}
    cells=[]
    for key,factors in rows.items():
        first.setdefault(tuple(q for q in factors if q<R),key)
        price,old=transfer.inspect(case,factors)
        cells.append([key,price,{str(k):c for k,c in old.items()},transfer.marks(case,factors)])
    def low(q):
        return 2*(L-2*(q.bit_length()-1))**2>=L**2
    # Locate the first non-faces of the product cutoff with independent
    # residuals. A shared edge saves both of its endpoint measurements.
    tri=[u for u in sorted(first) if len(u)==3 and low(u[1]) and prod(u)>=R and u[1]*u[2]<R]
    pair=[u for u in sorted(first) if len(u)==2 and prod(u)>=R and not low(u[1])]
    solutions=[]
    for t in tri:
        for p in pair:
            if len(set(t)&set(p))!=1:
                continue
            patterns=dict.fromkeys(y for u in (t,p) for i in range(len(u)+1) for y in combinations(u,i))
            if patterns.keys()<=first.keys():
                solutions.append([t,p,[first[v] for v in patterns]])
    low_primes=sorted({q for u in first for q in u if low(q)})
    assert prod(low_primes)<R
    return (dict(columns=transfer.labels(case),rows=cells),
            dict(R=R,low=low_primes,patterns=len(first),triangles=len(tri),
                 pairs=len(pair),layouts=len(solutions),first=solutions[0] if solutions else None))


@lru_cache(None)
def prepare(case):
    data,choices=make(case)
    if not choices['first']:
        raise ValueError('no certified layout')
    return data,choices


def questions(case):
    return prepare(case)[1]['first'][2].copy()


def decide(case,values):
    return quotient.observe(prepare(case)[0],questions(case),values)


def run(case):
    data,choices=prepare(case)
    ids=questions(case)
    result=quotient.observe(data,ids)
    assert result['complete'] and result['rank']==2 and result['cost']==31 and len(ids)==10
    # Certify each deletion on the selected rows plus a public full-rank
    # witness. The same coefficients must then work on the larger domain.
    remove=[]
    local=dict(data,rows=[row for row in data['rows'] if row[0] in ids])
    for i in ids:
        rem=[j for j in ids if j!=i]
        report=quotient.observe(local,rem)
        assert not report['complete']
        rival=report['rival']
        h={k:quotient.number(v) for k,v in rival['kernel'].items()}
        w=[quotient.number(rival['weights'].get(k,0)) for k in data['columns']]
        vals={key:sum(x*h.get(k,0) for k,x in a.items())+sum(x*y for x,y in zip(w,v))
              for key,price,a,v in local['rows']}
        assert vals[i] and all(not vals[j] for j in rem)
        assert len({sum(n*vals[j] for j,n in bag.items()) for bag in rival['against']})==2
        remove.append([i,rival])
    return dict(result,geometry=choices,deletions=remove)


if __name__=='__main__':
    out={k:run(k) for k in ('address','address-next')}
    raw=json.dumps(out,indent=2,ensure_ascii=False)+'\n'
    path=HERE/'zero.json'
    if '--check' in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)
    for k,r in out.items():
        print(k,r['query'],r['cost'],r['geometry']['layouts'])
