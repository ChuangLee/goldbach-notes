"""Re-open all positions where any budget on the eighth plan has a gap."""
from math import isqrt
import json,sys
from border import HERE,sieve,counts,independent


def run():
    p=sieve(4510)
    rows=[]
    for N in range(512,4512,2):
        caps=counts(N,p)
        for c in (35,40):
            R=isqrt(N*c*c)//100
            data=dict(caps=caps,matrix='divisors',known=list(range(R)))
            r=independent.solve(data)
            if r['full']:
                continue
            e=independent.exact(data)
            hi=r['upper']['diameter']
            lo=r['lower']['diameter']
            a=e['diameter']
            assert all((lo[i] if i<len(lo) else 0)<=x<=(hi[i] if i<len(hi) else 0)
                       for i,x in enumerate(a))
            rows.append(dict(N=N,c=c,lo=lo,hi=hi,exact=a,
                       spec=data,cases=e['cases'],states=e['decisions']))
    return dict(solved=4000,enumerated=len(rows),
                improved_lower=sum(any(x>(r['lo'][i] if i<len(r['lo']) else 0)
                                   for i,x in enumerate(r['exact'])) for r in rows),
                improved_upper=sum(any(x<y for x,y in zip(r['exact'],r['hi'])) for r in rows),
                rows=rows)


if __name__=='__main__':
    r=run()
    s=json.dumps(r,sort_keys=True,separators=(',',':'))+'\n'
    name=HERE/'resolve.json'
    if '--check' in sys.argv:
        assert name.read_text()==s
    else:
        name.write_text(s)
    print({k:v for k,v in r.items() if k!='rows'})
    print(r['rows'][:2])
