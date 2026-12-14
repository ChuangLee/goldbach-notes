"""Separate failure of a frozen dual from failure of its underlying observations."""
from itertools import product
from math import comb
from minimal import HERE,json,m,sys,write,projection


def alternative(r):
    import numpy as np
    from scipy.optimize import linprog
    cells=list(product(range(8),repeat=2))
    readings=m.exposed(r)
    a=np.array([[comb(i,u)*comb(j,v) for i,j in cells] for u,v in readings])
    b=np.array(list(readings.values()))
    cost=np.zeros(len(cells))
    cost[0]=1
    result=linprog(cost,A_eq=a,b_eq=b,integrality=1,options={'time_limit':3})
    if not result.success:
        raise ValueError(result.message)
    return np.rint(result.x).astype(int).reshape(8,8).tolist()


def run():
    rows=json.loads((HERE/'octave.json').read_text())
    path=HERE/'reopen.json'
    if '--generate' in sys.argv:
        obj={str(mask):[alternative(projection(d['actual'],mask)) for d in rows]
             for mask in (63,691)}
        write(path.name,obj)
    doc=json.loads(path.read_text())
    for mask in (63,691):
        alts=doc[str(mask)]
        assert len(alts)==len(rows)==32
        successes=[]
        for d,other in zip(rows,alts):
            r=projection(d['actual'],mask)
            value=m.challenge(r,other)['value']
            if value:
                low=m.bound(r,'min')['value']
                assert low!='0'
                successes.append([d['N'],low])
        print(mask,'integer zeros',32-len(successes),'recovered',successes)
        assert alts[0][0][0]==0


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    run()
