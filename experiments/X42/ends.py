"""Two legal tables with separated ranges. Only need two prime counts."""
from math import isqrt
from pathlib import Path
import json,sys


def pi(n):
    if n<2:
        return 0
    r=isqrt(n)
    vals=[n//i for i in range(1,r+1)]
    vals.extend(range(vals[-1]-1,0,-1))
    f={u:u-1 for u in vals}
    for p in range(2,r+1):
        if f[p]==f[p-1]:
            continue
        for u in vals:
            if u<p*p:
                break
            f[u]-=f[u//p]-f[p-1]
    return f[n]


def ends(x=2**30,k=26):
    assert x%8==0 and 2**k<=x<3**k
    a=x//2
    v=5*x//4-2
    b=pi(v)-pi(a-1)
    # Odd steps. Full lower plus upper, including upper self-pairs.
    left=[a+1,a+2*b-1,2]
    right=[v-2*b+1,v-1,2]
    assert left[1]<=v and right[0]>=a
    ceiling=left[1]*2
    floor=right[0]+2
    assert ceiling<floor
    return dict(x=x,k=k,b=b,lower_lt=a,first=left,second=right,
                max_first=ceiling,min_second=floor,gap=floor-ceiling)


if __name__=='__main__':
    assert pi(100)==25 and pi(10**6)==78498
    r=ends()
    print(r)
    dst=Path(__file__).with_suffix('.json')
    if '--check' in sys.argv:
        assert r==json.loads(dst.read_text())
    else:
        dst.write_text(json.dumps(r)+'\n')
