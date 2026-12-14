"""One actual even N, one first address per 12-bit prime pattern. Segmented sieve."""
from math import gcd, isqrt, prod
from pathlib import Path
from power import primes
import json
import sys


def search(w):
    assert w%6==0
    ps = primes(isqrt(6*w))
    missing, seen = 4096, [0]*4096
    block = 2**18
    # x=1+6i. The 12 positions are x+aW and (6-a)W-x.
    for lo in range(0,w//12,block):
        n = min(block,w//12-lo)
        cols = [bytearray(b'\1')*n for _ in range(12)]
        x0 = 6*lo+1
        if not lo:
            cols[0][0] = 0
        for p in ps[2:]:
            inv = pow(6,-1,p)
            j = -x0*inv % p
            step = w*inv % p
            if not step:
                for col in cols:
                    col[j::p] = bytes((n+p-1-j)//p)
                continue
            for a,col in enumerate(cols):
                k = (j+step*(-a if a<6 else 12-a))%p
                if a==0 and x0+6*k==p:
                    k += p
                col[k::p] = bytes((n+p-1-k)//p)
        for i in range(n):
            if gcd(w,x0+6*i)!=1:
                continue
            mask = sum(col[i]<<a for a,col in enumerate(cols))
            if not seen[mask]:
                seen[mask] = x0+6*i
                missing -= 1
        if not missing:
            break
    return seen


if __name__=='__main__':
    for arg in sys.argv[1:] or ['1','2']:
        w = 6*prod(primes(19))*int(arg)
        rows = search(w)
        print(w,rows.count(0),[i for i,v in enumerate(rows) if not v][:16],rows[-1],flush=True)
        if all(rows):
            Path(__file__).with_name('library.json').write_text(json.dumps(
                dict(b=6,W=w,N=6*w,x_by_little_endian_mask=rows),separators=(',',':'))+'\n')
            break
