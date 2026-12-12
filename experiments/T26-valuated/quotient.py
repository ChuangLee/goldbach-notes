"""Look up an exact value or a certified lower bound using proper-quotient counts alone."""
import argparse
from functools import lru_cache
from math import gcd
from zipfile import ZipFile

from table import HERE, PRIME, vp, vand


@lru_cache(None)
def permutations(q):
    return [tuple((u*x+a)%q for x in range(q))
            for u in range(1,q) if gcd(u,q)==1 for a in range(q)]


@lru_cache(None)
def canonical_counts(n, counts):
    return min(bytes(counts[x] for x in perm) for perm in permutations(len(counts)))


def weight(counts,p):
    q = len(counts)
    return vand([b+h*q for b,count in enumerate(counts) for h in range(count)],p)


def lookup(n,counts_r,counts_s,archive=None):
    p,q = PRIME[n],n//PRIME[n]
    if any(len(side)!=q or any(c<0 or c>p for c in side) for side in (counts_r,counts_s)):
        raise ValueError(f'each input needs {q} counts in [0,{p}]')
    k = sum(counts_r)
    if sum(counts_s)!=k:
        raise ValueError('the sums of the two inputs must agree')
    shift = 0
    if 2*k>n:
        shift = (2*k-n)*vp(n,p)*(n-q)//2
        k = n-k
        counts_r,counts_s=([p-c for c in side] for side in (counts_r,counts_s))
    wr,ws = (weight(side,p) for side in (counts_r,counts_s))
    w0 = vand(range(k),p)
    if min(wr,ws)==w0:
        return True,shift+max(wr,ws)
    sigs = [canonical_counts(n,bytes(side)) for side in (counts_r,counts_s)]
    with ZipFile(archive or HERE/'proper-quotients.zip') as tab:
        keys = tab.read(f'keys-{n}-{k}')
        ids = {keys[t:t+q]:t//q for t in range(0,len(keys),q)}
        i,j=sorted([ids[sig] for sig in sigs],reverse=True)
        value=w0+tab.read(f'values-{n}-{k}')[i*(i+1)//2+j]
    threshold=q+min(wr,ws)
    if value<threshold:
        return True,value+shift
    return False,shift+max(threshold,1+max(wr,ws))


if __name__ == '__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('M',type=int,choices=PRIME)
    ap.add_argument('row_counts',help='counts in residue classes 0 through M/p-1')
    ap.add_argument('col_counts')
    args=ap.parse_args()
    sides=[list(map(int,side.split(','))) for side in (args.row_counts,args.col_counts)]
    exact,value=lookup(args.M,*sides)
    print(f'omega{"=" if exact else ">="}{value}')
