"""Attaining the exact price can require using the very same start repeatedly."""
from collections import defaultdict
from math import gcd
import json
import sys

from exact import HERE, basis, verify, solve, values
from orient import rank
from support_price import flags


def addresses(n,roll):
    ps = flags(n)
    lo = n//4
    starts = list(range(lo|1,lo+n//32-630,2))
    words = defaultdict(list)
    for a,b in zip(starts,starts[roll:]+starts[:roll]):
        x = sum(ps[a+i*210]<<i for i in range(4))
        y = sum(ps[n-b-i*210]<<i for i in range(4))
        words[x,y].append([a,b])
    return words


def audit(n,roll,c=None):
    words = addresses(n,roll)
    if c is None:
        c = solve(words,4)
    error = verify(c,words,4)
    # At optimum every dual atom is a tight row of this particular upper certificate.
    def res(x,y):
        return c['den']*bin(x&y).count('1')-sum(z for u,v,z in c['weights'] if x&u==u and y&v==v)
    tight = [(x,y) for x,y in words if abs(res(x,y))==c['error']]
    r = rank([values(x,y,basis(4)) for x,y in tight])
    common = gcd(*(abs(z) for x,y,z in c['atoms']))
    atoms = [(x,y,z//common) for x,y,z in c['atoms']]
    assert len(set((x,y) for x,y,z in atoms))==len(atoms)
    left = [sum(z for x,y,z in atoms if x==i and z>0) for i in range(16)]
    assert left==[sum(-z for x,y,z in atoms if x==i and z<0) for i in range(16)]
    short = [[x,y,abs(z),len(words[x,y])] for x,y,z in atoms if abs(z)>len(words[x,y])]
    arms = [[words[x,y][j%len(words[x,y])] for x,y,z in atoms if z*s>0 for j in range(abs(z))]
            for s in (1,-1)]
    totals = [sum(z*s*bin(x&y).count('1') for x,y,z in atoms if z*s>0) for s in (1,-1)]
    assert totals[0]-totals[1]==2*error*sum(left)
    return dict(N=n,roll=roll,starts=sum(map(len,words.values())),support=len(words),
                price=str(error),tight=len(tight),rank=r,unique=len(tight)==r+1,
                primitive=len(atoms),arm=sum(left),left=left,peak=max(left),short=short,
                totals=totals,addresses=arms,cert=c)


def main(search=False):
    old = {} if search else json.loads((HERE/'repeat.json').read_text())
    out = {key:audit(65580,j,None if search else old[key]['cert'])
           for j,key in enumerate(('real','rolled'))}
    assert out['real']['unique'] and out['real']['peak']==4 and len(out['real']['short'])==4
    return out


if __name__=='__main__':
    print(json.dumps(main('--search' in sys.argv),separators=(',',':')))
