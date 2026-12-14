"""Real opposite translates of the same multiplicative subgroup."""
import json
from pathlib import Path
from math import gcd,isqrt,prod
from collections import Counter
from power import primes


def table(n):
    a = bytearray(b'\1')*(n+1)
    a[:2] = b'\0\0'
    for j in range(2,isqrt(n)+1):
        if a[j]:
            a[j*j::j] = bytes(1+(n-j*j)//j)
    return a


def margin(s,d):
    return [sum(s[j::d]) for j in range(d)]


def pattern(mods):
    # Signed tensor with zero line sums in every coordinate.
    def factor(a,p):
        return 0 if a%p==2*(p//2) else (-1)**(a%p)
    b = prod(mods)
    sig = [prod(factor(a,p) for p in mods) for a in range(b)]
    plus = [int(t>0) for t in sig]
    minus = [int(t<0) for t in sig]
    assert all(margin(plus,b//p)==margin(minus,b//p) for p in mods)
    return plus,minus


def local_price(b,k,p):
    # One nonzero step excludes k distinct residues. Zero step excludes one.
    import fractions
    F = fractions.Fraction
    assert p>2*b+1 and 1<=k<=2*b
    mu = F((p-1)+(p-1)*(p-k),p*p)
    second = F((p-1)**2+(p-1)*(p-k)**2,p**3)
    return second/mu**2 - 1


def tiles():
    b,w = 6, 6*prod(primes(13))
    n = b*w
    isp = table(n)
    seen = {}
    cells = Counter()
    pair = None
    total = 0
    for x in range(1,w//2):
        if gcd(x,w)>1:
            continue
        l,r = bytes(isp[x:n:w]),bytes(isp[n-x:0:-w])
        k = sum(u*v for u,v in zip(l,r))
        total += k
        if x%b != 1:
            continue
        cells[l+r] += 1
        if pair or sum(l)!=2 or sum(r)!=2 or margin(l,2)!=[1,1] or max(margin(l,3))!=1:
            continue
        other = l[3:]+l[:3]
        if r not in (l,other):
            continue
        if (l,r==other) in seen:
            y = seen[l,r==other]
            pair = [x,y] if r==other else [y,x]
        seen.setdefault((l,r==l),x)
    assert pair and total==sum(isp[p]*isp[n-p] for p in range(2,n//2+1))
    example = []
    for x in pair:
        example.append(dict(x=x,rows=[[x+a*w,n-x-a*w,isp[x+a*w],isp[n-x-a*w]] for a in range(b)]))
    atlas = []
    for k in range(13):
        ns = [c for key,c in cells.items() if sum(key)==k]
        atlas.append([k,len(ns),sum(ns),min(ns,default=0),max(ns,default=0)])
    return dict(b=b,W=w,N=n,slots=example,all_pairs=total,patterns=len(cells),
                atlas_fields=['ones','seen','total','min_positive','max'],atlas=atlas)


if __name__=='__main__':
    data = tiles()
    print(data)
    Path(__file__).with_name('tiles.json').write_text(json.dumps(data,indent=1)+'\n')
