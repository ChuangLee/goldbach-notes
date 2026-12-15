"""Blind auxiliary readings for an address of price one. No access to Y.

Only an integer N, public candidate p's and a paid anchor are passed. The
models using names arithmetically and the model treating them as opaque
are priced separately. The new list was fixed after failures.json.
"""
from math import prod,gcd


def held():
    for N,L in [(262144,14),(1048578,18)]:
        s=N+420
        for n in sorted({s+2*i for i in range(1,9)}|{(s//210+1)*210}):
            yield n,L


def design(N,addresses,anchor):
    ids=sorted(addresses)
    if anchor not in ids or len(ids)<2 or len(set(ids))!=len(ids):
        raise ValueError('expected distinct public IDs including the initial address')
    nums=[N-int(i) for i in ids]
    def first(bits):
        b=bits[ids.index(anchor)]
        return next((k for k,v in zip(ids,bits) if v!=b),None)
    # Rank-free first choice, using only identifier order.
    old=next(i for i in ids if i!=anchor)
    P=prod(nums)
    incident=[gcd(n,P//n)>1 for n in nums]
    # Strong one-vertex control on the same integer metadata.
    fermat=[pow(2,n-1,n)!=1 for n in nums]
    # Collapse all adjacent vertices with an arbitrary common divisor
    # via the product of the first s anchor values. No labels are used.
    def pilot(s):
        T=prod(nums[:s])
        flags=[gcd(n,T//n if j<s else T)>1 for j,n in enumerate(nums)]
        return first(flags)
    return dict(old=old,group=first(incident),single=first(fermat),
                pilots=[pilot(s) for s in (1,4,16,64)],
                count=len(ids),product_bits=P.bit_length(),
                isolated=sum(not v for v in incident),passes=sum(not v for v in fermat))
