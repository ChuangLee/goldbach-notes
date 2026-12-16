"""A forward-only grouped replay. No join table or prime indicators are built.
The selector is handed only per-bin counts of composite categories.
"""
from collections import Counter, defaultdict
from math import gcd, isqrt
from pathlib import Path
import json, sys
import blind

ROOT=Path(__file__).resolve().parent
NEXT=range(196608,198656,2)
CHECK=(131108,131358)


def primes(limit):
    prime=[]
    for i in range(2,limit+1):
        if all(i%p for p in prime if p*p<=i):
            prime.append(i)
    return prime


def coarse_window(n,small):
    # Record only the fixed pre-sieve, through z. No test above z.
    z=isqrt(isqrt(81*n//256))
    allowed=bytearray(b'\x01')*(n//2-n//3-1)
    addr=n//3+1
    for p in small:
        if p>z and n%p:
            continue
        for r in {0,n%p}:
            first=(r-addr)%p
            size=len(range(first,len(allowed),p))
            allowed[first::p]=bytes(size)
    # A prime divisor of N larger than the small-prime array also excludes x.
    left=n
    for p in small:
        while left%p==0:
            left//=p
    if left>1:
        first=(-addr)%left
        allowed[first::left]=bytes(len(range(first,len(allowed),left)))
    return [addr+k for k,v in enumerate(allowed) if v]


def unary_lists(n,addresses,small,side):
    # Traverse a single endpoint only. Store composite class membership.
    z=isqrt(isqrt(81*n//256))
    result=defaultdict(list)
    lo=addresses[0] if side==0 else n-addresses[-1]
    hi=addresses[-1] if side==0 else n-addresses[0]
    classes={}
    for p in small:
        if p<=z:
            continue
        if p*p>hi:
            break
        for u in range(max(p*p,((lo+p-1)//p)*p),hi+1,p):
            classes.setdefault(u,p%8)
    for x in addresses:
        key=classes.get(x if side==0 else n-x)
        if key is not None:
            b=(24*x-8*n)//n
            result[b,key].append(x)
    return result


def select(n,small):
    addresses=coarse_window(n,small)
    bins=Counter((24*x-8*n)//n for x in addresses)
    view=[(bins[k],{}, {}) for k in range(4)]
    left=unary_lists(n,addresses,small,0)
    for (k,i),lst in left.items():
        view[k][1][i]=len(lst)
    right=unary_lists(n,addresses,small,1)
    for (k,j),lst in right.items():
        view[k][2][j]=len(lst)
    act=blind.regular(view)
    if act:
        act['diagonal']=blind.diagonal(view)
    # Independent single-query counterfactuals. Earlier answers never enter select.
    t=[sum(l.values())+sum(r.values())-d for d,l,r in view]
    rows={}
    for name,(k,i,j) in act.items():
        a=left[k,i]
        b=right[k,j]
        count=len(set(a).intersection(b))
        rows[name]=[k,i,j,t[k],count,max(0,count-t[k]),min(len(a),len(b)),len(a)+len(b)]
    return {'N':n,'view':view,'excess':t,'actions':rows}


def run(write):
    small=primes(isqrt(max(NEXT)))
    examples=[select(n,small) for n in CHECK]
    rows=[select(n,small) for n in NEXT]
    hard=[r for r in rows if r['actions']]
    summary={'total':len(rows),'hard':len(hard)}
    for method in hard[0]['actions']:
        hits=[r for r in hard if r['actions'][method][5]]
        only=[r for r in hits if not r['actions']['gap'][5]]
        cheaper=[r for r in only if r['actions'][method][6]<=r['actions']['gap'][6]
                 and r['actions'][method][7]<=r['actions']['gap'][7]]
        summary[method]={'hits':len(hits),'gap_missed':len(only),'no_more_cost':len(cheaper),
                         'first_missed_by_gap':[r['N'] for r in only[:5]],
                         'postings':sum(r['actions'][method][7] for r in hard)}
    print('check', [r['actions'] for r in examples])
    print('holdout',summary)
    doc={'check':examples,'summary':summary,'rows':rows}
    path=ROOT/'sealed.json'
    data=json.dumps(doc,separators=(',',':'))
    if write:
        path.write_text(data+'\n')
    assert json.loads(path.read_text())==json.loads(data)


if __name__=='__main__':
    run('--write' in sys.argv)
