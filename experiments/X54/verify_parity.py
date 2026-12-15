"""Recompute the original first-endpoint table and both exact copies independently."""
from math import isqrt
from pathlib import Path
import json
import sys


def audit(filename):
    doc=json.loads(Path(filename).read_text())
    X,N,U,z=(doc[key] for key in ('X','N','U','z'))
    assert U*U>X and N%2==0 and doc['first_d']==1
    p=bytearray([1])*(X+1)
    p[:2]=b'\0\0'
    for a in range(2,isqrt(X)+1):
        if p[a]:
            p[a*a::a]=bytes((X-a*a)//a+1)
    full={N-a for a in range(X//2+1,X+1) if p[a] and X<2*(N-a)<=2*X}
    real={x for x in full if p[x]}
    plus,minus=(set(doc[key]) for key in ('exclusive_E_x','exclusive_F_x'))
    assert len(plus)==len(minus)==len(doc['exclusive_E_x'])==len(doc['exclusive_F_x'])
    assert plus.isdisjoint(minus) and plus|minus<=full and real<=plus and real
    E,F=full-minus,full-plus
    assert len(E)==len(F) and E&real==real and not F&real
    # Check roughness and squarefreeness for every changed row.
    for a in range(2,isqrt(X)+1):
        if p[a]:
            assert all(x%(a*a) and (a>z or x%a) for x in plus|minus)
    # Independent AP count loop over first endpoints, without divisor factorization.
    all_first=[(N-x,1-(x in E)+(x in F)) for x in full]
    assert all(0<=weight<=2 and (not p[N-a] or weight==0) for a,weight in all_first)
    assert len(doc['A_d_original'])==U
    for d,target in enumerate(doc['A_d_original'],1):
        r=N%d
        weights=[w for a,w in all_first if a%d==r]
        assert sum(weights)==len(weights)==target
    print('exact first-endpoint copy',X,N,U,len(full),len(E),len(real),0)


if __name__=='__main__':
    audit(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('parity-witness.json'))
