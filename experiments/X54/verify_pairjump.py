"""Independent trial division on the signed support. No search routine is imported."""
import json
from pathlib import Path
from math import comb,isqrt


def prime(x):
    return x>=2 and all(x%d for d in range(2,isqrt(x)+1))


def verify(case):
    X,N,U,z=(case[j] for j in ('X','N','U','z'))
    G=case['keep_true']
    assert len(set(G))==2 and (G[0]-G[1])%8==4 and U**2>X
    rows=[]
    for idx,level in enumerate(('low','high')):
        plus,minus,b=(case[level][j] for j in ('plus','minus','bits'))
        assert b==3 if idx==0 else b>=4
        m=1<<b
        assert len(set(plus+minus))==len(plus)+len(minus) and plus[:2]==G
        assert [x for x in plus+minus if prime(x)]==G
        squares=[]
        for x in plus+minus:
            assert X<2*x<=2*X and X<2*(N-x)<=2*X and prime(N-x)
            assert all(x%d for d in range(2,z+1))
            assert all(x%d for d in range((X+2*U-1)//(2*U),U+1))
            if any(x%(d*d)==0 for d in range(2,isqrt(x)+1)):squares.append(x)
        assert len(squares)==2*idx
        overflow=[]
        for d in range(1,U+1):
            a=[x for x in plus if (N-x)%d==N%d]
            c=[x for x in minus if (N-x)%d==N%d]
            assert len(a)==len(c) and sum(a)==sum(c)
            diff=sum(pow(x,-1,2*m) for x in a)-sum(pow(x,-1,2*m) for x in c)
            assert diff%m==0
            if diff%(2*m):overflow.append(d)
        # The two true addresses have the same odd residue mod 4 but not mod 8.
        # The first three Newton bits must be supplied by squareful rows.
        S=[sum(comb((x-1)//2,j) for x in G)%2 for j in range(3)]
        assert S==[0,0,1]
        if idx==0: assert overflow
        rows.append(dict(bits=b,square_x=squares,next_bit_fails=overflow,checked=U))
    return dict(X=X,N=N,true_x=G,S=S,verified=rows)


data=json.loads(Path(__file__).with_name('pairjump.json').read_text())
print(json.dumps([verify(c) for c in data if c],indent=2))
