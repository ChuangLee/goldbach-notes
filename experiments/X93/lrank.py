#!/usr/bin/env python3
"""Exact ranks of the 43 and 33 additions, and a missing 33 pivot."""
from licht93 import *
def rank(b):
    n0,size,E,ineq=licht(b)
    C=[t for t in parts(b,3) if 2*t[-1]<b]
    Q=[t for t in parts(b,4) if 2*t[-1]<b]
    D=list(dict.fromkeys(s for t in C+Q for s in combinations(t,2) if 2*sum(s)>b))
    def hit(p,s):
        t=b-sum(s);x=sum(p)
        return any(d<t and 32*(4*x-3*d)<25*b+32*t and 4*x-d-t<2*b for d in p)
    keys=[(p,s) for i,p in enumerate(D) for s in D[:i+1] if hit(p,s) or hit(s,p)]
    assert len(keys)==len(E[-1])
    rows=E[:14]+[[r] for r in E[-1]]
    basis=[]
    for j,piv in enumerate(echelon(rows)):
        basis.append(len(piv))
    ra=basis[:14]+[basis[-1]]
    indep=[keys[j-14] for j in range(14,len(basis)) if basis[j]!=basis[j-1]]
    base=[len(piv) for piv in echelon(E[:12]+[E[14],E[13],E[12]])]
    print(json.dumps(dict(grid=b,main=ra,dd_first=base[12:],dd_pivots=indep)),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:rank(int(arg))
