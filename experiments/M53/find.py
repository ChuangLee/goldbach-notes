"""For a fixed four-pool trade, find all even N with a perfect split."""
from math import isqrt,prod
from itertools import permutations
from trade import Q,S,parity,verify,factor

def scan(S,Q):
    n=[(parity(b),prod(S)*prod(q[i] for i,q in zip(b,Q))) for b in permutations(range(4))]
    left=(2*max(v for _,v in n)//3+1)*2
    right=(3*min(v for _,v in n)//4)*2
    # For N=left+2j, all 12 even-permutation values N-n must be prime.
    size=(right-left)//2+1
    ok=bytearray(b'\1')*size
    limit=isqrt(right//3)
    assert left-max(v for _,v in n)>limit
    for q in range(3,limit+1,2):
        if factor(q)!=[q]:continue
        for a in {((v-left)*((q+1)//2))%q for c,v in n if not c}:
            ok[a::q]=bytes((size-1-a)//q+1)
    stats=dict(left=left,right=right,even_count=size,prime_first=sum(ok))
    out=[]
    j=ok.find(1)
    while j!=-1:
        N=left+2*j
        if all(len(factor(N-v))>1 for c,v in n if c):
            verify(N,S,Q)
            out.append(N)
        j=ok.find(1,j+1)
    return dict(stats,perfect=out)
if __name__=='__main__':print(scan(S,Q))
