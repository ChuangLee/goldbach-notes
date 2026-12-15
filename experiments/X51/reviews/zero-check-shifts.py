"""Finite audit of the down-shift lemma, including its two non-preservation limits."""
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
import sys,json
def subset(A,B):
    return A&B==A
def family(code):
    return tuple(i for i in range(code.bit_length()) if code>>i&1)
def compress(X,i):
    return tuple(sorted(t if t&i==0 or t^i in X else t^i for t in X))
def rowprice(X,H):
    return sum(subset(s,t) for t in X for s in H)
@lru_cache(None)
def rk(X,H):
    pivots={}
    for x in X:
        v=[Fraction(subset(s,x)) for s in H]
        for j,w in pivots.items():
            v=[a-v[j]*b for a,b in zip(v,w)]
        if any(v):
            j=next(i for i,b in enumerate(v) if b)
            pivots[j]=[b/v[j] for b in v]
    return len(pivots)
def main():
    counts=[0,0,0,0]
    for h in range(1<<8):
        H=family(h)
        counts[0]+=1
        for x in range(1<<8):
            X=family(x)
            for i in (1,2,4):
                Y=compress(X,i)
                counts[1]+=1
                assert len(X)==len(Y) and rk(Y,H)<=rk(X,H)
                assert rowprice(Y,H)<=rowprice(X,H)
                if i in H and Y!=X:assert rowprice(Y,H)<rowprice(X,H)
                counts[2]+=rowprice(Y,H)<rowprice(X,H)
                counts[3]+=rk(Y,H)<rk(X,H)
                A=tuple(t for t in X if t&i==0)
                B=tuple(t^i for t in X if t&i)
                H0=tuple(s for s in H if s&i==0)
                H1=tuple(s^i for s in H if s&i)
                assert rk(Y,H)==rk(tuple(sorted(set(A)|set(B))),H0)+rk(tuple(sorted(set(A)&set(B))),H1)
    # An active second direction may die even with a preserved U projection.
    X=(0,1,2,3,12,13)
    Y=compress(X,8)
    H=(0,1,2,4,8)
    W=(3,9)
    def view(Z):
        return [len(Z),rowprice(Z,H),rk(Z,H),rk(Z,H+W)-rk(Z,H)]
    assert view(X)==[6,15,4,2] and view(Y)==[6,13,4,1]
    # An omitted singleton need not pay for the shift.
    A=(0,2,3)
    B=compress(A,2)
    G=(0,1)
    assert A!=B and rowprice(A,G)==rowprice(B,G)
    bad=dict(X=A,H=G,i=2,Y=B,before=rowprice(A,G),after=rowprice(B,G))
    reply=dict(fields=['families','one_step','strict_cost','strict_old_rank'],counts=counts,
                 caveat=dict(X=X,Y=Y,H=H,W=W,fields=['size','cost','old_rank','quotient_rank'],
                     before=view(X),after=view(Y)),weak_price=bad)
    out=(json.dumps(reply,ensure_ascii=False,indent=2)+'\n').encode()
    dest=Path(__file__).with_suffix('.json')
    if '--emit' in sys.argv:dest.write_bytes(out)
    if '--check' in sys.argv:assert out==dest.read_bytes()
    print(reply)
if __name__=='__main__':main()

