"""X119, COMPRESS (4), Pauli example. Standard library, integer numerators.

Slot order: auxiliary two-state flag, then four old two-state systems. Compute
the full signed tensor first. Clear all denominators before equality tests.
All complex arithmetic is on Gaussian integers of modulus below 2**28.
"""
from itertools import permutations
from fractions import Fraction as Q
import json


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def tens(A,*rest):
    for B in rest:
        A=[[x*y for x in a for y in b] for a in A for b in B]
    return A


def scale(z,A):
    return [[z*x for x in row] for row in A]


def add(*Ms):
    return [[sum(col) for col in zip(*rows)] for rows in zip(*Ms)]


def mul(A,*rest):
    for B in rest:
        Bt=list(zip(*B))
        A=[[sum(x*y for x,y in zip(a,b)) for b in Bt] for a in A]
        assert max(abs(z) for a in A for z in a)<2**28
    return A


def trace(A):
    return sum(row[i] for i,row in enumerate(A))


def sign(p):
    return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])


I=eye(2)
X=[[0,1],[1,0]]
Y=[[0,-1j],[1j,0]]
Z=[[1,0],[0,-1]]
base=(I,X,Y,Z)


def run():
    # Use unscaled Pauli matrices here. Relative to e_j=Pauli_j/2,
    # raw Q is 16Q and raw q_i is 8q_i.
    terms=list(permutations(range(4)))
    cofs=[add(*(scale(sign(p),tens(*(base[i] for i in p[1:])))
                for p in terms if p[0]==j)) for j in range(4)]
    F=add(*(tens(a,cof) for a,cof in zip(base,cofs)))
    assert F==add(*(scale(sign(p),tens(*(base[i] for i in p))) for p in terms))
    M=mul(F,F)
    q2=192
    assert mul(F,M)==scale(q2,F) and trace(M)==2*q2
    for i,cof in enumerate(cofs):
        for j,a in enumerate(base):
            assert scale(4,mul(M,tens(a,cof),M))==scale(int(i==j)*q2**2,F)
    Q0=tens(I,F)
    report=[]
    for name,(u,v),(num,den) in (
        ("common",(0,2),(0,1)),
        ("signed",(1,2),(8,3)),
        ("exact",(1,1),(4,1)),
    ):
        D=[[u,0],[0,v]]
        b=add(tens(D,Z),tens(X,X),tens(Y,Y))
        R=tens(b,cofs[3])
        Z0=mul(tens(I,M),R,tens(I,M))
        assert scale(4,Z0)==scale(q2**2,tens(D,F))
        # P R P = D x F /4 in the unscaled units.
        c=Q(num,den)
        err=max(abs(1-c*u/4),abs(1-c*v/4))
        rho=None
        if u!=v:
            rho=[Q(v,v-u),Q(-u,v-u)]
            assert sum(rho)==1 and rho[0]*u+rho[1]*v==0
            assert err*sum(map(abs,rho))==1
        else:
            assert u==v==1 and err==0
        report.append(dict(name=name,flag=[u,v],signed_state_diagonal=rho,
                           raw_multiplier=c,compressed_error=err))
    return dict(raw_q_squared=q2,old_support_rank=2,cofactor_checks=16,
                price=6,lower_price=5,examples=report)


if __name__=="__main__":
    print(json.dumps(run(),indent=1,sort_keys=True,default=str))
