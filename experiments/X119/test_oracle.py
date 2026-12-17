"""Extra independent checks of X119 rational certificates, with no external packages."""
from fractions import Fraction as Q
from itertools import product
import json
import random
import orientation as o


def tensor(a,b):
    """Product of two inputs with one optional extra vector at price 1.
    Complete the price-2 systems before multiplying; include mixed extras.
    """
    def small(spec):
        pi=spec["pi"]
        n=max(pi)+1
        A=[[[1]*n],spec["old"][0],[[int(i==j) for j in range(n)] for i in range(n)]]
        B=[[[row[y] for y in pi] for row in layer] for layer in A]
        B[1]=B[1]+spec["extra"][0]
        B[2]=[[int(i==j) for j in range(len(pi))] for i in range(len(pi))]
        return A,B
    def pair(A,B):
        v=[[] for _ in range(3)]
        for i,j in product(range(3),repeat=2):
            if 1<=i+j<4:
                for x,y in product(A[i],B[j]):
                    v[i+j-1].append([p*q for p,q in product(x,y)])
        return v
    A,B=small(a)
    C,D=small(b)
    return dict(name="independent",pi=[y*len(C[0][0])+z for y,z in product(a['pi'],b['pi'])],
                old=pair(A,C),extra=pair(B,D))


def verify():
    demos=list(o.demos())
    # Explicit independent products, including a nonintegral middle value.
    checks=[]
    for i,j in [(0,1),(1,1),(1,2),(0,0)]:
        a,b=demos[i],demos[j]
        v=o.solve(tensor(a,b))
        assert v["distance"]==o.solve(a)["distance"]*o.solve(b)["distance"]
        checks.append(v["distance"])
    # Random mixed filtration inputs; an invertible change of basis and
    # reordering of representatives cannot change the value.
    rng=random.Random(119)
    counts={}
    for t in range(24):
        n=rng.choice([2,3,4])
        pi=list(range(n))+[rng.randrange(n) for _ in range(2)]
        u,v=([rng.choice([-1,0,1]) for _ in range(n)] for _ in range(2))
        b=[rng.choice([0,1,2]) for _ in pi]
        a=dict(name="table",pi=pi,old=[[u,v],[]],extra=[[b]])
        if t%5==0:
            a['free']=[b]
        p=o.solve(a)
        r=list(range(len(pi)))
        rng.shuffle(r)
        perm=lambda vals:[vals[k] for k in r]
        new=dict(name="mix",pi=perm(pi),old=[[v,[z+2*w for z,w in zip(u,v)]],[]],
                 extra=[[perm(b)]],free=[perm(w) for w in a.get('free',[])])
        q=o.solve(new)
        assert (p['distance'],p['T'])==(q['distance'],q['T'])
        counts[p["case"]]=counts.get(p["case"],0)+1
    assert checks==[Q(2,3),Q(4,9),Q(),Q(1)]
    print(json.dumps(dict(recodings=counts,product_errors=checks),default=str,sort_keys=True))


if __name__=="__main__":
    verify()
