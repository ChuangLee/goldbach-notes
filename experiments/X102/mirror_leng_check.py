"""Integer, finite and zero-padded checks of the short-window identities."""
from itertools import combinations, product
from collections import Counter
import json


def check(A,J,h,t):
    left=range(min(A)-h+1,max(A)+1)
    right=range(min(J)-h+1,max(J)+1)
    con=Counter()
    for a,x in A.items():
        for b,y in J.items():
            con[a+b]+=x*y

    line=Counter()
    m4=correction=0
    for u,v in product(left,right):
        row=[A.get(u+i,0)*J.get(v+h-1-i,0) for i in range(h)]
        a,b,c,d=[sum(z**j for z in row) for j in range(1,5)]
        line[u+v+h-1]+=a
        m4+=a**4
        correction+=6*a*a*b-3*b*b-8*a*c+6*d
    assert all(line[n]==h*con[n] for n in line.keys() | con.keys())
    assert all(m4*len(left)**3 >= h**4*x**4 for x in con.values())

    def shape(table, offsets):
        return sum(x*table.get(a+offsets[0],0)*table.get(a+offsets[1],0)*
                   table.get(a+offsets[2],0) for a,x in table.items())
    coeff=[(a,b,c) for a,b,c in product(range(-t,t+1),repeat=3)
           if (a or b or c) and abs(a+b+c)<=t]
    deleted=kept=nd=nk=0
    for i,j,d in combinations(range(1,h),3):
        z=(h-d)*shape(A,(i,j,d))*shape(J,(d-j,d-i,d))
        if any(abs(a*i+b*j+c*d)<=t for a,b,c in coeff):
            deleted+=z
            nd+=1
        else:
            kept+=z
            nk+=1
    assert m4 == 24*(kept+deleted)+correction
    return dict(H=h,T=t,shapes_deleted=nd,shapes_kept=nk,
                deleted=deleted,kept=kept,m4=m4,correction=correction,
                centers=len(line),pairs=len(left)*len(right))


if __name__=='__main__':
    A={i: (i**3-2*i+6)%11-5 for i in range(7,37)}
    J={i: (i**2-7*i)%13-6 for i in range(101,147)}
    print(json.dumps([check(A,J,h,t) for h,t in [(5,0),(13,1),(26,1),(28,2)]],indent=2))
