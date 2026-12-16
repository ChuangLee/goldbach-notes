"""Two fixed even numbers, exact prime checks and a Möbius inversion on ten actual addresses."""
from math import gcd,prod
from itertools import combinations
from check93 import prime
import json
LEFT=(2003,5003)
RIGHT=(29,37,53)
A=prod(LEFT)
M=prod(RIGHT)
H=(3,5,7,11,13,15,17,19,21,23)
# Units of 1e-4. Use the fixed plateau of radius 2 and support of radius 6.
CENTERS=(257,377,456,562,601,635,664,690,713,735)
PRIMES={3,5,7,11,13,17,19,23}
BOXES=((177,180),(199,202),(78,80),(84,86),(92,95))
def within(z,n,l,h,m):return n**l < z**m < n**h
def slot(h):
    gs=tuple(p for p in H if h%p==0 and p in PRIMES)
    assert prod(gs)==h
    return gs
def mu(h):return (-1)**len(slot(h))
def find(n,h):
    # Begin at the closest solution to the left of n/2 and progress towards larger X.
    q=M*h
    r=n*pow(A,-1,q)%q
    z=r+(n//(2*A)-r)//q*q
    def good(p):
        if any(pow(i,p-1,p)!=1 for i in (2,3,5)):return False
        return prime(p)
    for j in range(5000):
        a=z+j*q;b=(n-a*A)//q
        if good(a) and good(b):
            return a,b,j
    raise ValueError((n,h))
def run(start):
    n=next(n for n in range(start,start+12000,2) if gcd(n,A*M*prod(H))==1)
    assert all(map(prime,LEFT+RIGHT+tuple(PRIMES)))
    assert all(within(p,n,l,h,1000) for p,(l,h) in zip(LEFT+RIGHT,BOXES))
    assert all(within(h,n,c-2,c+2,10000) for h,c in zip(H,CENTERS))
    assert all(y-x>12 for x,y in zip(CENTERS,CENTERS[1:]))
    assert max(CENTERS)+6<760<780 and min(CENTERS)-6>200
    rows=[]
    signed=[]
    for h in H:
        a,b,j=find(n,h)
        x=A*a;y=M*h*b
        assert x+y==n and n*49<100*x<n*51
        ps=LEFT+(a,)+RIGHT+slot(h)+(b,)
        assert len(set(ps))==len(ps)
        assert min(a,b)**1000>n**95
        # Right residual divisors below N^.076 are precisely divisors of h.
        divisors=[(prod(S),(-1)**k) for k in range(len(slot(h))+1) for S in combinations(slot(h),k)]
        assert all(d==1 or d in H for d,e in divisors)
        baseline=sum(e*(d==1) for d,e in divisors)
        row=[sum(e*(d==t) for d,e in divisors) for t in H]
        assert baseline==1 and row==[mu(t)*(h%t==0) for t in H]
        signed.append(row)
        rows.append(dict(h=h,factors=slot(h),a=a,b=b,X=x,Y=y,step=j))
    # A direct sixth prime label uses the identical raw divisors on these addresses.
    direct_prime=[[int(h%p==0) for p in H if p in PRIMES] for h in H]
    full=[[int(h%d==0) for d in H] for h in H]
    assert all(row[i] and not any(row[i+1:]) for i,row in enumerate(signed))
    assert all([v*mu(t) for t,v in zip(H,row)]==z for row,z in zip(signed,full))
    # On the same rows the prime-label matrix plus total mass misses a signed rectangle.
    blind=[int(h in (7,15))-int(h in (5,21)) for h in H]
    def push(M):return [sum(a*b for a,b in zip(blind,col)) for col in zip(*M)]
    assert sum(blind)==0 and not any(push(direct_prime)) and any(push(signed))
    return dict(N=n,rows=rows,signed=signed,direct_prime=direct_prime,blind=blind,gap=push(signed))
if __name__=='__main__':
    assert sum(b for a,b in BOXES)+2*76==795
    runs=[run(3400000000000000036),run(3430000000000000000)]
    assert runs[0]['signed']==runs[1]['signed']
    print(json.dumps(dict(left=LEFT,right=RIGHT,hidden=H,centers=CENTERS,runs=runs),indent=2))
