"""Read the block parameters as a certificate. No imports from the search.
Use positive exponential series inequalities instead of the log / exp(-x) series.
"""
from fractions import Fraction as Q
from math import factorial, gcd, prod
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def exponential(t):
    assert 0 <= t <= 3
    term=total=Q(1)
    for j in range(1,31):
        term=term*t/j
        total+=term
    # First omitted term has denominator 31. Later ratios are <= t/32.
    return total, total+term*t/31/(1-t/32)


def sieve(limit):
    primes=[]
    for n in range(2,limit+1):
        if all(n%p for p in primes if p*p<=n):
            primes.append(n)
    return primes


def check(data, endpoint, length):
    assert exponential(Q(23,10))[1] < 10 < exponential(Q(231,100))[0]
    assert Q(2*125506,100000)/Q(23,10)<Q(11,10)
    base=sieve(100)
    density=prod(Q(p-(1 if p==2 else 2),p) for p in base)
    count=prod(2 if p==2 else 3 for p in base)
    costs=[]
    replacements=[]
    loss=Q(0)
    a=2
    for row in data['parts']:
        b,k=row['hi'],row['k']
        s,d=Q(row['mass_upper']),Q(row['density_lower'])
        assert row['lo']==a and b>a and k>0 and k%2==0
        c=Q(100,529)*(Q(1,a*a)+Q(1,b*b))
        assert exponential(s-c)[0] >= Q(b*b,a*a)
        assert d>0 and d*exponential(s*Q(10**a+1,10**a-1))[1] <= 1
        density*=d
        loss+=s**(k+1)/(d*factorial(k+1))
        r=11*10**b//(10*b)
        choose=[1]
        for i in range(k+1):
            choose.append(choose[-1]*(r-i)//(i+1))
        costs.append(sum(choose[:-1]))
        replacements.append(choose[-1])
        a=b
    assert a==endpoint and loss==Q(data['loss_upper'])<1 and density==Q(data['density_lower'])
    total=count*prod(costs)
    for i,t in enumerate(replacements):
        total+=count*t*prod(c for j,c in enumerate(costs) if i!=j)
    assert total==data['rounding_upper'] and length==data['length']
    main=density*(1-loss)
    assert main==Q(data['main_lower'])
    assert data['lower']==(length*main.numerator)//main.denominator-total>0
    return data['lower']


def audit():
    d=json.loads((HERE/'blocks.json').read_text())
    n=int(json.loads((HERE/'single.json').read_text())['N'],16)
    assert 10**945<=n<10**946 and n%4==0
    z=10**100
    L=10**945//4
    assert check(d['rough119'],119,L)>3*10**938
    per=check(d['per_label100'],100,L//(4*z*z))
    # Rosser-Schoenfeld (3.14)-(3.15) at 2z and z give the number of primes
    # in that interval. A summand < 10^946 has fewer than ten such factors.
    assert exponential(Q(1))[0]>2 and Q(1)-Q(1,230)-Q(1,460)>Q(232,250)
    assert 2*z<L and z**10>10**946
    options=z//250
    assert d['labels_lower']==options
    assert per*options*(options-1)//(9*9)==d['composite_pairs_lower']>10**931
    r=d['period']
    p=sieve(2162)
    mod=prod(p)
    H=prod(t-2+(n%t==0) for t in p)
    q,rem=divmod(n//2-3,mod)
    assert (r['z'],r['start'],r['length'],r['columns'])==(2162,3,n//2-3,len(p))
    assert (mod,H,q,rem)==(r['modulus'],r['allowed'],r['full_periods'],r['rest'])
    assert q*H+max(0,H+rem-mod)==r['lower']>332*10**941
    assert q*H+min(rem,H)==r['upper']
    # Test both incomplete-period bounds against direct counts on short intervals.
    for m in range(30,250,2):
        for cut in [3,5,7,11]:
            pool=sieve(cut)
            W=prod(pool)
            h=prod(t-2+(m%t==0) for t in pool)
            blocks,t=divmod(m//2-3,W)
            got=sum(gcd(j*(m-j),W)==1 for j in range(3,m//2))
            assert blocks*h+max(0,h+t-W)<=got<=blocks*h+min(t,h)
    print('440 direct interval checks, both rational bounds and label multiplicities verified')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('use Python without -O')
    audit()
