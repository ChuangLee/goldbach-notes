"""ALLLENGTH 的参数与小片多项式的精确复核。只需 Python 标准库。"""
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
from itertools import permutations
from collections import Counter
import json,sys
ROOT=Path(__file__).resolve().parent

def check(theta):
    D=1-theta
    n=-( (-4)//D )
    r=8
    fac=factorial(r)
    target=40**n
    while fac*D**2<(r+1)*target:
        r+=1
        fac*=r
    eta=D/(r+1)
    e=D/8
    c=D/2
    assert 4<=n*D<=5 and 0<eta<e<c<=D and 2*c<=D
    assert e<=Q(3,4*n)<Q(5,4*n)<c and Q(5,4*n)/e<=Q(5,2)
    assert Q(2*n,5)**n*Q(1,4*n)**(n-1)/n==Q(4,10**n)
    assert Q(2,10**n)*Q(1,4**n)==Q(2,target)
    assert Q(r+1,fac)/D**2<=Q(1,target)
    if r>8: assert Q(r,fac//r)/D**2>Q(1,target)
    K=1//eta
    assert K*eta<=1<(K+1)*eta
    return dict(theta=str(theta),D=str(D),n=n,r=r,eta=str(eta),K=K,
                gain="40^(-%d)"%n)

def finite_colour(n):
    # m^k times the permutation sign. The sum is zero for n>m.
    acc=Counter()
    for p in permutations(range(n)):
        seen=set()
        c=0
        for i in range(n):
            if i in seen:continue
            c+=1
            while i not in seen:
                seen.add(i)
                i=p[i]
        acc[c]+=(-1)**(n-c)
    vals=[sum(t*m**k for k,t in acc.items()) for m in range(1,5)]
    assert vals==[0 if m<n else factorial(m)//factorial(m-n) for m in range(1,5)]
    old2=Q(1)-Q(2**2,8)
    for k in range(2,n+1):
        assert 1-Q(2**k,4)<=0
    assert old2>0
    return vals

def result():
    lengths=[Q(1,2),Q(17,33),Q(107,200),Q(2,3),Q(3,4),Q(9,10),Q(99,100),Q(999,1000)]
    return dict(cases=[check(t) for t in lengths],
                colour_sums_by_n=[finite_colour(n) for n in range(1,9)])
if __name__=='__main__':
    if not __debug__:raise SystemExit("请在默认 Python 模式复核")
    p=ROOT/'alllength_cert.json'
    d=result()
    if '--verify' in sys.argv:assert d==json.loads(p.read_text())
    else:p.write_text(json.dumps(d,indent=2)+'\n')
    print(json.dumps(d,indent=2))
