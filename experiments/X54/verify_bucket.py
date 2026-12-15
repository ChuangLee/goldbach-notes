"""Read only JSON. Trial division and a multiples scan independently audit the switches."""
from hashlib import sha256
from fractions import Fraction
from math import isqrt
import json
from pathlib import Path
import argparse


def factors(n):
    out=[]
    r=2
    while r*r<=n:
        while n%r==0:
            out.append(r)
            n//=r
        r=3 if r==2 else r+2
    if n>1:
        out.append(n)
    return out


def is_prime(n):
    return len(factors(n))==1


def audit_addresses(X,N,M,mode,events):
    U=isqrt(X)
    old=[]
    new=[]
    for entries,exits in events:
        assert len(entries)==len(exits) and len(entries) in (2,3)
        assert len(set(x%M for x in entries+exits))==1
        assert all(X<2*x<=2*X and X<2*(N-x)<=2*X for x in entries+exits)
        fs=factors(entries[0])
        assert len(fs)==len(entries)==len(set(fs))
        assert max(fs)<=U and fs[0]*fs[1]>U
        assert all(is_prime(x) for x in entries[1:])
        assert all(is_prime(N-x) for x in entries)
        for x,p in zip(exits,fs):
            assert not x%p and x//p>U and is_prime(x//p)
            if mode=='real':
                assert is_prime(N-x)
            else:
                assert mode=='P2'
                two=factors(N-x)
                assert len(two)==2 and two[0]<two[1] and two[0]**12>X
        old+=entries
        new+=exits
    assert len(set(old+new))==len(old)+len(new)
    return set(old),set(new)


def table(X,M,data):
    """Scan every multiple, independent of factorization."""
    A=[]
    for d in range(1,isqrt(X)+1):
        count=[0]*M
        for x in range((X//(2*d)+1)*d,X+1,d):
            if x in data:
                count[x%M]+=1
        A.append(count)
    return A


def digest(A):
    entries=[(d,b,n) for d,row in enumerate(A,1) for b,n in enumerate(row) if n]
    return sha256(json.dumps(entries,separators=(',',':')).encode()).hexdigest()


def moments(X,N,M,data,last):
    out=[]
    for d in range(1,isqrt(X)+1):
        p=[N-x for x in data if x%d==0]
        out.append([sum(pow(t,-j,M) for t in p)%M for j in range(1,last+1)])
    return out


def first_gap(A,B,offset=0):
    for i,(a,b) in enumerate(zip(A,B),1):
        for j,(x,y) in enumerate(zip(a,b),offset):
            if x!=y:
                return [i,j,x,y]
    return None


def audit(record):
    X,N,M,mode=[record[k] for k in ('X','N','M','mode')]
    old,new=audit_addresses(X,N,M,mode,record['events'])
    assert len(old)==len(new)==record['changed']
    assert sum(is_prime(x) for x in old)==record['swallowed']
    assert not any(is_prime(x) for x in new)
    assert sum(len(a)==2 for a,b in record['events'])==record['pairs']
    assert sum(len(a)==3 for a,b in record['events'])==record['triples']
    A,B=table(X,M,old),table(X,M,new)
    assert A==B and digest(A)==record['digest']
    period=max(2,M//4)
    u,v=moments(X,N,M,old,period),moments(X,N,M,new,period)
    assert u==v
    extra=first_gap(table(X,2*M,old),table(X,2*M,new))
    extra_m=first_gap(moments(X,N,2*M,old,2*period),moments(X,N,2*M,new,2*period),1)
    assert extra and extra_m
    if mode=='P2':
        full={x for x in range((X//2+1)|1,X+1,2) if X<2*(N-x)<=2*X and is_prime(N-x)}
        dest=(full-old)|new
        assert old<=full and not new.intersection(full)
        assert len(full)==len(dest) and table(X,M,full)==table(X,M,dest)
        before=sum(is_prime(x) for x in full)
        after=sum(is_prime(x) for x in dest)
        assert before==record['G'] and before-after==record['swallowed']
    else:
        before=record['swallowed']
        after=0
    return dict(X=X,N=N,M=M,mode=mode,checked_rows=2*len(old),G=[before,after],
                checked_cells=M*isqrt(X),inverse_period=period,
                first_bucket_gap_2M=extra,first_moment_gap_2M=extra_m)


def arithmetic_checks():
    C=Fraction(97,200)
    start=1-2*C
    width=(C-start)/40
    low=Fraction(0)
    for i in range(40):
        u=start+i*width
        z=(u-start)/(1-u)
        low+=width*(z+z**3/3)/u
    assert low>Fraction(56028,100000)
    assert Fraction(1,50)<Fraction(32,100)*Fraction(7,100)
    assert Fraction(32,37)+Fraction(1,20)<1-Fraction(7,100)
    assert 2*Fraction(1,3000)<Fraction(9,4000)
    # Check the exact two-point main support for reduced h/q and all tested M.
    from math import gcd
    tests=0
    for M in (2,4,8,16,32,64,128):
        for q in range(1,42):
            for h in range(q):
                if gcd(h,q)!=1:
                    continue
                slots=[]
                for j in range(M):
                    den=q*M//gcd(h+j*q,q*M)
                    fs=factors(den)
                    if len(fs)==len(set(fs)):
                        slots.append(j)
                assert not slots or (len(slots)==2 and slots[1]-slots[0]==M//2)
                assert bool(slots)==(q%2==1 and len(factors(q))==len(set(factors(q))))
                tests+=1
    return dict(integral_lower_millionths=int(low*10**6),major_support_cases=tests)


if __name__=='__main__':
    pa=argparse.ArgumentParser()
    pa.add_argument('--summary',type=Path,default=Path(__file__).with_name('bucket.json'))
    pa.add_argument('--witness',type=Path,default=Path(__file__).with_name('bucket-witness.json'))
    args=pa.parse_args()
    checked=0
    for group in json.loads(args.summary.read_text()):
        for test in group['tests']:
            if test['first']:
                audit_addresses(group['X'],group['N'],test['M'],test['mode'],[test['first']])
                checked+=1
    print(json.dumps(dict(arithmetic=arithmetic_checks(),first_events=checked,
          main=[audit(t) for t in json.loads(args.witness.read_text())]),indent=2))
