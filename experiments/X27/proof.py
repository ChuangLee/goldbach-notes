"""Replayable prime or composite certificates. The verifier never calls the search test."""
import json
from itertools import count
from math import gcd,prod
from pathlib import Path

HERE=Path(__file__).parent


def requests():
    claims={}
    def add(n,is_prime):
        assert n>=2 and claims.get(n,is_prime)==is_prime
        claims[n]=is_prime
    trial=json.loads((HERE/'trial.json').read_text())
    first=trial['first']
    for pp in first['groups']:
        for p in pp:
            add(p,True)
    for n,z in zip(first['rows'],first['truth']):
        add(first['N']-n,not z)
    for side,truth in zip(trial['stress']['reflected'],trial['stress']['truth']):
        for p,z in zip(side,truth):
            add(p,not z)
    for row in json.loads((HERE/'cube.json').read_text()):
        for p in row['primes']:
            add(p,True)
        for N,(a,b),side,truth in zip(row['N'],row['goldbach'],row['reflected'],row['prime']):
            assert a+b==N
            add(a,True)
            add(b,True)
            for p,z in zip(side,truth):
                add(p,bool(z))
    # Check factor lists for every right-hand mark, including unmarked composites.
    paired=json.loads((HERE/'paired.json').read_text())
    cube=json.loads((HERE/'cube.json').read_text())
    clash=json.loads((HERE/'collision.json').read_text())
    def ledger(a,ns,bits):
        assert len(a['factors'])==len(ns)==len(bits)==8
        for n,fs,b in zip(ns,a['factors'],bits):
            assert prod(fs)==a['N']-n and (len(fs)==1)==bool(b)
            for p in fs:
                add(p,True)
            add(prod(fs),bool(b))
    assert len(paired)==4 and len(clash['data'])==len(clash['goldbach'])==2
    for i,a in enumerate(paired):
        v=cube[i//2]
        assert a['N']==v['N'][i%2]
        ledger(a,v['rows'],v['prime'][i%2])
    for a,(p,q) in zip(clash['data'],clash['goldbach']):
        assert p+q==a['N']
        add(p,True)
        add(q,True)
        ledger(a,cube[1]['rows'],clash['prime'])
    return claims


def divisor(n):
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0:
            return p
    for c in count(1):
        a=b=2
        for _ in range(100000):
            a=(a*a+c)%n
            b=(b*b+c)%n
            b=(b*b+c)%n
            d=gcd(a-b,n)
            if d>1:
                if d<n:
                    return d
                break


def build(claims):
    from trial import prime
    pr={}
    def factor(n):
        if n==1:
            return []
        if prime(n):
            certify(n)
            return [n]
        a=divisor(n)
        return factor(a)+factor(n//a)
    def certify(p):
        if p==2 or str(p) in pr:
            return
        factors=sorted(factor(p-1))
        a=next(j for j in range(2,p) if all(pow(j,(p-1)//q,p)!=1 for q in set(factors)))
        pr[str(p)]=[a,factors]
    neg={}
    for n,c in sorted(claims.items()):
        if c:
            certify(n)
        else:
            neg[str(n)]=divisor(n)
    return dict(order=pr,divisor=neg)


def verify(claims,proof):
    proven={2}
    for p in sorted(map(int,proof['order'])):
        a,factors=proof['order'][str(p)]
        if (p<=2 or type(a)!=int or not 1<a<p or not set(factors)<=proven
                or any(type(q)!=int for q in factors) or prod(factors)!=p-1
                or pow(a,p-1,p)!=1 or any(pow(a,(p-1)//q,p)==1 for q in set(factors))):
            return False
        proven.add(p)
    for n,pos in claims.items():
        if pos:
            if n not in proven:
                return False
        else:
            d=proof['divisor'].get(str(n))
            if type(d)!=int or not 1<d<n or n%d:
                return False
    return True


if __name__=='__main__':
    import sys
    claims=requests()
    path=HERE/'proof.json'
    if '--build' in sys.argv:
        proof=build(claims)
        assert verify(claims,proof)
        # One record for each prime, including multiplicities.
        def block(data):
            return ',\n'.join('  '+json.dumps(k)+': '+json.dumps(data[k])
                               for k in sorted(data,key=int))
        path.write_text('{"order": {\n'+block(proof['order'])+
                        '\n}, "divisor": {\n'+block(proof['divisor'])+'\n}}\n')
    assert verify(claims,json.loads(path.read_text()))
    print('certified distinct integers',len(claims),'prime',sum(claims.values()))
