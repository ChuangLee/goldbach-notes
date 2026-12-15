"""独立复核 X59 的退化素数、第二位和非单位余类。"""
from math import gcd
from collections import Counter
import json

def audit():
    report = Counter()
    witness = {}
    triples = [(23, 17, 3), (19, 13, 3), (53, 23, 5), (29, 19, 5), (43, 29, 7)]
    for a, b, c in triples:
        j = (a - b) // c
        assert a - b == j * c and gcd(a * b, c * j) == gcd(a,b) == 1
        for Q in (20,42,77,121,221,1024,30030):
            if gcd(a * b * c, Q) != 1:
                report['excluded_by_gcd'] += 1
                continue
            # n' = u+iQ.  For each actual b|n',a|n'+jQ, test u=Qv mod p².
            for i in (0,1,3):
                for p in (3,5,7,11,13,17,19,23,29,43,53):
                    report['prime_candidates'] += 1
                    if Q%p == 0:
                        report['excluded_degenerate'] += 1
                        continue
                    digit={}
                    for n0 in range(0,a*b,b):
                        if (n0+j*Q)%a == 0: break
                    else: raise AssertionError('crt')
                    for h in range(p*p if (a*b)%p else p):
                        n=n0+h*a*b
                        u=n-i*Q
                        v=u*pow(Q,-1,p*p)%(p*p)
                        # Comparison of p divisibility after scaling, including denominator primes.
                        m=(c*n-b*Q)//(a*b)
                        e=int(p==a or p==b)
                        assert (c*n-b*Q)%(a*b)==0
                        r0=c*(v+i)-b
                        assert r0%(p**e)==0
                        actual=m%p
                        jd=(r0//(p**e))*pow(a*b//(p**e),-1,p)%p
                        assert actual==Q*jd%p
                        digit.setdefault(u%p,set()).add(actual==0)
                        report['digit_checks'] += 1
                    if p in (a,b):
                        assert len(digit)==1 and len(next(iter(digit.values())))==2
                        report['second_digit_required'] += 1
                        witness.setdefault('digit', dict(a=a,b=b,c=c,Q=Q,i=i,p=p,j=j,
                            first_digit=next(iter(digit)),divisible=[False,True]))
                    if p==c:
                        assert all(x=={False} for x in digit.values())
                        report['root_absent'] += 1
            for m0 in (2,3,4,5,6,8,9,10,12):
                if gcd(a*b*c,m0)>1: continue
                for y in range(1,1+c*m0):
                    for sigma in (-1,1):
                        if (Q+sigma*a*y)%c or Q+sigma*a*y<=0 or Q+sigma*b*y<=0:continue
                        assert (a-b)%m0==0 if j%m0==0 else (a-b)%m0!=0
                        report['residue_checks'] += 1
                        if (a-b)*y%m0==0 and j%m0:
                            report['spurious_after_missing_class_split'] += 1
                            witness.setdefault('wrong_class',dict(a=a,b=b,c=c,Q=Q,m0=m0,m=y,
                                sigma=sigma,j=j,residue=a*y%m0))
    # When c shares a factor with Q but endpoints do not share one with Q.
    witness['c_prime'] = dict(a=23,b=17,c=3,j=2,Q=3)
    assert gcd(23*17,3)==1 and (23-17)//2==3
    return dict(counts=dict(report),witness=witness,scope="小例只验局部恒等式和去条件失败，不假定系数在渐近窗口。")

if __name__=='__main__':
    print(json.dumps(audit(),ensure_ascii=False,indent=2))
