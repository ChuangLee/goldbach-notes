"""Exact forward/reverse squarefree-sieve transforms for one fixed band."""
from math import gcd, isqrt
import json


def check(q, x, primes):
    root = isqrt(x//q)
    B = max(primes)
    assert all(p*p > B for p in primes)
    rep = {}
    def visit(n, i, sq, kernel):
        assert n == sq*sq*kernel and n not in rep
        rep[n] = sq, kernel
        for t in range(i,len(primes)):
            p = primes[t]
            if n*p > x:
                break
            if kernel % p:
                visit(n*p, t, sq, kernel*p)
            else:
                visit(n*p, t, sq*p, kernel//p)
    visit(1,0,1,1)
    free = [n for n in rep if rep[n][0] == 1]
    complete = [n for n in rep]
    def dif(nums, y, a):
        return sum((-1)**((n-a)//q) for n in nums if n<=y and n%q==a)
    def count(a):
        full = dif(complete,x,a)
        strict = dif(free,x,a)
        forward = reverse = 0
        for d in complete:
            if d > root or gcd(q,d)>1:
                continue
            u = (a*pow(d*d, -1, q))%q
            sign = (-1)**((u*d*d-a)//q)
            reverse += sign * dif(free,x//(d*d),u)
            if rep[d][0] == 1:
                mu = (-1)**sum(d%p==0 for p in primes)
                forward += sign * mu * dif(complete,x//(d*d),u)
        tail_f,tail_r = 0,0
        seen = set()
        for n in complete:
            if n%q != a:
                continue
            sign = (-1)**((n-a)//q)
            if rep[n][0] > root:
                tail_r += sign
                dd = 1
                rest = rep[n][0]
                for p in primes:
                    while rest%p==0 and dd<=root:
                        dd *= p
                        rest //= p
                assert root < dd <= B*root and dd not in seen
                seen.add(dd)
            for d in free:
                if d <= root or n%(d*d):
                    continue
                used = [p for p in primes if d%p==0]
                last = max(used)
                if d//last > root or any(n%(p*p)==0 for p in primes if p>last):
                    continue
                tail_f += sign * (-1)**len(used)
        assert strict == forward + tail_f and full == reverse + tail_r
        assert max(abs(tail_f),abs(tail_r)) <= B * root
        return max(abs(tail_f),abs(tail_r)), a, strict, full, forward, tail_f, reverse, tail_r
    best = max(count(a) for a in range(q) if gcd(a,q)==1)
    labels = ['max_tail','a','strict','full','forward','forward_tail','reverse','reverse_tail']
    return dict(q=q,x=x,ps=primes,representations=len(complete),
                sample=dict(zip(labels,best)))


if __name__ == '__main__':
    print(json.dumps([check(q,x,[7,11,13,17,19,23,29,31])
                      for q,x in [(64,5000),(128,131072),(11*16,32000)]],indent=2))
