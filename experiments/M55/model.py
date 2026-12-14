"""Orient each pair to have positive t = 3p - aN, writing N = 3W + s."""
from math import isqrt, prod


def prime(n):
    return n >= 2 and all(n%d for d in range(2, isqrt(n)+1))


def odds(y):
    return [p for p in range(3,y+1,2) if prime(p)]


def rows(s, T, mode='joint'):
    assert s in (-2,0,2) and mode in ('joint','edge','inner')
    for t in range(1,T+1,2):
        for a in range(3):
            x,r = divmod(t+a*s,3)
            if r or (a == 0 and not prime(x)):
                continue
            if (mode=='inner' and not a) or (mode=='edge' and a):
                continue
            yield t,a,x


def hit(s, w, a, x, q):
    return ((3-a)*w+s-x)%q == 0 or bool(a and (a*w+x)%q == 0)


def crt(qs, ws):
    w,M = 0,2
    for q,r in zip(qs,ws,strict=True):
        w += M*((r-w)*pow(M,-1,q)%q)
        M *= q
    return w,M
