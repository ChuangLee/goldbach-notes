"""A lower bound using only short divisibility flags on both sides.

Compute the true and rotated bounds before revealing the prime labels.
"""
from math import log
from pairs import D, json, np, short, sieve


def dot(x, y):
    return float((x*y[::-1]).mean())


def bound(x, rough, c):
    visible = np.where(rough, 0., x)
    neg = np.maximum(-visible, 0.)
    return dot(visible,visible) - 2*c*dot(neg,rough)


def rotate(arr, lo, n):
    b = arr.copy()
    for j in range(n//2+1-lo, n//2+31-lo):
        b[j::30] = np.roll(arr[j::30],1)
    return b


def test(n,omega,mu):
    r = int(n**.45)
    assert r**20 <= n**9 < (r+1)**20 and 4*r < n
    lo = n//4+1
    mid = slice(lo,n-lo+1)
    a,z = short(n,r,mu)
    a,z,c = a[mid],z[mid],log(r)
    other_a,other_z = rotate(a,lo,n),rotate(z,lo,n)
    scores = [bound(a,z,c),bound(other_a,other_z,c)]
    p = (omega[mid]==1)
    result = dict(N=n,R=r)
    for name,lower,x,t,prime in zip(('real','rotated'),scores,(a,other_a),
                                    (z,other_z),(p,rotate(p,lo,n))):
        assert np.all(t[prime])
        threshold = dot(x,x)-2*c*dot(x,prime)
        e = t & ~prime
        v = np.where(t,0.,x)
        # Identity for the entire amount lost by the flag-only bound.
        loss = c*c*dot(e,e) + 2*c*(dot(e,np.maximum(v,0.))+
                                   dot(prime,np.maximum(-v,0.)))
        margin = lower-threshold
        assert abs(margin+loss-c*c*dot(prime,prime)) < 1e-9
        result[name] = {key:round(val,10) for key,val in dict(
            lower=lower,threshold=threshold,margin=margin,loss=loss).items()}
    return result


if __name__ == '__main__':
    assert __debug__
    old=json.loads((D/'visible-plan.json').read_text())['N']
    new=[2**22+2*i*i+6*i+2 for i in range(16)]
    omega,mu=sieve(max(new))
    out={name:[test(n,omega,mu) for n in targets]
         for name,targets in [('visible',old),('transfer',new)]}
    print(json.dumps(out,indent=1))
