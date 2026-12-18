"""First returns with the same observations. Exact integers and rational volumes."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
import json

from bellows import live
from loom import chart, seam, shortest, other, inspect, turns


def cyclic(rows,k):
    return Counter((rows+rows)[i:i+k] for i in range(len(rows)))


def core(rows,W):
    """Keep only transitions on doubly infinite paths through real thread states."""
    assert shortest(rows,W-1,3) is None
    before = seam(rows,W,3,offset=1)
    past = live(before)
    after = {x:{y for y in past if x in before[y]} for x in past}
    both = live(after)
    assert len({x for x,z,age in both}) == len(both)
    return sorted((u[0],v[0]) for u in both for v in after[u] & both)


def pair(L):
    assert L % 2 == 1 and L >= 27
    rows = chart([L,L-4,1,9])
    twin = ''.join(other(c) for c in chart([L,1,9,L-4]))
    N,W = len(rows),2*(L+12)
    assert N == len(twin) == 6*L+10
    K = 3*L-12
    assert cyclic(rows,K) == cyclic(twin,K)
    assert cyclic(rows,K+1) != cyclic(twin,K+1)
    first = [(0,24), (24,12), (12,0)]
    second = [(0,24), (24,16), (16,8), (8,0)]
    def mirror_both(edges):
        return sorted(set(edges + [(W-x,W-y) for x,y in edges]))
    u,v = core(rows,W), core(twin,W)
    assert u == mirror_both(first+second) and v == mirror_both(first)
    ans = dict(L=L,N=N,last_equal_k=K,width=W,U=u,V=v)
    if L == 33:
        edit = rows[:184]+other(rows[184])+rows[185:]
        altered = core(edit,W)
        assert altered == mirror_both(second)
        ans.update(U_rows=rows,V_rows=twin,flip_row_185=altered)
    return ans


def sparse(k, mode, eta):
    """Use physical aperture values at each of the three notes, in the low branch."""
    m = 3*k-1
    if mode == 'even':
        extra = [Q(1,m)]*m
    else:
        extra = [(1-eta)/(2*(m-1))]*(m-1) + [(1+eta)/2]
    deltas = [Q(13)]*3 + [10+y for y in extra]
    assert sum(x-10 for x in deltas) == 10
    x,peak,zero,near,bits = 0,0,[],[],[]
    for i,delta in enumerate(deltas,1):
        assert 10 < delta <= 13
        x += 80
        assert 0 <= x <= 101
        peak = max(peak,x)
        x -= 65+delta
        assert 0 <= x <= 101
        choices = [(x+d*15,d) for d in (-1,1) if 0 <= x+d*15 <= 21]
        assert len(choices) == 1
        x,d = choices[0]
        bits.append(int(d>0))
        if x == 0:
            zero.append(i)
        if x <= eta:
            near.append(i)
        if i >= 5 and i%3 == 2:
            assert x <= 1
    assert zero == [2+3*k] and peak == 101
    if mode == 'even':
        assert len(near) == 1+int(eta*m/3)
    else:
        assert near == zero
    return bits,near


def nonrepeating():
    eta = Q(1,10)
    taps,obs = [0],[]
    for j in range(8):
        k = 3**j
        a,f = sparse(k,'even',eta)
        b,g = sparse(k,'late',eta)
        assert a == b
        assert len(a) > taps[-1]
        taps.append(taps[-1]+len(a))
        obs.append(dict(k=k, length=len(a), hits_even=len(f), hits_late=len(g)))
    distances = [b-a for a,b in combinations(taps,2)]
    assert len(set(distances)) == len(distances)
    return dict(eta=str(eta),times=taps,distinct_differences=len(distances),blocks=obs)


def bank(m):
    L = 4*m-1
    lengths = []
    for a in range(2,m+1):
        w = [L,L-a+1,a]
        r = chart(w*2)
        assert len(r) == 12*L-6
        # Inspect a single common starting orientation, without expanding the LCM.
        word = []
        for i in range(2*a):
            for weight,sign in zip(w,[1,-1,1 if i == 0 else -1]):
                word += turns(weight,sign)
        target = ''.join(c*2 for c in r) * a
        assert inspect(word,1,target[1:] + target[0]) == [2*(L+2*a-1),3]
        lengths.append(a)
    return dict(columns=m-1,rows=12*L-6,width=12*m-4,least_laps=lcm(*lengths))


def main():
    print(json.dumps(dict(pairs=[pair(L) for L in [27,33,49]], sparse=nonrepeating(),
                          bank=[bank(m) for m in [10,20]]),indent=2))


if __name__ == '__main__':
    main()
