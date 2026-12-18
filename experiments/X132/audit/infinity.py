"""Finite checks for INFINITY (I1) and ORDINAL (2)-(3). Standard library only."""
import argparse
from fractions import Fraction as Q
import hashlib
from itertools import combinations, product
import json
from math import comb, isqrt, prod
from pathlib import Path


def falling(x, n):
    return prod(range(x - n + 1, x + 1))


def count_pair(k, n):
    nodes = (0, 1, *(j*n for j in range(1, k+1)))
    w = [Q(1, prod(x-y for y in nodes if y != x)) for x in nodes]
    pair = []
    for side in [1, -1]:
        weights = {x: abs(c) for x, c in zip(nodes, w) if c*w[0]*side > 0}
        total = sum(weights.values())
        pair.append({x: c/total for x, c in weights.items()})
    assert 0 in pair[0] and 0 not in pair[1]
    # Given r named coordinates, ask for a chosen set of a ones and r-a zeros.
    for r in range(k+2):
        for a in range(r+1):
            values = [sum(w*falling(c, a)*falling(k*n-c, r-a)
                          for c, w in law.items()) / falling(k*n, r) for law in pair]
            if r <= k:
                assert values[0] == values[1]
            elif a == r:
                assert values[0] != values[1]
    return pair


def mobius(k, layers=8):
    n = 2
    while True:
        q = []
        for j in range(layers):
            negative, _ = count_pair(k, n*2**j)
            q.append(1-negative[0])
        if sum(q) < 1:
            break
        n *= 2
    full = (1 << layers) - 1
    mass = {s: prod((w for j, w in enumerate(q) if s >> j & 1), start=Q(1))
            if s.bit_count() <= k else Q(0) for s in range(full+1)}
    # Boolean-lattice inversion of the all-active intersection probabilities.
    expected = dict(mass)
    for j in range(layers):
        for s in range(full+1):
            if not (s >> j & 1):
                mass[s] -= mass[s | (1 << j)]
    assert sum(mass.values()) == 1 and min(mass.values()) >= 0
    assert max(s.bit_count() for s, w in mass.items() if w) == k
    for s, prob in expected.items():
        assert sum(w for t, w in mass.items() if t & s == s) == prob
    assert all(w > 0 for w in q)
    return dict(order=k, layers=layers, initial_n=n,
                negative_open_sum=str(sum(q)), negative_max_open=k,
                positive_nonempty=layers, same_all_patterns_through=k,
                first_difference=k+1, negative_configurations=sum(w>0 for w in mass.values()))


def primes(limit):
    flag = bytearray(b'\1')*(limit+1)
    flag[:2] = b'\0\0'
    for p in range(2, isqrt(limit)+1):
        if flag[p]:
            flag[p*p::p] = b'\0' * ((limit-p*p)//p+1)
    return flag


def endpoints(link_counts, leaves, root_edge, threshold=1):
    """Enumerate all interior colorings and combine endpoint costs exactly."""
    answer = {}
    for c in (0, 1):
        colors = (0, c)
        start = int(root_edge and c == 0)
        costs = {(start, start)}
        for left, right in link_counts:
            local = set()
            for word in product((0, 1), repeat=3+2*leaves):
                x, z, y = word[:3]
                l, r = word[3:3+leaves], word[3+leaves:]
                cx, cy = int(x == colors[left]), int(y == colors[right])
                degrees = [cx+l.count(x), l.count(z)+r.count(z), cy+r.count(y)]
                degrees.extend((x == t)+(z == t) for t in l)
                degrees.extend((z == t)+(y == t) for t in r)
                if max(degrees) <= threshold:
                    local.add((cx*(left == 0)+cy*(right == 0),
                               cx*(left == 1)+cy*(right == 1)))
            costs = {(p+x, q+y) for p, q in costs for x, y in local
                     if max(p+x, q+y) <= threshold}
        answer['same' if c == 0 else 'opposite'] = [list(t) for t in sorted(costs)]
    return answer


def arithmetic(flag, pair, sibling=False):
    """Search for actual positions. All finite prime labels are rechecked."""
    p, q = pair
    old = sorted({0, p, q})
    roots = list(old)
    groups = []
    v = [0, 90, 900, 1200]
    assert len({b-a for a, b in combinations(v, 2)}) == 6
    residue = {l: min(set(range(l)) - {x % l for x in old})
               for l in range(7, 33) if flag[l]}
    limit = len(flag)-1
    def admissible(x):
        return all(x % l != r for l, r in residue.items())
    def match(x, neighbors):
        return admissible(x) and all(bool(flag[abs(x-h)+1]) == (h in neighbors) for h in old)
    assigned = [(p,p), (q,q), (p,q)] if sibling else [(p,q)]*3
    for left, right in assigned:
        for x in range(max(old)+3000, limit//3, 30):
            if match(x,[left]) and match(x+90,[]) and match(x+390,[right]):
                g = [x, x+90, x+390]
                old.extend(g)
                groups.append(g)
                break
        else:
            raise RuntimeError(('main', pair, sibling, groups))
    rows = [n for n in range(1201,limit-max(old)-10,30) if all(flag[n-a] for a in v)]
    cand = []
    for g in groups:
        for j in range(2):
            c = g[j]-v[2*j]
            cand.append([(w,n) for n in rows if (w:=n+c-1)>max(old)+1500
                         and match(w, g[j:j+2])])
    before = list(map(len,cand))
    chosen = [[] for _ in range(6)]
    for _ in range(18):
        i = min((i for i in range(6) if len(chosen[i])<3),
                key=lambda i: Q(len(cand[i]),3-len(chosen[i])))
        if not cand[i]:
            raise RuntimeError(('leaf',pair,sibling,i,before,groups))
        def cost(wn):
            w,_ = wn
            return sum(Q(sum(flag[abs(w-h)+1] for h,_ in cand[j]),len(cand[j]))
                       for j in range(6) if len(chosen[j])<3)
        w,n = min(cand[i], key=cost)
        chosen[i].append([w,n])
        cand = [[(h,a) for h,a in c if h!=w and not flag[abs(w-h)+1]] for c in cand]
    edges = {tuple(sorted((a,b))) for a,b in combinations(roots,2) if flag[b-a+1]}
    for j, (x,z,y) in enumerate(groups):
        left,right = assigned[j]
        edges.update([(left,x),(right,y)])
        for k, endpoints_pair in enumerate([(x,z),(z,y)]):
            for w,n in chosen[2*j+k]:
                assert all(flag[n-a] for a in v)
                assert w == n+endpoints_pair[0]-v[2*k]-1
                edges.update((h,w) for h in endpoints_pair)
                old.append(w)
    assert len(old) == len(set(old))
    actual = {(a,b) for a,b in combinations(sorted(old),2) if flag[b-a+1]}
    assert edges == actual
    missing = {str(l): min(set(range(l)) - {a%l for a in old})
               for l in range(2,len(old)+1) if flag[l]}
    return dict(roots=roots, endpoints=list(pair), attached_to=assigned, v=v,
                triples=groups, available_four_prime_rows=len(rows), initial_counts=before,
                leaves_and_centers=chosen, addresses=len(old), all_pair_tests=comb(len(old),2),
                edges=len(edges), least_missing_residues=missing,
                root_graph='fixed', degree_sequence=sorted(sum(a in e for e in actual) for a in old),
                exact_tag='all required and forbidden edges on actual integers')


def fill_core(cap):
    """Check ORDINAL (5) with exact rationals, zeros and a partial last payment."""
    cap=list(map(Q,cap))
    half=Q(1,2)
    assert len(cap)>=3 and min(cap)>=0 and max(cap)<half and sum(cap)>=half
    s=Q(0)
    intervals=[]
    defects=[]
    for bound in cap:
        amount=min(bound,half-s)
        left,right=s+amount,s+half
        assert left<right and right-left>=half-bound
        intervals.append([left,right])
        defects.append(amount)
        s+=amount
    assert s==half and intervals[0][1]==half and intervals[-1][0]==half
    for (a,b),(c,d) in zip(intervals,intervals[1:]):
        assert a<=c<=b<=d and d-a==half
    return dict(cap=list(map(str,cap)),assigned=list(map(str,defects)),
                intervals=[[str(l),str(r)] for l,r in intervals])


def build():
    flag = primes(25_000_000)
    ordinary = [(0,1)]*3
    rearranged = [(0,0),(1,1),(0,1)]
    reports = dict(three_by_three=endpoints(ordinary,3,True),
                   remove_one_group=endpoints(ordinary[:2],3,True),
                   remove_one_leaf_per_pair=endpoints(ordinary,2,True),
                   preserve_degrees_move_pairs=endpoints(rearranged,3,True))
    assert not reports['three_by_three']['opposite']
    assert all(v['same'] for v in reports.values())
    assert all(v['opposite'] for k,v in reports.items() if k != 'three_by_three')
    inputs = [arithmetic(flag,(0,30)), arithmetic(flag,(0,30),True),
              arithmetic(flag,(0,120))]
    assert inputs[0]['degree_sequence']==inputs[1]['degree_sequence']
    assert not flag[121]
    assert inputs[0]['least_missing_residues']==inputs[1]['least_missing_residues']
    reports['transfer_without_root_edge']=endpoints(ordinary,3,False)
    assert not reports['transfer_without_root_edge']['opposite']
    return dict(meaning='Finite checks only. The analytic-completeness and infinitude arguments are in ORDINAL.md.',
                rational_layers=[mobius(k) for k in (1,2,3,4,5,6)],
                arithmetic=inputs, max_same_color_degree_one=reports,
                exact_intervals=[fill_core(row) for row in [
                    ['1/6']*3, ['0','1/3','0','1/13','1/5','0'],
                    ['1/8','1/32','1/16','1/5','1/6']]])


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    path=Path(__file__).with_suffix('.json')
    data=json.dumps(build(),ensure_ascii=False,indent=2,sort_keys=True)+'\n'
    if args.check:
        assert data==path.read_text(), 'stored replay differs'
    else:
        path.write_text(data)
    print(path.name,hashlib.sha256(data.encode()).hexdigest())
