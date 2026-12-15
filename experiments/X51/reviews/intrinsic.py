"""X51 independent check. Run python3 -B experiments/X51/reviews/intrinsic.py.
Add --scan to replay the selection over X42, --check to compare to the saved record.
Python >=3.8, standard library. No writes. Assertions are part of the certificate.
"""
import argparse
from collections import Counter, defaultdict
from functools import reduce
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
TABLES = HERE.parents[1] / "X42/tables.json"
HASH = "f866f478cf5c280c31a4374baeed381fa3a9df4a4ba6c3e964f5b1f380b90967"
MODS = (13, 17, 19, 23, 29, 31)
FOUR = range(16)
MASKS = tuple(i for i in FOUR if bin(i).count("1") == 2)
SIGNS = tuple((-1)**bin(i).count("1") for i in FOUR)


def w(i):
    return bin(i).count("1")


def margin(a, m):
    return [sum(v for x,v in enumerate(a) if x & m == b)
            for b in FOUR if b & m == b]


def fibre(a, cap):
    # A self-contained exhaustive parameterisation using five entries of the difference.
    def steps():
        for vals in product(*(range(-a[i], cap[i]-a[i]+1) for i in (0,1,2,4,8))):
            b = vals[0]
            h = [-v-b for v in vals[1:]]
            z = []
            for i in FOUR:
                q = SIGNS[i] * (b + sum(h[j] for j in range(4) if i >> j & 1))
                if not (0 <= a[i]+q <= cap[i]):
                    break
                z.append(q)
            else:
                assert all(margin(z,m) == [0]*4 for m in MASKS)
                yield z
    return sorted(steps())


def synthetic():
    out = []
    for mode in ("small", "uniform2", "uniform7"):
        cap = [2 if i in (0,15) else 1 for i in FOUR]
        a = [2 if i == 0 else int(w(i) == 3) for i in FOUR]
        if mode != "small":
            C = int(mode[-1])
            cap = [C]*16
            for i in (5,6,9,10):
                a[i] = C
        steps = fibre(a,cap)
        delta = [SIGNS[i]*(w(i)-2) for i in FOUR]
        assert steps == [delta,[0]*16]
        out.append(dict(mode=mode,capacity=cap,source=a,other=[a[i]+delta[i] for i in FOUR],
                        fibre=len(steps),difference=delta))
    return out


def vectors(d,lo,total):
    if d == 1:
        if total >= lo:
            yield (total,)
        return
    for i in range(lo,total//d+1):
        for row in vectors(d-1,i,total-i):
            yield (i,) + row


def rank(rows):
    basis = {}
    for v in rows:
        row = list(v)
        for p,b in basis.items():
            if row[p]:
                row = [x*b[p]-y*row[p] for x,y in zip(row,b)]
        col = next((i for i,c in enumerate(row) if c),None)
        if col is not None:
            basis[col] = row
    return len(basis)


def primitive(d):
    # Normal forms sum a_i x_i - k via independent coordinate flips,
    # negation and permutation. top=max|f|>=k. Remove the last positive coordinate
    # from the row (1,x) on the zero set without losing rank.
    bound = isqrt((d+1)**(d+1))//(2**d)
    best = {}
    coords = list(product((0,1),repeat=d))
    count = [0,0,0]
    for top in range(1,bound+1):
        for k in range(top+1):
            for a in vectors(d,0,top+k):
                if (k and a[-1]>k) or reduce(gcd,(k,)+a) != 1:
                    continue
                if not k and top != 1:
                    continue
                zeros = [(1,)+x[:-1] for x in coords if sum(i*j for i,j in zip(a,x)) == k]
                if len(zeros)<d or rank(zeros)<d:
                    continue
                nc = all(rank(zeros[:j]+zeros[j+1:])==d for j in range(len(zeros)))
                if top == k:
                    assert nc
                for i,typ in enumerate(("all","forced","centered")):
                    if (i==1 and not nc) or (i==2 and top!=k):
                        continue
                    count[i] += 1
                    best[typ] = dict(height=top,k=k,a=a,zeros=len(zeros))
    return dict(d=d,determinant_bound=bound,orbit_counts=count,maxima=best)


def sieve(n,bound):
    p = bytearray(b'\1')*(n+1)
    p[:2] = b'\0\0'
    for i in range(2,min(bound,isqrt(n))+1):
        if p[i]:
            p[i*i::i] = bytes((n-i*i)//i+1)
    return p


def blocked(y,t):
    return any((t-y)%p==0 for p in MODS)


def label(y,T,P):
    return sum(P[t-y] << j for j,t in enumerate(T))


def code(y,H):
    return sum(blocked(y,t) << j for j,t in enumerate(H))


def true_case(rows,index,mod,residue,tag,bits):
    row = rows[index]
    x,T = row["x"], sorted(map(int,row["ports"]))
    H = [T[j] for j in bits]
    s = next(t for i,t in enumerate(T) if tag >> i & 1)
    lo,hi = (49*x+63)//64, 63*x//64
    assert T[0]-hi>211 and T[-1]-lo<x//2 and lo>x//2
    P = sieve(5*x//4-2,x)
    R = sieve(x,211)
    assert sum(P[x//2:])==row["b"] and sum(P[lo:hi+1])==row["j"]
    addresses = [[[] for _ in FOUR] for _ in (0,1)]
    for y in range(lo+(residue-lo)%mod,hi+1,mod):
        if R[y] and R[s-y] and label(y,T,P)==tag:
            assert P[s-y]
            addresses[P[y]][code(y,H)].append(y)
    a = list(map(len,addresses[1]))
    cap = [a[i]+len(addresses[0][i]) for i in FOUR]
    steps = fibre(a,cap)
    assert len(steps)>1 and all(max(map(abs,z))>=2 for z in steps if any(z))
    def count(arr):
        return [sum(map(int.__and__,arr[:t//2+1],arr[t:t-t//2-1:-1])) for t in T]
    old = count(P)
    witnesses = []
    for delta in steps:
        Q = P.copy()
        remove,add = [],[]
        for i,q in enumerate(delta):
            if q < 0:
                remove.extend(addresses[1][i][:-q])
            if q > 0:
                add.extend(addresses[0][i][:q])
        assert len(remove)==len(add)
        for u,v in zip(remove,add):
            assert P[u] and not P[v] and label(u,T,P)==label(v,T,P)==tag
            assert u%mod==v%mod==residue
            Q[u],Q[v] = 0,1
        assert Q[:x//2]==P[:x//2]
        assert sum(Q[x//2:])==row["b"] and sum(Q[lo:hi+1])==row["j"]
        assert [sum(Q[y] for y in addresses[0][i]+addresses[1][i]) for i in FOUR] == [
            a[i]+delta[i] for i in FOUR]
        assert count(Q)==old
        local = sum(P[s-y]*Q[y] for y in addresses[0][15]+addresses[1][15])
        projected_triples = {str(m):sum(delta[i] for i in FOUR if i&m==m)
                             for m in FOUR if w(m)==3}
        witnesses.append(dict(delta=delta,swaps=list(zip(remove,add)),
                              local_1111=local,triple_all_one_deltas=projected_triples))
    if index==10:
        assert min(cap)>0 and sorted(q["local_1111"] for q in witnesses)==[0,1]
    else:
        assert index==7 and sorted(q["local_1111"] for q in witnesses)==[7,8,9]
    return dict(row=index,x=x,targets=T,holes=H,s=s,residue=residue,mod=mod,tag=tag,
                J=[lo,hi],moduli=MODS,rough=211,capacity=cap,source=a,states=witnesses,
                original_local_1111=a[15],unchanged_whole_table=old,quotas=[row["b"],row["j"]],
                addresses_by_initial_label_and_code=addresses)


def selection(rows):
    # Search for objective 1111 decreasing, no available unit step.
    # In a class with s-th bit 1, s-y is automatically 211-rough.
    def generate(k):
        for z in fibre([k]*16,[2*k]*16):
            if max(map(abs,z))==k:
                yield tuple((i if q>0 else i+16,abs(q)) for i,q in enumerate(z) if q),z
    unit = list(generate(1))
    double = [pair for pair in generate(2) if pair[1][15]<0]
    def possible(ops,c):
        return any(all(c[i]>=v for i,v in op) for op,z in ops)
    assert len(unit)==50
    counts = Counter()
    wins = []
    cache = {}
    for mod,indices in [(3,[8,7,6,9,10,11,3,4,5,0,1,2]),(15,[8,7,6,9,10,11]),(21,[8,7,6,9,10,11])]:
        for index in indices:
            row = rows[index]
            x,T = row["x"], sorted(map(int,row["ports"]))
            lo,hi = (49*x+63)//64,63*x//64
            if index not in cache:
                P,R = sieve(T[-1],x),sieve(x,211)
                cache[index] = []
                for y in range(lo,hi+1):
                    if R[y]:
                        tag = label(y,T,P)
                        if 1 <= w(tag) <= 4:
                            cache[index].append((y,tag,code(y,T),P[y]))
            pool = defaultdict(list)
            for y,tag,h,p in cache[index]:
                pool[tag,y%mod].append((h,p))
            for (tag,r),items in pool.items():
                if len(items) < 12:
                    continue
                for holes in combinations((i for i in range(8) if not (tag>>i&1)),4):
                    mask = sum(1<<j for j in holes)
                    idx = {sum(1<<j for i,j in enumerate(holes) if a>>i&1):a for a in FOUR}
                    c = [0]*32
                    for h,p in items:
                        c[16*p+idx[h&mask]] += 1
                    if not c[31]:
                        continue
                    full = all(c[i]+c[16+i] for i in FOUR)
                    if mod!=3 and not full:
                        continue
                    counts[str(mod)] += 1
                    if possible(unit,c) or not possible(double,c):
                        continue
                    wins.append(dict(row=index,mod=mod,tag=tag,residue=r,holes=holes,full=full))
                    if full:
                        return dict(tested_after_filters=counts,wins=wins)
    raise AssertionError("expected a full-support sample")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--scan",action="store_true")
    parser.add_argument("--check",action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("Please enable assertions")
    data = TABLES.read_bytes()
    assert sha256(data).hexdigest()==HASH
    rows = json.loads(data)
    result = dict(source_sha256=HASH,examples=synthetic(),
                  primitive=[primitive(d) for d in range(3,7)],
                  real=[true_case(rows,7,3,1,150,(0,3,5,6)),true_case(rows,10,21,5,10,(0,2,4,6))])
    if args.scan:
        result["selection"] = selection(rows)
    if args.check:
        saved = json.loads((HERE/"intrinsic.json").read_text())
        if not args.scan:
            del saved["selection"]
        assert json.loads(json.dumps(result))==saved
        print("OK", "scan" if args.scan else "fixed", "X42", [a["row"] for a in result["real"]])
    else:
        print(json.dumps(result,ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
