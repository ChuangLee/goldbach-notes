"""Compile the four-shift OR test symbolically. No primality oracle."""
from collections import Counter
from itertools import combinations
from math import prod

PAIRS = (list(combinations(range(4),2)) + [(4,5),(6,7)] +
         [(i,j+4) for i in range(4) for j in range(4) if i!=j])
ROOTS = (0,4,6,7,8,9,11)


def hit(mask):
    return sum(bool(mask & (1<<a | 1<<b)) for a,b in PAIRS)


def polynomial(h):
    return -prod(h-t for t in ROOTS)


def extract(hist):
    if any(type(v) is not int or v<0 for v in hist.values()):
        raise ValueError('计数必须是非负整数')
    possible = {hit(i) for i in range(256)}
    if any(k not in possible and v for k,v in hist.items()):
        raise ValueError('有计数落在不可达读数上')
    w = sum(v*polynomial(k) for k,v in hist.items())
    b = hist.get(10,0)
    return dict(isolated=b,minorant_numerator=w,denominator=polynomial(10),
                ordered_pair_lower=(b+3)//4,
                scope='同一偶数、固定四个互异偶偏移，每个奇平移至多一次。只对真实素数标签有算术含义。')


def compile_test():
    frequency = Counter()
    for m in range(256):
        h = hit(m)
        frequency[h] += 1
        isolated = m in [17<<j for j in range(4)]
        if (h==10)!=isolated or polynomial(h)>polynomial(10)*isolated:
            raise ArithmeticError('探针真值表不一致')
        if bin(m).count('1')<=2 and polynomial(h)!=polynomial(10)*isolated:
            raise ArithmeticError('低阶项未消去')
    # Same single-probe totals for the two tapes, different coincidence totals.
    controls = []
    for rows in ([1,16],[0,17]):
        counts = [sum(bool(m & (1<<a | 1<<b)) for m in rows) for a,b in PAIRS]
        controls.append(dict(words=rows,edge_counts=counts,histogram=dict(Counter(map(hit,rows)))))
    return dict(edges=PAIRS,bit_order=['A0','A1','A2','A3','B0','B1','B2','B3'],
                formal_histogram=dict(sorted(frequency.items())),isolated=10,
                roots=ROOTS,scale=polynomial(10),controls=controls)

def shadow(n,period,pairs,background,offsets):
    """An exact obstruction to aggregating probes separately. Coordinates are formal."""
    if (period<=0 or period%2 or n<=0 or n%(120*period) or
        not 1<=pairs<=n//(120*period) or not 0<=background<=n//(120*period) or
        len(set(offsets))!=4 or any(d%2 for d in offsets) or max(offsets)-min(offsets)>=period):
        raise ValueError('需要正偶周期 L，120L 整除 N，1≤K≤N/(120L)，0≤B≤N/(120L)，四个互异偶偏移的跨度小于 L')
    low = [n//4+1,4*period,pairs]
    high = [n-low[0],-4*period,pairs]
    shifted = [high[0]+period,high[1],pairs]
    common = [n//20+1,period,background]
    return dict(N=n,period=period,offsets=offsets,format='[first, step, count]',
                with_pairs=[common,low,high],without_pairs=[common,low,shifted],
                shared_edge_counts=[2*(2*pairs+background)]*len(PAIRS),
                ordered_centres=[2*pairs,0],bin10=[8*pairs,0],
                scope='synthetic labels, all coprime to period, no primality claim')
