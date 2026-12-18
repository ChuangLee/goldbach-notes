"""Compare interval control with exact position graphs. All volumes are synthetic."""
import json
from functools import lru_cache
from fractions import Fraction as Q


def ceiling(x, y):
    return -(-x//y)


def farey(P,u,v):
    """Return shortest rational and its parents. All comparisons are integral."""
    assert 0 < u <= v < P
    r,s,j,t = 0,1,1,1
    while True:
        p,q = r+j,s+t
        if p*P < q*u:
            r,s = p,q
        elif p*P > q*v:
            j,t = p,q
        else:
            return (r,s),(p,q),(j,t)


def data(P,u,v):
    (r,s),(p,q),(j,t) = farey(P,u,v)
    A,B = s*v-r*P, j*P-t*u
    if A > B:
        return dict(data(P,P-v,P-u), reflected=True)
    D = s*u-r*P
    K = 1+(B-A)//D
    C = P-A
    loops = []
    for k in range(1,K+1):
        size = t+k*s
        count = j+k*r
        letters = ''.join(str(ceiling((i+1)*count,size) - ceiling(i*count,size))
                          for i in range(size))
        speeds = [Q(v)]*s + [Q(P*count-s*v,size-s)]*(size-s)
        x = Q(0)
        for i,(bit,d) in enumerate(zip(letters,speeds)):
            assert u <= d <= v
            x += P*int(bit) - d
            assert (i == size-1 and x == 0) or (0 < x <= C)
            if i+1 == s:
                assert x == C
        loops.append([letters, str(v), str(speeds[-1])])
    return dict(reflected=False, parents=[[r,s],[j,t]], shortest=[p,q],
                min_width=C, loops=loops)


def live(edges):
    """Iterate until only positions allowing indefinite motion remain."""
    S = set(edges)
    while True:
        T = {x for x in S if edges[x] & S}
        if T == S:
            return S
        S = T


def graph(P,u,v,C):
    return {x:{y for y in range(C+1) if u <= (x-y) % P <= v}
            for x in range(C+1)}


def first_returns(edges):
    assert not live({x:ns for x,ns in edges.items() if x != 0})

    @lru_cache(None)
    def paths(x):
        words = set()
        for y in edges[x]:
            bit = '1' if y > x else '0'
            if y == 0:
                words.add(bit)
            else:
                words.update(bit + w for w in paths(y))
        return words

    return paths(0)


def check(P,u,v):
    expected = data(P,u,v)
    C = expected['min_width']
    if expected['reflected']:
        u,v = P-v,P-u
    assert not live(graph(P,u,v,C-1)), (P,u,v,C)
    actual = first_returns(graph(P,u,v,C))
    assert actual and actual == {r[0] for r in expected['loops']}, (P,u,v,actual,expected)
    return len(actual)


# HOHNER G/C 21-button chart. Each phrase is a single held note.
# Opening = pull, closing = push. Positive coordinate is the open volume.
BUTTONS = {'c1': [4,14], 'd1': [14,5], 'e1': [5,15]}


def performance(B,volumes):
    """Do not impose a choice of endpoint, branch or allowed direction pattern."""
    edges = {}
    for x in range(B+1):
        choices = {(x,())}
        for note, (pull,push) in zip(BUTTONS,volumes):
            choices = {(y,seq+(button,)) for z,seq in choices
                       for (lo,hi),button,d in zip((pull,push),BUTTONS[note],(1,-1))
                       for n in range(lo,hi+1)
                       if 0 <= (y := z+d*n) <= B}
        edges[x] = choices
    allowed = live({x:{y for y,_ in values} for x,values in edges.items()})
    success = sorted({seq for x in allowed for y,seq in edges[x] if y in allowed})
    return dict(volume=B, starts=sorted(allowed), button_triples=success)


def instrument():
    vols = [((300,300),(325,325)),((313,316),(264,285)),((45,45),(55,55))]
    P = 100
    capacities = []
    for i in [0,1]:
        L = vols[0][i][0]
        u,v = (vols[2][1-i][0] - L + m for m in vols[1][1-i])
        capacities.append(L+data(P,u,v)['min_width'])
    assert capacities == [360,391]
    tests = [performance(B,vols) for B in (359,360,390,391)]
    allowed = [(4,5,5),(4,5,15)]
    assert not tests[0]['starts']
    assert tests[1]['button_triples'] == tests[2]['button_triples'] == allowed
    assert tests[3]['button_triples'] == allowed + [(14,14,5),(14,14,15)]
    return dict(buttons_pull_push=BUTTONS, synthetic_volume_intervals_pull_push=vols,
                first_capacity_by_side=capacities, tests=tests)


def main():
    total,returns = 0,0
    for P in range(2,41):
        for u in range(1,P):
            for v in range(u,P):
                returns += check(P,u,v)
                total += 1
    heldout = []
    for args in [(100,19,40),(100,33,36),(101,37,43),(97,39,42),(100,34,41),
                 (139,51,54),(113,27,42),(89,60,63),(57,33,33)]:
        check(*args)
        heldout.append(dict(Puv=args, **data(*args)))
    print(json.dumps(dict(intervals_checked_P_le_40=total, all_return_words=returns,
                          examples=heldout,instrument=instrument()),indent=2))


if __name__ == '__main__':
    main()
