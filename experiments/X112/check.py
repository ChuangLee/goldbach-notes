"""Small adversarial checks. No network, classifier or prime data files."""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
import json
from math import comb
from pathlib import Path
import random
from measure import frontier, arithmetic, reflection
from observe import hahn, menu, empty, series, answer


def exact_score():
    rng = random.Random(112)
    total = 0
    for n in range(1, 7):
        for _ in range(8):
            pairs = [(rng.randint(-3,4),rng.randint(-2,4)) for _ in range(n)]
            brute = {}
            for bits in product((0,1),repeat=2*n):
                value=sum(a*i+b*j for (a,b),i,j in zip(pairs,bits[::2],bits[1::2]))
                hits = sum(i*j for i,j in zip(bits[::2],bits[1::2]))
                brute[hits] = max(brute.get(hits,-100),value)
            for need in range(-1,max(brute.values())+2):
                r=frontier(pairs,need)
                best=min((k for k,v in brute.items() if v>=need),default=None)
                assert r['min_pairs']==best and r['free']==brute[0]
                total += 1
    return total


def designs():
    # All perfect matchings of four labelled vertices. For nonuniform weights
    # the theorem uses colouring. This small test independently checks mixtures
    # with equal tickets and the optimum for two versus three tickets.
    edges = [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
    passed = 0
    for k in (1,2,3):
        for t in range(5):
            def cost(matching,ones):
                return sum(a in ones and b in ones for a,b in matching)
            def worst(chosen):
                return min(F(sum(cost(e,o) for e in chosen),2*k)
                           for o in combinations(range(4),t))
            best=max(worst(es) for es in combinations_with_replacement(edges,k))
            assert best==F(menu(k,1,F(t,4))['guarantee'])
            passed+=1
    return passed


def bins():
    count=0
    for m in range(2,34):
        for d in range(1,m):
            hahn(m,d)
            count+=1
    # Two different zero masses share all supplied moments.
    d=7
    parity=[]
    for side in (0,1):
        law={k:F(comb(d+1,k),2**d) for k in range(side,d+2,2)}
        moms=[sum(prob*comb(k,i) for k,prob in law.items()) for i in range(1,d+1)]
        parity.append((moms,law.get(0,0)))
    assert parity[0][0]==parity[1][0] and parity[0][1]!=parity[1][1]
    r=empty(d+1,parity[0][0])
    assert all(F(r['lower'])<=a<=F(r['upper']) for _,a in parity)
    noise=F(1,40)
    shifted=list(parity[0][0])
    shifted[-1]+=noise
    rr=empty(d+1,shifted,noise)
    assert all(F(rr['lower'])<=a<=F(rr['upper']) for _,a in parity)
    return count,dict(moments=[str(i) for i in parity[0][0]],
                      different=[str(p[1]) for p in parity],
                      bound=[r['lower'],r['upper']],with_noise=[rr['lower'],rr['upper']])


def decision():
    z=0
    for i in range(11,20):
        s=F(i,20)
        for j in range(1,22):
            a=(1-s)*F(j,5)
            for mode in ['square_root','continued','strip']:
                r=series(mode,s,a)
                assert r['decision']==('incompatible' if j<5 else
                                       'transfer' if j<=10 else 'separated')
                if j>10:
                    assert F(r['charge_at_most']) < a
                z+=1
    return z


def replay():
    base=Path(__file__).resolve().parent
    read=lambda f: json.loads((base/f).read_text())
    answers=read('answers.json')
    for k,v in read('requests.json').items():
        assert answer(v)==answers[k]
        if k.startswith('empty-'):
            assert F(answers[k]['lower'])<=F(1,3)<=F(answers[k]['upper'])
    data=read('integers.json')
    rows=data['initial']+data['holdout']
    primes=arithmetic(max(r['n'] for r in rows))
    for item in rows:
        assert json.loads(json.dumps(reflection(item['n'],primes)))==item
    return len(rows)


if __name__=='__main__':
    n,foil=bins()
    print(json.dumps(dict(frontier=exact_score(),colour=designs(),hahn=n,
                          parity=foil,boundaries=decision(),real=replay()),indent=2))
