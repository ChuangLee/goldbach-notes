"""X130 [B] Three synthetic controls. Run with Python 3, no dependencies."""
from collections import Counter
from itertools import combinations, permutations, product
from math import exp, factorial, log, prod
import json


def choose(preferences, unavailable=()):
    free = set(range(len(preferences))) - set(unavailable)
    answer = []
    for order in preferences:
        chosen = next((house for house in order if house in free), None)
        answer.append(chosen)
        free.discard(chosen)
    return tuple(answer)


def city(n):
    # Preference over already claimed lower indices never matters. Enumerate
    # every permutation of the private, still-available fallback rankings.
    base = tuple(range(n + 1))
    rankings = [[(i,) + r + tuple(range(i))
                 for r in permutations(range(i + 1, n + 1))] for i in base]
    tests = [tuple(combinations(base, k)) for k in range(n)]
    outputs, queries = [set() for _ in tests], Counter()
    for profile in product(*rankings):
        signature = ()
        for k, cases in enumerate(tests):
            answers = tuple(choose(profile, d) for d in cases)
            signature += answers
            outputs[k].add(signature)
            if k == 0:
                assert answers == (base,)
            if k == 1:
                path = tuple(i for i, j in enumerate(answers[0]) if i != j)
                assert path[0] == 0 and path[-1] == n
                queries[path] += 1
                assert all(answer[-1] is None for answer in answers)
            for answer in answers:
                assert answer[n+1-k:] == (None,) * k
    counts = [len(s) for s in outputs]
    formula = [prod(factorial(i)//factorial(max(i-k, 0)) for i in base)
               for k in range(n)]
    assert counts == formula and counts[1] == factorial(n)
    assert len(queries) == 2**(n-1)
    return dict(n=n, observed_origins=base[1:] + (None,), destinations=base,
                profiles=counts[-1], responses_up_to_k=counts,
                deleting_zero=[dict(changed=path, profiles=count)
                               for path, count in sorted(queries.items())])


def collision():
    p = [(0, 1, 2, 3), (1, 2, 3, 0), (2, 3, 0, 1), (3, 0, 1, 2)]
    q = [(0, 1, 3, 2)] + p[1:]
    tests = [(), (0,), (1,), (2,), (3,)]
    same = [choose(p, d) for d in tests]
    diff = [choose(l, (0, 1)) for l in (p, q)]
    assert same == [choose(q, d) for d in tests] and diff[0] != diff[1]
    # If agent zero prefers opting out to remaining houses, eviction need not
    # reach the last agent. A truncated list encodes acceptability.
    outside = [(0,)] + p[1:]
    assert choose(outside) == choose(p)
    assert choose(outside, (0,)) == (None, 1, 2, 3)
    return dict(profiles=[p, q], removals=tests, same=same,
                remove_01=diff, outside_option=outside,
                remove_0_with_outside_option=choose(outside, (0,)))


def stage(n):
    # Reichel et al., Tables 3 and 4 and sec. 5. H = S3+, M = S2+.
    a, b = n/180/11, n/180/40
    def k(t):
        return a/(a-b)*(exp(-b*t)-exp(-a*t))
    def m(t, H, M):
        return H*k(t)+M*exp(-b*t)
    loss = exp(-11*b)-exp(-26*b)
    gain = k(26)-k(11)
    h = loss/(loss+gain)
    middle = m(11, h, 1-h)
    incoming = h*(exp(-11*a)-exp(-26*a))
    assert abs(m(26, h, 1-h)-middle) < 1e-12
    return dict(ne=n, peak_year=log(a/b)/(a-b), flat_2007_22_H_share_of_HM=h,
                flat_middle=middle, flat_incoming= incoming, flat_outgoing=incoming,
                tab4_endpoint_ratio_2007_22=m(26, 8, 73)/m(11, 8, 73),
                max_ratio_2022_37=k(41)/k(26),
                delayed_15y_max_ratio_2022_37=k(26)/k(11))


def layers(width, changing):
    # Signed thicknesses. Undo the latest layer on each erosion.
    level = [1, -1] + [0]*(width-2) if changing else [0]*width
    steps = level*3 + [1] + [0]*(width-1)
    kept = []
    for i, delta in enumerate(steps, 1):
        if delta == 1:
            kept.append(i)
        elif delta == -1:
            kept.pop()
    def classify(w):
        result = Counter()
        for start in range(0, len(steps), w):
            if any(start < i <= start+w for i in kept):
                result['preserved'] += 1
            elif any(steps[start:start+w]):
                result['erased'] += 1
            else:
                result['stasis'] += 1
        return dict(result)
    return dict(steps=steps, kept=kept, fine=classify(1), coarse=classify(width))


def tails(K):
    # Two synthetic infinite continuations, with identical first K states.
    # An integer certificate uses exp(4*(K-1)) < 3**(4*(K-1)).
    n = 100*(K+1)*3**(4*(K-1))
    a = [i*(i-1) for i in range(2, K+1)]
    assert a[-1] < (K-1)*(K+1)
    assert 100*3**(4*(K-1))*(K+1) < n+1
    r = exp(4*(K-1))*(K+1)/(n+1)
    return dict(common_rates=a, from_state=n, deadline=4,
                fast_lower=.75, slow_upper=r)


def experiments():
    geology = []
    for w in (4, 8):
        static, mobile = (layers(w, c) for c in (False, True))
        assert static['kept'] == mobile['kept']
        assert mobile['fine']['stasis'] > mobile['fine']['erased']
        assert mobile['coarse'] == {'erased': 3, 'preserved': 1}
        geology.append(dict(width=w, static=static, mobile=mobile))
    skies = [stage(n) for n in (140, 160, 180)]
    assert all(x['max_ratio_2022_37'] < .891 and
               x['delayed_15y_max_ratio_2022_37'] > 1 for x in skies)
    return dict(city=[city(n) for n in (3, 4)], witness=collision(),
                sky=skies, strata=geology, tails=[tails(k) for k in (3, 5, 17)])


if __name__ == '__main__':
    print(json.dumps(experiments(), sort_keys=True, indent=2))
