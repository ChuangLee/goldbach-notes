"""Two experimental materials with partial involutions as primitive actions."""
from collections import Counter
from itertools import combinations, product
from math import isqrt
from random import Random


def move(g, word):
    points = tuple(range(len(g[0])))
    for a in word:
        points = tuple(g[a][x] for x in points if g[a][x] >= 0)
    return points


class Signal:
    def __init__(self, g):
        self.g = g
        self.calls = 0

    def ask(self, word):
        self.calls += 1
        for x in range(len(self.g[0])):
            for a in word:
                x = self.g[a][x]
                if x < 0:
                    break
            else:
                return True
        return False


def change(g, k, pi):
    assert all(pi[pi[x]] == x for x in range(len(pi)))
    return g[:k]+[[pi[row[x]] if row[x] >= 0 else -1 for x in pi] for row in g[k:]]


def double():
    # Five anonymous slots in one arm, seven in the other. The left partial
    # matchings retain just the incidence pattern of sums on 3,5,7,11,13.
    left = [(1,0,-1,-1,-1), (2,1,0,-1,-1), (-1,2,1,-1,-1),
            (3,-1,2,0,-1), (4,3,-1,1,0), (-1,4,3,2,1),
            (-1,-1,4,-1,2), (-1,-1,-1,4,3)]
    right = [[(a-j) % 7 if 2*j % 7 != a else -1 for j in range(7)] for a in range(7)]
    cells = list(product(range(5), range(7), range(4)))
    at = {p: i for i, p in enumerate(cells)}
    g = []
    for f in left:
        g.append([at[f[i], (j+(f[i]-i)*(t//2)) % 7, t] if f[i] >= 0 else -1
                  for i, j, t in cells])
    for f in right:
        g.append([at[(i+(f[j]-j)*(t//2)) % 5, f[j], t] if f[j] >= 0 else -1
                  for i, j, t in cells])

    rng = Random(42)
    pi = list(range(len(cells)))
    for p in range(0, len(pi), 2):
        if rng.randrange(2):
            pi[p], pi[p+1] = p+1, p
    pi[:4] = [x ^ 2 for x in pi[:4]]
    old = change(g, len(left), pi)
    twist = list(range(len(cells)))
    twist[5], twist[6] = 6, 5
    return old, change(old, len(left), twist), len(left)


def pool(modulus=97, k=8):
    primes = [x for x in range(3, modulus, 2)
              if all(x % p for p in range(2, isqrt(x)+1))]

    def pick(key):
        counts = Counter(key(x, y) for x, y in combinations(primes, 2))
        return sorted(counts, key=lambda z: (-counts[z], z))[:k]

    return primes, pick(lambda x, y: x+y), pick(lambda x, y: x*y % modulus)


def arithmetic(points, s, p, modulus=97):
    at = {x: i for i, x in enumerate(points)}
    def edge(x, y):
        return at.get(y, -1) if x != y else -1
    return ([[edge(x, a-x) for x in points] for a in s] +
            [[edge(x, a*pow(x, -1, modulus) % modulus) for x in points] for a in p])
