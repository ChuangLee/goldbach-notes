"""Exhaustive double-coset counts over the two prime fields F_2 and F_3.

Run with Python 3.10+ and no dependencies. The program writes to stdout only.
"""

from collections import Counter, deque
from functools import lru_cache
from itertools import permutations
from math import prod


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def ideals(n, relations):
    return tuple(
        mask for mask in range(1 << n)
        if all(not (mask >> j & 1) or (mask >> i & 1) for i, j in relations)
    )


def block_chain(n, cuts):
    return (0, *((1 << i) - 1 for i in cuts), (1 << n) - 1)


def classes(n, lattice):
    groups = {}
    for i in range(n):
        containing = [mask for mask in lattice if mask >> i & 1]
        principal = (1 << n) - 1
        for mask in containing:
            principal &= mask
        groups[principal] = groups.get(principal, 0) | (1 << i)
    # Strictly smaller principal ideals come first, giving a linear extension.
    return sorted(groups.items(), key=lambda item: (item[0].bit_count(), item[0]))


def gl_size(n, q):
    return prod(q**n - q**i for i in range(n))


def stabilizer_size(groups, q):
    off_block = sum(block.bit_count() * (down ^ block).bit_count()
                    for down, block in groups)
    return q**off_block * prod(gl_size(block.bit_count(), q) for _, block in groups)


class Ambient:
    def __init__(self, n, q):
        self.n = n
        self.q = q
        self.powers = [q**i for i in range(n)]
        self.vectors = range(q**n)
        self.supports = tuple(
            sum(1 << i for i, power in enumerate(self.powers) if v // power % q)
            for v in self.vectors
        )
        self.actions = {}

    def coordinate_space(self, mask):
        # A subspace is the bitset of all its vectors, including zero.
        return sum(1 << v for v, support in enumerate(self.supports)
                   if support & ~mask == 0)

    def action(self, kind, i=0, j=0):
        key = (kind, i, j)
        if key in self.actions:
            return self.actions[key]
        q, powers = self.q, self.powers
        images = []
        for v in self.vectors:
            a, b = v // powers[i] % q, v // powers[j] % q
            if kind == "add":
                w = v + ((a + b) % q - a) * powers[i]
            elif kind == "scale":
                w = v + (2 * a % q - a) * powers[i]
            elif kind == "swap":
                w = v + (b - a) * (powers[i] - powers[j])
            elif kind == "cycle":
                w = (v % powers[-1]) * q + v // powers[-1]
            else:
                raise ValueError(kind)
            images.append(1 << w)

        @lru_cache(maxsize=None)
        def move(subspace):
            return sum(images[v] for v in bits(subspace))

        self.actions[key] = move
        return move

    def full_generators(self):
        generators = []
        if self.n >= 2:
            generators.extend([self.action("swap", 0, 1), self.action("add", 0, 1)])
        if self.n >= 3:
            generators.append(self.action("cycle"))
        if self.q == 3:
            generators.append(self.action("scale"))
        return generators

    def incidence_generators(self, groups):
        generators = [self.action("add", i, j) for down, block in groups
                      for j in bits(block) for i in bits(down) if i != j]
        if self.q == 3:
            generators.extend(self.action("scale", i) for i in range(self.n))
        return generators


def orbit(seed, generators):
    seen = {seed}
    todo = deque([seed])
    while todo:
        state = todo.popleft()
        for move in generators:
            other = tuple(move(space) for space in state)
            if other not in seen:
                seen.add(other)
                todo.append(other)
    return seen


def passes_certificate(profile, left, windows, row_groups, col_groups, whole):
    # Entries at the two omitted column windows are universal.
    values = {(a, b): profile[j * len(left) + i]
              for j, b in enumerate(windows) for i, a in enumerate(left)}

    def d(a, b):
        if b == 0:
            return 0
        if b == whole:
            return a.bit_count()
        return values[a, b]

    prefix = 0
    for principal, block in col_groups:
        old = prefix
        prefix |= block
        if sum(d(down, prefix) - d(down ^ part, prefix)
               for down, part in row_groups) != prefix.bit_count():
            return False
        for down, _ in row_groups:
            if (d(down, old) + d(down, principal)
                    != d(down, prefix) + d(down, principal ^ block)):
                return False
    return True


def counts(n, q, left, right):
    field = Ambient(n, q)
    whole = (1 << n) - 1
    windows = tuple(b for b in right if b not in (0, whole))
    row_groups, col_groups = classes(n, left), classes(n, right)
    standard = tuple(field.coordinate_space(b) for b in windows)
    universe = orbit(standard, field.full_generators())
    assert len(universe) * stabilizer_size(col_groups, q) == gl_size(n, q)

    targets = [field.coordinate_space(a) for a in left]
    logq = {q**i: i for i in range(n + 1)}
    profiles = {state: bytes(logq[(space & target).bit_count()]
                             for space in state for target in targets) for state in universe}
    generators = field.incidence_generators(row_groups)
    remaining = set(universe)
    orbit_counts = Counter()
    while remaining:
        seed = next(iter(remaining))
        members = orbit(seed, generators)
        assert members <= remaining
        profile = profiles[seed]
        assert all(profiles[other] == profile for other in members)
        orbit_counts[profile] += 1
        remaining.difference_update(members)

    permutation_profiles = set()
    for perm in permutations(range(n)):
        images = [sum(1 << perm[j] for j in bits(b)) for b in windows]
        permutation_profiles.add(bytes((mask & a).bit_count() for mask in images for a in left))
    assert all(orbit_counts[v] == 1 for v in permutation_profiles)
    assert {v for v in orbit_counts if passes_certificate(
        v, left, windows, row_groups, col_groups, whole)} == permutation_profiles
    return (len(universe), sum(orbit_counts.values()), len(orbit_counts),
            len(permutation_profiles), max(orbit_counts.values()))


def reflection(n):
    # Bits 1,...,n-1 label the elements. Ordered pairs of principal ideals.
    down = [sum(1 << d for d in range(1, x + 1) if x % d == 0) for x in range(1, n)]
    reflected = [sum(1 << (n - d) for d in bits(mask)) for mask in down]
    lower_half = (1 << ((n + 1) // 2)) - 2
    split = [(mask & ~rmask & lower_half, rmask & ~mask & lower_half)
             for mask, rmask in zip(down, reflected)]
    signs = Counter()
    smallest, largest = 0, 0
    positive_pairs = []
    for x, (a, (ap, am)) in enumerate(zip(down, split), start=1):
        for y, (b, rb, (bp, bm)) in enumerate(zip(down, reflected, split), start=1):
            difference = (a & rb).bit_count() - (a & b).bit_count()
            opposite = (ap & bm).bit_count() + (am & bp).bit_count()
            same = (ap & bp).bit_count() + (am & bm).bit_count()
            assert difference == opposite - same
            if difference > 0:
                positive_pairs.append((x, y))
            signs[(difference > 0) - (difference < 0)] += 1
            smallest = min(smallest, difference)
            largest = max(largest, difference)
    assert sum(signs.values()) == (n - 1)**2
    stats = (signs[-1], signs[0], signs[1], smallest, largest)
    return stats, positive_pairs


def main():
    cases = []
    for n in (2, 3):
        chain = block_chain(n, range(1, n))
        boolean = ideals(n, [])
        cases.extend([(n, "C", "C", chain, chain), (n, "B", "C", boolean, chain),
                      (n, "B", "B", boolean, boolean)])
    fork = ideals(3, [(0, 1), (0, 2)])
    coroot = ideals(3, [(1, 0), (2, 0)])
    two_chains = ideals(4, [(0, 1), (2, 3)])
    weighted_fork = ideals(4, [(0, 1), (1, 0), (0, 2), (0, 3)])
    cases.extend([(3, "Y", "Y", fork, fork), (3, "Y", "Yop", fork, coroot),
                  (3, "0", "B", block_chain(3, []), ideals(3, [])),
                  (4, "B", "C", ideals(4, []), block_chain(4, [1, 2, 3])),
                  (4, "B", "C13", ideals(4, []), block_chain(4, [1, 3])),
                  (4, "2+2", "2+2", two_chains, two_chains),
                  (4, "W", "W", weighted_fork, weighted_fork),
                  (6, "B", "C2", ideals(6, []), block_chain(6, [2]))])
    print("n L M q right_group_orbits double_cosets profiles perm_profiles max_orbits_per_profile")
    for n, first, second, left, right in cases:
        for q in (2, 3):
            print(n, first, second, q, *counts(n, q, left, right), flush=True)
    print("N negative zero positive min max (ordered principal pairs)")
    for n in (30, 60, 210):
        stats, positive = reflection(n)
        print(n, *stats, "positive pairs:", positive)


if __name__ == "__main__":
    main()
