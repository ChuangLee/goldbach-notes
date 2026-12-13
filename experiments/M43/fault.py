"""Move one failed test on a space of anonymous two-colourings."""
from collections import defaultdict
from itertools import combinations
from struct import Struct

ROW = Struct('<QB')


def bits(m):
    while m:
        yield m & -m
        m &= m-1


def encode(width, table):
    return bytes([width])+b''.join(ROW.pack(x, table[x]) for x in sorted(table))


def decode(data):
    return (1 << data[0])-1, dict(ROW.iter_unpack(data[1:]))


def moves(data):
    full, table = decode(data)
    edges = defaultdict(list)
    # Group masks which coincide after removing one occupied position.
    groups = defaultdict(list)
    for x in table:
        for b in bits(x):
            groups[x ^ b].append(x)
    for group in groups.values():
        for x, y in combinations(group, 2):
            if table[x] != table[y]:
                edges[x].append(y)
                edges[y].append(x)
    return table, edges


def visit(data):
    table, edges = moves(data)
    labels = set(table.values())
    isolated = labels-{table[x] for x in edges}
    cold = sorted(x for x in table if table[x] in isolated)
    warm = sorted(x for x in table if table[x] not in isolated)
    jump = min((x ^ y).bit_count() for x in cold for y in warm)

    def extend(path, seen):
        if seen == labels:
            return path
        for y in sorted(edges[path[-1]]):
            if table[y] not in seen:
                out = extend(path+[y], seen | {table[y]})
                if out:
                    return out

    for x in cold:
        for y in warm:
            if (x ^ y).bit_count() == jump and y in edges:
                path = extend([x, y], {table[x], table[y]})
                if path:
                    return dict(start=x, labels=[table[z] for z in path],
                                toggle=[a ^ b for a, b in zip(path, path[1:])],
                                isolated=sorted(isolated), jump=jump//2,
                                mobile=len(edges))
    raise ValueError('no walk visits every failure once')


if __name__ == '__main__':
    from pathlib import Path
    import sys
    print(visit(Path(sys.argv[1]).read_bytes()))
