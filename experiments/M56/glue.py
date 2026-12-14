"""Preserve all edge histograms up to naming and all labelled one-site counts."""
from itertools import product
import json
import ring
from pool import fill_cycle


def glued(edges, bits):
    out = []
    for v,row in enumerate(edges):
        mass = [sum(row[j:j+3]) for j in (0,3,6)]
        assert sorted(mass)==[1,2,2]
        order = list(range(3))
        if bits[v]:
            a,b = (i for i in order if mass[i]==2)
            order[a],order[b] = b,a
        out.append([row[3*a+b] for a in order for b in range(3)])
    assert ring.check_tables(out)==5
    return out


def compare(edges):
    cuts = [ring.chsh(p,s) for p in ring.CODES for s in ring.SIGNS]
    cg = [ring.ternary(p) for p in ring.PERMS]
    out = {}
    for bits in product(range(2),repeat=4):
        view = glued(edges,bits)
        rows = fill_cycle(view)
        chsh = max(ring.dot(f,ring.flat(view)) for f in cuts)
        score = max(ring.dot(f,ring.flat(view)) for f in cg)
        if rows is None:
            assert chsh>0 or score>10
        else:
            assert chsh<=0 and score<=10
        out[''.join(map(str,bits))] = dict(chsh_excess=chsh,I3=score,rows=rows)
    return out


if __name__=='__main__':
    data = compare(ring.inverse(ring.raw_tables(1<<22,ring.ROWS)))
    print(json.dumps(data,separators=(',',':')))
