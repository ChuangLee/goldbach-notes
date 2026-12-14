"""Identify the five-row spectra. Lift the entire M56 orbit to actual four-state words."""
from collections import Counter
from functools import lru_cache
from itertools import product
import json
import sys
import numpy as np
from spectrum import det, spectral, HERE

sys.path.insert(0,str(HERE.parent/'M56'))
import five
import glue
import ring
from pool import couplings

OLD = HERE.parent/'M56'
BASE = (1,2,2)


def canonical(z):
    # At every vertex, the least frequent letter goes first.
    mass = z.sum(axis=2)
    assert np.all(np.sort(mass,axis=1)==BASE)
    orders = [np.roll(np.arange(3),-j) for j in mass.argmin(axis=1)]
    return np.array([a[u][:,v] for a,u,v in zip(z,orders,orders[1:]+orders[:1])]),orders


def orbit(A):
    for shift in range(4):
        for flips in product([(0,1,2),(0,2,1)],repeat=4):
            E = five.relabel(A.reshape(4,9),flips,shift)
            yield tuple(ring.flat(E)),shift,flips


def classify(A):
    support = {key for key,_,_ in orbit(A)}
    assert len(support)==64
    types = (BASE,(1,1,3))
    total = 0
    hits = Counter()
    seen = set()
    for margins in product(types,repeat=4):
        bins = [list(couplings(margins[i],margins[(i+1)%4])) for i in range(4)]
        candidates = np.array(list(product(*bins)),dtype=np.int64)
        total += len(candidates)
        s = spectral(candidates)
        for j in np.flatnonzero((s[:,0]==10)&(s[:,2]==2)):
            hits[int(s[j,1])] += 1
            if s[j,1]==-1:
                seen.add(tuple(candidates[j].ravel()))
    assert seen==support and hits=={-19:128,-1:64}
    return dict(standard_tables=total,second_coefficient=dict(sorted(hits.items())))


@lru_cache(None)
def states(d):
    # Designate one of the three letters as the one that P enters with a minus.
    basis = np.eye(3,dtype=np.int64)
    alphabet = np.vstack((basis,1-2*basis[d]))
    X = np.array(list(product(range(4),repeat=5)))
    W = X[np.all(alphabet[X].sum(axis=1)==BASE,axis=1)]
    return alphabet[W],(W==3).sum(1)


@lru_cache(None)
def transition(d,e,cell):
    A,B = states(d)[0],states(e)[0]
    return np.all(np.einsum('avi,bvj->abij',A,B)==np.array(cell).reshape(3,3),axis=(2,3))


def counts(A,ds):
    # Condition on the number of P's in each column. Trace of the Boolean
    # compatibility matrices over the integers counts labelled row fillings.
    counts_per_site = [states(d)[1] for d in ds]
    edges = [transition(d,ds[(i+1)%4],tuple(A[i].ravel())) for i,d in enumerate(ds)]
    out = Counter()
    for j in np.unique(counts_per_site[0]):
        # All choices of column zero in this stratum differ by a row permutation.
        start = np.flatnonzero(counts_per_site[0]==j)
        a = start[0]
        for b in np.flatnonzero(edges[0][a]):
            for c in np.flatnonzero(edges[1][b]):
                for d in np.flatnonzero(edges[2][c]&edges[3][:,a]):
                    key = (int(j),int(counts_per_site[1][b]),int(counts_per_site[2][c]),
                           int(counts_per_site[3][d]))
                    out[key] += len(start)
    # Independent trace with no grouping at the first vertex.
    assert sum(out.values())==np.trace(edges[0].astype(np.int64)@edges[1]@edges[2]@edges[3])
    return out


def rule(A):
    assert list(abs(det(A)))==[2,1,1,1]
    result = {}
    for ds in product(range(3),repeat=4):
        got = counts(A,ds)
        expected = {tuple(int(v==i) for v in range(4)):120 for i in (2,3) if ds[i]==0}
        assert got==expected
        result[''.join(map(str,ds))] = {''.join(map(str,k)):v for k,v in sorted(got.items())}
    return result


def decode(Z):
    # Only for the nonnegative M56 spectrum; no true PP locations as inputs.
    assert Z.min()>=0 and spectral(Z[None])[0].tolist()==[10,-1,2]
    special = list(abs(det(Z))).index(2)
    return [v for v in range(4) if (v-special)%4 in (2,3) and Z[v,2].sum()==1]


def switches(Z,book):
    # Exchange two equal-mass labels on the outgoing side only. Keep the
    # original physical label for the negative component at every vertex.
    result = {}
    edges = Z.reshape(4,9).tolist()
    for bits in product(range(2),repeat=4):
        y = np.array(glue.glued(edges,bits)).reshape(4,3,3)
        spectrum = spectral(y[None])[0].tolist()
        table,order = canonical(y)
        negative = tuple(int(np.flatnonzero(idx==2)[0]) for idx in order)
        hist = Counter()
        for key,mult in counts(table,negative).items():
            hist[sum(key)] += mult
        assert (tuple(spectrum) in book)==(hist[0]>0)
        result[''.join(map(str,bits))] = dict(spectrum=spectrum,G=dict(sorted(hist.items())))
    return result


def compress_switches(audit,book):
    family = {tuple(row['spectrum']) for example in audit for row in example['switches'].values()}
    assert len(family)==10
    def residues(allowed,m,u):
        return {sum(x*y for x,y in zip(s,u))%m for s in family if (s in book)==allowed}
    for m in range(2,7):
        assert all(residues(True,m,u)&residues(False,m,u) for u in product(range(m),repeat=3))
    out = {'zero_allowed':[], 'zero_excluded':[]}
    for s in sorted(family):
        z = (1+sum(s))%7
        assert (z in (0,3,5))==(s not in book)
        out['zero_allowed' if s in book else 'zero_excluded'].append([s,z])
    out['outside_family_controls'] = [min(s for s in book if (1+sum(s))%7==z) for z in range(7)]
    return out


def run():
    atlas = json.loads((OLD/'five.json').read_text())
    reps = atlas['classes'][0]
    assert five.match_vc(reps)==atlas['VC_table_I']
    A = canonical(np.array(reps[0]).reshape(4,3,3))[0]
    census = classify(A)
    book = rule(A)
    keys = {k for k,_,_ in orbit(A)}
    assert all(tuple(canonical(np.array(r).reshape(4,3,3))[0].ravel()) in keys for r in reps)
    audit = []
    spectra = set(map(tuple,json.loads((HERE/'spectrum.json').read_text())['values']))
    for rec in json.loads((OLD/'scan.json').read_text()):
        for h in rec['hits']:
            n,rows = rec['N'],h['rows']
            Z = np.array(ring.inverse(ring.raw_tables(n,rows))).reshape(4,3,3)
            candidates = decode(Z)
            actual = [v for row in rows for v,x in enumerate(row) if ring.prime(x) and ring.prime(n-x)]
            assert len(actual)==1 and actual[0] in candidates
            audit.append(dict(N=n,h=h['h'],k=h['k'],block=h['block'],candidates=candidates,
                              vertex=actual[0],switches=switches(Z,spectra)))
    return dict(census=census,base=A.tolist(),lifts=book,audit=audit,
                switch_rule=compress_switches(audit,spectra))


if __name__=='__main__':
    print(json.dumps(run(),separators=(',',':')))
