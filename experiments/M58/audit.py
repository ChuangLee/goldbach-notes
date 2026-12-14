"""What did the extra walk see? Keep a no-pair filling of the exact four margins."""
from collections import Counter
import json
import numpy as np
from spectrum import HERE, J
from blind import blocks, sets, raw_edges, decisions, PLAN
from fiber import ring
from pool import fill_cycle


def audit():
    book = set(map(tuple,json.loads((HERE/'spectrum.json').read_text())['values']))
    totals = {}
    plan = json.loads(PLAN.read_text())
    for n in plan['n']:
        U,V,B,p = sets(n)
        F = np.zeros((n//32,3),dtype=np.int64)
        for i,col in enumerate((U,V,B)):
            F[np.array(col)-n//4,i]=1
        for mode in plan['plans']:
            sites = blocks(U,mode)
            fields = F[sites-n//4]
            masks,sig,diag = decisions(fields,book)
            Z = J @ raw_edges(fields) @ J.T
            summary = totals.setdefault(mode,dict(counts=Counter(),first=None))
            tally = summary['counts']
            tally['blocks'] += len(sites)
            for k,mask in masks.items():
                tally[k] += int(mask.sum())
            for j in np.flatnonzero(~masks['edge']):
                edges = Z[j].reshape(4,9).tolist()
                words = fill_cycle(edges)
                if words is None:
                    tally['no_lift_after_edge'] += 1
                    continue
                assert not masks['spectral'][j]
                if masks['walk'][j]:
                    tally['lift_but_walk'] += 1
                    if summary['first'] is None:
                        rows = sites[j].tolist()
                        assert ring.inverse(ring.raw_tables(n,rows))==edges
                        summary['first'] = dict(N=n,block=int(j),rows=rows,edges=edges,
                                                lift=words,signature=sig[j].tolist(),
                                                diagonal=diag[j].tolist())
    return totals


if __name__=='__main__':
    print(json.dumps(audit(),separators=(',',':')))
