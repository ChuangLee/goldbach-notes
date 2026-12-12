"""Restore M15's key after the machine has chosen its two states."""
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'M15'))
from grow import encode, make

for N in (4096, 16384):
    P, *_ = encode(N, make())
    machine = json.loads((HERE / ('fork%d.json' % len(P))).read_text())
    v = np.array(machine['axes'][1])
    layers = [np.unique(P[v == j] % 6).tolist() for j in np.unique(v)]
    for world in machine['worlds']:
        pairs = P[world['pairs']]
        labels, counts = np.unique(pairs.sum(1), return_counts=True)
        target = int(labels[0])
        missing = [int(p) for p in P if 2*p <= target and target-p in P and p not in pairs]
        print(dict(n=len(P), residues=layers, t=world['t'],
                   join=P[world['join']].sum(1).tolist(), labels=labels.tolist(),
                   counts=counts.tolist(), missing_first=missing))
