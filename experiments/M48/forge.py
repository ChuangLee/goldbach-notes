"""Optional synthesis. Supply a new output path. Requires NumPy and SciPy."""
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix, csr_matrix, hstack, vstack

from clockbag import P, old, run, swap


def solve(cost, cap, constraints, seconds, gap=0):
    result = milp(cost, integrality=1, bounds=Bounds(0, cap), constraints=constraints,
                  options={'time_limit': seconds, 'mip_rel_gap': gap})
    if result.x is None:
        raise RuntimeError(result.message)
    return np.rint(result.x).astype(int)


def forge():
    ms, rows, _, score, _ = old.sample()
    n, s = len(ms), np.array(score)
    i, j = zip(*((tag, col) for col, tags in enumerate(rows) for tag in tags))
    margins = coo_matrix((np.ones(len(i)), (i, j))).tocsr()
    divisors = margins[sorted({i for tags in rows for i in tags[:-2]})]
    least = old.sieve(old.N)
    packets = np.array([packet[:5] for _, packet, _ in
                        old.fiber(old.N, least, old.book(old.N, least), old.RULE)]).T

    def group(labels):
        return coo_matrix((np.ones(n), (labels, np.arange(n))), shape=(P, n)).tocsr()

    g = group(np.array(ms) % P)
    twisted = hstack([group([swap(m) for m in ms]), -g], format='csr')
    twisted = twisted[twisted.getnnz(axis=1) > 0]
    # A and B choose common margins. Pin divisor counts and five pulses to unit.
    mat = vstack([hstack([margins, -margins]), twisted,
                  csr_matrix(np.hstack([packets, packets*0])),
                  hstack([divisors, divisors*0])], format='csr')
    h = np.r_[np.zeros(margins.shape[0]+twisted.shape[0]), packets.sum(axis=1),
              np.asarray(divisors.sum(axis=1)).flatten()]
    # Seek a large simultaneous lower bound on score(A) and -score(B).
    both = hstack([mat, csr_matrix((len(h), 1))])
    signs = csr_matrix(np.array([np.r_[s, s*0, -1], np.r_[s*0, -s, -1]]))
    ab = solve(np.r_[np.zeros(2*n), -1], np.r_[np.full(2*n, 2), n],
               [LinearConstraint(both, h, h), LinearConstraint(signs, 0, np.inf)], 65, gap=0.005)[:-1]
    # C keeps even the labelled residue totals of A.
    fixed = vstack([margins, g], format='csc')
    target = fixed @ ab[:n]
    c = solve(s, 2, LinearConstraint(fixed, target, target), 20)
    return np.r_[ab, c].astype('uint8').tobytes()


if __name__ == '__main__':
    path = Path(sys.argv[1])
    with path.open('xb') as f:
        f.write(forge())
    print(run(path))
