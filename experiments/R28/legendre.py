"""py: families for x/rev/judge.py. Candidate from the RH exposition (reciprocity with an averaged auxiliary modulus):
readings (y/q) and (x/q)(y/q) for auxiliary primes q <= N^t, plus the squarefree-kernel sign."""
import numpy as np
def _leg(a, q):
    r = np.array([pow(int(v) % q, (q-1)//2, q) for v in a]); return np.where(r == q-1, -1.0, r.astype(float))
def _primes(R, t):
    D = int(R.N**t); return [q for q in range(17, D+1) if R.spf[q] == q and R.N % q]
def one(R, t=0.5):
    return [(f'y/{q}', _leg(R.y, q)) for q in _primes(R, t)]+[(f'x/{q}', _leg(R.x, q)) for q in _primes(R, t)]
def both(R, t=0.5):
    return one(R, t)+[(f'xy/{q}', _leg(R.x, q)*_leg(R.y, q)) for q in _primes(R, t)]
