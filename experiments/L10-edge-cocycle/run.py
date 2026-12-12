"""L10: the truncation defect as a cocycle; edge decomposition on a finite cyclic group.
Run: python3 -B experiments/L10-edge-cocycle/run.py
"""
import numpy as np
rng = np.random.default_rng(10)

# ---------- A. cocycle identity for omega(a,b)=Phi(ab)-Phi(a)Phi(b), Phi(a)=pap, p any idempotent
def testA(n=7, trials=200):
    worst = 0.0
    for _ in range(trials):
        s = rng.standard_normal((n, n)); k = rng.integers(1, n)
        d = np.diag([1.0]*k + [0.0]*(n-k)); p = s @ d @ np.linalg.inv(s)   # oblique idempotent
        q = np.eye(n) - p
        a, b, c = (rng.standard_normal((n, n)) for _ in range(3))
        Phi = lambda x: p @ x @ p
        om = lambda x, y: Phi(x @ y) - Phi(x) @ Phi(y)
        e1 = np.abs(om(a, b) - p @ a @ q @ b @ p).max()
        com = lambda x: p @ x - x @ p
        e2 = np.abs(om(a, b) + p @ com(a) @ com(b) @ p).max()
        e3 = np.abs(Phi(a) @ om(b, c) - om(a @ b, c) + om(a, b @ c) - om(a, b) @ Phi(c)).max()
        # finite dim: antisymmetrised trace is a coboundary  tr(om(a,b)-om(b,a)) = tr(p[a,b])
        e4 = abs(np.trace(om(a, b) - om(b, a)) - np.trace(p @ (a @ b - b @ a)))
        scale = np.linalg.norm(p, 2)**3 * np.linalg.norm(a, 2) * np.linalg.norm(b, 2) * np.linalg.norm(c, 2)
        worst = max(worst, max(e1, e2, e3, e4) / scale)
    return worst

# ---------- B. edge decomposition on Z/M, window I=[0,n)
def circ(coef, M):
    """coef: dict h -> value; matrix A[x,y]=a(x-y mod M)"""
    A = np.zeros((M, M), dtype=complex)
    idx = np.arange(M)
    for h, v in coef.items():
        A[idx, (idx - h) % M] += v
    return A

def edges(A, B, M, n):
    p = np.zeros(M); p[:n] = 1; P = np.diag(p); Q = np.eye(M) - P
    X = P @ A @ Q @ B @ P; Y = P @ B @ Q @ A @ P
    dx, dy = np.diag(X), np.diag(Y)
    L = slice(0, n // 2); R = slice(n // 2, n)
    return (dx[L].sum(), dx[R].sum(), dy[L].sum(), dy[R].sum())

def testB(M=64, n=30, r=6, trials=50):
    worst = 0.0
    for _ in range(trials):
        a = {h: complex(rng.standard_normal(), rng.standard_normal()) for h in range(-r, r+1)}
        b = {h: complex(rng.standard_normal(), rng.standard_normal()) for h in range(-r, r+1)}
        xL, xR, yL, yR = edges(circ(a, M), circ(b, M), M, n)
        pos = sum(h * a[h] * b[-h] for h in range(1, r+1))          # sum_{h>0} h a_h b_{-h}
        neg = sum(-h * a[h] * b[-h] for h in range(-r, 0))          # sum_{h<0}|h| a_h b_{-h}
        ind = sum(h * a[h] * b[-h] for h in range(-r, r+1))         # antisymmetric: index cocycle
        sz = sum(abs(h) * a[h] * b[-h] for h in range(-r, r+1))     # symmetric: Szego form
        errs = [abs(xL - pos), abs(xR - neg), abs((xL - yL) - ind), abs((xR - yR) + ind),
                abs((xL + yL) - sz), abs((xR + yR) - sz), abs((xL + xR) - sz)]
        worst = max(worst, max(errs))
    return worst

def testB_winding(M=512, n=256):
    # u(z) = z^2 (z-0.3)/(1-0.3 z) * (z-0.5i)/(1+0.5i z): unimodular on |z|=1, winding 4
    z = np.exp(2j * np.pi * np.arange(M) / M)
    u = z**2 * (z - 0.3) / (1 - 0.3 * z) * (z - 0.5j) / (1 + 0.5j * z)
    uh = np.fft.fft(u) / M            # uh[k] = coefficient of z^k (k mod M)
    vh = np.fft.fft(1 / u) / M
    idx = np.arange(M)
    A = uh[(idx[:, None] - idx[None, :]) % M]
    B = vh[(idx[:, None] - idx[None, :]) % M]
    xL, xR, yL, yR = edges(A, B, M, n)
    return (xL - yL), (xR - yR)

# ---------- C. strong Szego constant = exp(edge cocycle on the Wiener-Hopf factors)
def testC(M=256, r=4):
    out = []
    s = {h: 0.25 * complex(rng.standard_normal(), rng.standard_normal()) for h in range(-r, r+1)}
    sp = {h: v for h, v in s.items() if h > 0}; sm = {h: v for h, v in s.items() if h < 0}
    z = np.exp(2j * np.pi * np.arange(M) / M)
    sv = sum(v * z**h for h, v in s.items())
    ah = np.fft.fft(np.exp(sv)) / M
    pred = sum(h * s[h] * s[-h] for h in range(1, r+1))
    for n in (8, 16, 32, 64):
        i = np.arange(n)
        T = ah[(i[:, None] - i[None, :]) % M]
        sign, logdet = np.linalg.slogdet(T)
        val = np.log(sign) + logdet - n * s[0]
        # edge cocycle measured on the finite window, left edge only, for (s_+, s_-)
        xL, xR, yL, yR = edges(circ(sp, M), circ(sm, M), M, n)
        out.append((n, val, xL - yL, pred))
    return out

# ---------- D. law 2 at the level of kernels: ker(pap) ~ ker(q a^{-1} q) via x -> a x
def testD(n=9, trials=200):
    bad = 0
    for _ in range(trials):
        k = int(rng.integers(2, n - 1)); rk = int(rng.integers(0, k))
        a = rng.integers(-3, 4, (n, n)).astype(float)
        u = rng.integers(-2, 3, (k, rk)).astype(float); v = rng.integers(-2, 3, (rk, k)).astype(float)
        a[:k, :k] = u @ v                      # force rank(pap) <= rk
        if abs(np.linalg.det(a)) < 1e-9: continue
        ai = np.linalg.inv(a)
        nul1 = k - np.linalg.matrix_rank(a[:k, :k], tol=1e-8)
        nul2 = (n - k) - np.linalg.matrix_rank(ai[k:, k:], tol=1e-8)
        # explicit map: basis of ker(pap) pushed by a lands in q-space and in ker(q a^{-1} q)
        _, sv, vt = np.linalg.svd(a[:k, :k]); ker = vt[np.sum(sv > 1e-8):].T
        x = np.zeros((n, ker.shape[1])); x[:k] = ker; y = a @ x
        ok = np.abs(y[:k]).max(initial=0) < 1e-8 and np.abs(ai[k:, k:] @ y[k:]).max(initial=0) < 1e-8
        bad += (nul1 != nul2) or (not ok)
    return bad

if __name__ == "__main__":
    print("A  max relative error, cocycle identities (200 random oblique idempotents):", testA())
    print("B  max error, edge decomposition on Z/64, window 30, band 6 (50 trials):", testB())
    l, r_ = testB_winding()
    print("B' winding-4 unimodular symbol on Z/512, window 256: left edge", np.round(l, 10), " right edge", np.round(r_, 10))
    for n, val, edge, pred in testC():
        print(f"C  n={n:3d}  log(D_n/G^n)={val:.10f}  left-edge cocycle(s+,s-)={edge:.10f}  sum k s_k s_-k={pred:.10f}")
    print("D  failures of ker(pap)->ker(q a^-1 q), x->ax (200 trials):", testD())
