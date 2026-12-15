"""C0-C9 finite checks. Tested on Python 3.9 / NumPy 2.0.2; no optional packages."""
import itertools
import json
import math
import numpy as np


def rounded(t):
    return round(float(t), 8) + 0.0


def exponent(m):
    return max(2, 2 * math.log(2 * m))


def holder(v, arg, h):
    """All vectors are in whitened coordinates. h and arg have a query dimension."""
    s, m, _ = v.shape
    sigma = (v ** 2).sum(-1)
    D = sigma.sum() / s
    sel = sigma[np.arange(s)[None, :], arg]
    beta = np.maximum(sel.mean(1), D / m ** 2)
    inner = (h @ v.reshape(s * m, -1).T).reshape(-1, s, m)
    chosen = np.take_along_axis(inner, arg[:, :, None], axis=2)[:, :, 0]
    lhs = np.sqrt((chosen ** 2).mean(1))
    p = exponent(m)
    if D == 0:
        assert not np.any(lhs)
        return beta, lhs, lhs
    scaled = np.abs(inner) / np.sqrt(np.where(sigma > 0, sigma, 1))[None, :, :]
    seminorm = ((scaled ** p * sigma[None, :, :]).sum((1, 2)) / (s * D)) ** (1 / p)
    rhs = beta ** (0.5 - 1 / p) * D ** (1 / p) * seminorm
    assert np.all(lhs <= rhs + 1e-10)
    return beta, lhs, rhs


def counterexample():
    m, tau = 8, 0.25
    v = np.zeros((1, m, 2))
    v[0, 0, 0] = 1
    v[0, 1, 1] = tau
    h = np.array([[0.0, 1.0]])
    c = np.zeros(m)
    c[1] = 2
    winner = np.argmax(c[None, :] + v[0] @ h[0], axis=1)[None, :]
    assert winner[0, 0] == 1
    beta, lhs, rhs = holder(v, winner, h)
    gamma = np.max(np.sum(v ** 2, axis=-1))
    old_seminorm = np.max(np.abs(v[0] @ h[0])) / math.sqrt(gamma)
    p = exponent(m)
    old = beta[0] ** (0.5 - 1 / p) * gamma ** (1 / p) * old_seminorm
    assert old < lhs[0] and abs(lhs[0]-rhs[0]) < 1e-14
    # Restricting winners to a single terminal action is essential.
    gram = np.eye(m)
    assert gram.max(1).sum() == m and gram.sum(1).max() == 1
    # Increasing m, take tau=2/m to guarantee that old/LHS goes to zero.
    ratios = []
    for a in (8, 64, 4096, 2 ** 22):
        r = (2 / a) ** (1 - 2 / exponent(a))
        assert 4 / a ** 2 >= (1 + 4 / a ** 2) / a ** 2
        ratios.append([a, rounded(r)])
    return {
        "lhs":rounded(lhs[0]), "old_rhs":rounded(old), "corrected_rhs":rounded(rhs[0]),
        "old_over_lhs_as_m_grows":ratios, "winner_fixed":1, "winner_free":m,
    }


def run(seed, s, m, y, B, transfer):
    rng = np.random.default_rng(seed)
    L = int(math.ceil(math.log2(2 * m * B)))
    M = 1 << s
    # Unequal column leverage, dense column probabilities for the transfer case.
    nu = (rng.lognormal(size=y) if transfer else np.ones(y))
    nu /= nu.sum()
    weights = np.repeat(np.sqrt(nu), B)
    scale = np.where(np.arange(y) % 3 == 0, .15, 1.)
    W = rng.choice([-1., 1.], size=(s, m, y, B)) * scale[None, None, :, None]
    if transfer:
        W *= rng.uniform(.45, 1., size=W.shape)
    matrix = W.reshape(s * m, -1) * weights[None, :] / math.sqrt(s)
    U, sv, V = np.linalg.svd(matrix, full_matrices=False)
    rank = int(np.sum(sv > 1e-10))
    assert np.allclose((U * sv) @ V, matrix)
    def cut(t):
        return min(rank, (1 << t) - 1)
    # Restrict (C0) to a random finite dictionary of column strategies.
    labels = rng.integers(0, B, (M, y))
    F = np.eye(B)[labels]
    if transfer:
        F = .91 * F + .09 * rng.dirichlet(np.ones(B), size=(M,y))
    c = rng.uniform(-.04,.04,size=(s,m))
    output = (F.reshape(M,-1)*weights) @ matrix.T * math.sqrt(s)
    output = output.reshape(M,s,m) + c
    Z = output.max(-1)
    signs = np.asarray(list(itertools.product((-1.,1.), repeat=s)))
    scores = signs @ Z.T
    winner = scores.argmax(1)
    rad = np.mean(scores[np.arange(M),winner])
    ids, counts = np.unique(winner, return_counts=True)
    prob = counts / M
    F = F[ids]
    arg = output[ids].argmax(2)
    # Nested filtration revealing bits of strategy address (not the optimizing sign).
    T = len(ids)
    assert T > 4
    groups = []
    means = []
    for t in range(s+1):
        nodes = []
        p = np.empty_like(F)
        addresses = ids >> (s - t)
        for a in np.unique(addresses):
            I = np.flatnonzero(addresses == a)
            w = prob[I]/prob[I].sum()
            p[I] = np.tensordot(w,F[I],axes=1)
            nodes.append(I)
        groups.append(nodes)
        means.append(p)
    assert np.allclose(means[-1], F)
    def entropy(p):
        return -(p * np.log(np.where(p>0,p,1))).sum(-1) @ nu
    entropies = np.array([prob @ entropy(p) for p in means])
    assert np.all(np.diff(entropies) <= 1e-12)
    def projection(p, a, b):
        w = .5 * (p + 1/B)
        z = W.reshape(s*m,-1) * (weights * np.sqrt(w.ravel()))[None,:]
        # V carries the factor sqrt(nu). The same subspace in w-Hilbert
        # coordinates is the span of sqrt(w)*V.
        basis = np.linalg.qr(V[:cut(b)].T * np.sqrt(w.ravel())[:,None],mode="reduced")[0]
        v = z @ basis
        R = (z ** 2).sum(1) - (v[:, :cut(a)] ** 2).sum(1)
        return R, v[:, cut(a):]
    residual = []
    for t in range(s+1):
        arr = np.zeros((T,s*m))
        for I in groups[t]:
            arr[I] = projection(means[t][I[0]],t,t)[0]
        assert arr.min() > -1e-10 and arr.max() <= 1+1e-10
        residual.append(arr)
    kl_sum = beta_sum = omega_sum = eps_sum = jensen_lhs = t_sq = 0.
    heavy_mass = light_mass = 0.
    min_gap = 1.
    max_holder = 0.
    ratios = []
    groupsigma = np.zeros((2*L,T,s*m))
    budget = np.zeros((2*L,T,s*m))
    actual = np.zeros((T,s*m))
    allwinners = np.zeros((T,s))
    small_ratio_max = 0.
    max_tail = 0.
    for n in range(s+L+1):
        a, b = max(n-L,0), min(s,n+L)
        p, q = means[a], means[b]
        assert not np.any((q>0)&(p==0))
        delta = q-p
        positive = q>0
        kl = (q * np.log(np.where(positive,q,1) / np.where(positive,p,1))).sum(-1) @ nu
        assert abs(prob @ kl - entropies[a] + entropies[b]) < 1e-10
        kl_sum += prob @ kl
        big = np.where(q>2*p,delta,0.)
        small = delta - big
        t2 = (small**2 / ((p+1/B)/2)).sum(-1) @ nu
        eps = big.sum(-1) @ nu
        assert np.all(t2 + eps <= 8*kl + 1e-10)
        assert np.max(t2) <= 2+1e-10 and np.max(eps) <= 1 + 1e-10
        assert np.all((big**2).sum(-1) @ nu <= eps + 1e-10)
        small_ratio_max = max(small_ratio_max,np.max((t2+eps)/np.maximum(kl,1e-9)))
        t_sq += prob @ t2
        left = U[:,cut(a):cut(b)]
        atom = W.reshape(s*m,-1)/math.sqrt(s)
        omega = ((left.T @ atom)**2).sum(0).reshape(y,B).max(-1)
        Omega = omega @ nu
        omega_sum += Omega
        heavy = omega >= 1.
        heavy_mass += prob @ (big.sum(-1) @ (nu * heavy))
        light_mass += prob @ (big.sum(-1) @ (nu * ~heavy))
        rounded_eps = 2.**np.ceil(np.log2(np.maximum(eps,2.**(-n))))
        ell = np.log(2 + 2*B*Omega/rounded_eps)
        assert np.all(rounded_eps >= eps-1e-13)
        eps_sum += prob @ rounded_eps
        jensen_lhs += prob @ (rounded_eps * np.sqrt(ell * math.log(2*m)))
        if heavy.any():
            ratio = 2*B*nu[heavy].sum() * big[:,heavy,:].max(axis=(1,2)) / rounded_eps
            assert np.all(ratio <= np.exp(ell) + 1e-10)
        total_beta = 0.
        for I in groups[a]:
            pi = prob[I] / prob[I].sum()
            R,v = projection(p[I[0]],a,b)
            sigma = (v ** 2).sum(1)
            drop = R - pi @ residual[b][I]
            assert np.all(drop >= sigma - 1e-10)
            min_gap = min(min_gap,(drop-sigma).min())
            actual[I] += sigma
            allwinners[I] += sigma.reshape(s,m).max(1)
            if n >= L:
                groupsigma[a%(2*L),I] += sigma
                budget[a%(2*L),I] += drop
            if not v.shape[1]:
                continue
            h = rng.normal(size=(len(I),v.shape[1]))
            beta,lhs,rhs = holder(v.reshape(s,m,-1),arg[I],h)
            max_holder = max(max_holder,np.max(lhs/np.maximum(rhs,1e-14)))
            total_beta += prob[I] @ beta
            # Check the weighted head-tail change of coordinates to H.
            w = (p[I[0]] + 1/B)/2
            g = small[I[0]] / w
            u = (g * np.sqrt(w)).ravel()*weights
            basis = np.linalg.qr(V[:cut(b)].T * np.sqrt(w.ravel())[:,None],mode="reduced")[0]
            residual_w = u - basis@(basis.T@u)
            tail = residual_w * np.sqrt(w.ravel())
            assert np.linalg.norm(tail) <= np.linalg.norm(u) + 1e-10
            if cut(b):
                max_tail=max(max_tail,np.linalg.norm(V[:cut(b)]@tail))
        beta_sum += total_beta
        if n in (0,L,s):
            ratios.append([n,rounded(prob@kl),rounded(prob@eps),rounded(total_beta),rounded(Omega)])
    assert kl_sum <= 2*L*math.log(B) + 1e-10
    assert omega_sum <= 2*L*m*B + 1e-10
    assert np.all(np.tensordot(prob,np.exp(budget/2),axes=(0,1))<=2+1e-10)
    assert np.all(groupsigma<=budget+1e-10)
    assert heavy_mass > 0 and light_mass > 0
    fixed = prob @ actual.reshape(T,s,m).max(2).mean(1)
    free = prob @ allwinners.mean(1)
    assert fixed<= free + 1e-10
    assert beta_sum <= fixed * (1+1/m) + 1e-10
    assert max_tail < 1e-10
    jensen_rhs=eps_sum*math.sqrt(math.log(2*m)*math.log(2+2*B*omega_sum/eps_sum))
    assert jensen_lhs<=jensen_rhs+1e-10
    return {
        "input":[seed,s,m,y,B], "L":L,"rank":rank, "optimized_leaves":T, "signs":M,
        "nonuniform":transfer, "rad_over_sqrt_s":rounded(rad/math.sqrt(s)),
        "total_KL":rounded(kl_sum), "KL_cap":rounded(2*L*math.log(B)),
        "sum_t_squared":rounded(t_sq), "sum_heavy_mass":rounded(heavy_mass),
        "sum_light_mass":rounded(light_mass),"max_C4_ratio":rounded(small_ratio_max),
        "min_predictable_drop_minus_energy":rounded(min_gap),
        "sum_beta":rounded(beta_sum), "fixed_winner_budget":rounded(fixed),
        "free_winner_budget":rounded(free), "max_holder_lhs_over_rhs":rounded(max_holder),
        "tail_residual_max":rounded(max_tail), "sum_Omega":rounded(omega_sum),
        "Omega_cap":2*L*m*B,"Jensen":[rounded(jensen_lhs),rounded(jensen_rhs)],
        "samples_n_KL_eps_beta_Omega":ratios,
    }


if __name__=="__main__":
    print(json.dumps({
        "removed_condition":counterexample(),
        "original":run(731019,10,4,29,2,False),
        "transfer":run(731448,9,5,22,3,True),
    },sort_keys=True,indent=2))
