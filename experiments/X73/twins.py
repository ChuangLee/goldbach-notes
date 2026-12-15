"""Enumerate count vectors of two replica channels. No Monte Carlo estimates."""
from itertools import product
from math import comb, log, exp, expm1, log1p
from fractions import Fraction
import json
import numpy as np


def weak_compositions(total, d):
    if d == 1:
        yield (total,), 1
        return
    for x in range(total + 1):
        for tail, value in weak_compositions(total - x, d - 1):
            yield (x,) + tail, value * comb(total, x)


def phi(x):
    return np.clip(x-1, 0, 1)


def entropy_information(P):
    # Rows are equally likely hidden words. Columns are histograms.
    q = P.mean(0)
    good = q > 0
    L = P[:,good] / q[None,good]
    return float(np.sum(q[good]*np.mean(L*np.log(np.maximum(L, 1.e-300)),axis=0)))


def check(seed, s, m, steps, theta, grid):
    rng = np.random.default_rng(seed)
    xi = np.array(list(product((-1,1), repeat=s)))
    states = np.array([[1-a,a,1-b,b] for a,b in product(grid,repeat=2)],float)
    states *= np.array([.375,.375,.625,.625]) if seed%2 else .5
    W = rng.integers(0,5,size=(s,m,4))/4.
    if seed%2:
        W[:,0,0]=W[:,0,1]=0.
    mins = np.min(np.einsum("iad,nd->nia",W,states),axis=2)
    sel = np.argmax(xi @ mins.T,axis=1)
    law, M = states[sel].copy(), mins[sel]
    population = np.mean((M*xi).sum(1))
    prior = np.ones(len(sel))/len(sel)
    K, tests = [], []
    risktotal = np.zeros_like(M)
    observed, cross, size, pred, mid, cost = [0.] * 6
    for j in range(steps+2):
        h=1<<j
        counts, coef = zip(*weak_compositions(h,4))
        counts, coef = np.array(counts),np.array(coef,dtype=float)
        P = np.ones((len(states),len(coef)))
        for z in range(4):
            P *= states[:,z,None]**counts[None,:,z]
        P = (P*coef)[sel]
        assert np.max(abs(P.sum(1)-1)) < 1.e-10
        K.append(entropy_information(P))
        if j>steps:
            break
        marginal = prior @ P
        ok = marginal>0
        P, marginal, counts = P[:,ok], marginal[ok], counts[ok]
        mu = P.T * prior[None,:] / marginal[:,None]
        U = mu@xi
        V = mu@(P@U)
        R = phi((counts@W.reshape(-1,4).T).reshape(len(marginal),s,m).min(2)/theta)
        r = phi(h*M/theta)
        risktotal += r/h
        # Expectation of |R-r| under the joint law, not product of marginals.
        bias = 0.
        for a in range(s):
            bias += prior@((P*abs(R[None,:,a]-r[:,None,a])).sum(1))
        first = np.dot(marginal,(U*R).sum(axis=1))
        twin = np.dot(marginal,(V*R).sum(axis=1))
        assert abs(first - prior@((xi*(P@R)).sum(axis=1)))<1.e-10
        assert abs(twin - prior@(((P@U)*(P@R)).sum(axis=1)))<1.e-10
        assert abs(first-twin)<=2*bias+1.e-10
        v2 = float(marginal@np.sum(V**2,axis=1))
        tests.append([h,len(marginal),v2,float(bias),float(first),float(twin)])
        observed += first/h
        cross += twin/h
        pred += v2/h
        size += (marginal@(R*R).sum(1))/h
        mid += bias/h
        cost += float((prior@(xi*r).sum(1)))/h
    partial = 0.
    for j,row in enumerate(tests):
        I=2*K[j]-K[j+1]
        assert row[2] <= 2*I + 1.e-9
        partial += I / row[0]
        row.insert(2,I)
    assert abs(partial-2*(K[0]-K[-1]/(2<<steps))) < 1.e-9
    assert K[0] <= log(2)+1.e-9
    assert abs(cross) <= (size*pred)**.5+1.e-9
    assert abs(observed-cost) <= mid+1.e-9
    assert abs(risktotal - np.maximum(M/theta-1/(1<<steps),0)).max()<1.e-10
    return {"input":[seed,s,m,theta,grid], "distinct_states":len(set(map(int,sel))),
        "S":float(prior@M.sum(1)), "signed_sum":float(population),
        "I1":K[0],"sum_I_over_h":float(partial),"2logB":2*log(2),
        "same_twin_Cauchy":[float(observed),float(cross),float((size*pred)**.5)],
        "dyadic_truncated_true_and_observation_bound":[cost,float(mid)],
        "h_histograms_Ireplica_predictor2_L1_same_twin": tests}


def leakage(bits):
    # The column address is uniform i, its answer the hidden sign xi_i.
    same, paired, cost = 0., 0., 0.
    for j in range(60):
        h = 1<<j
        p=-expm1(h*log1p(-1./bits))
        same += bits*p/h
        paired += bits*(p**3)/h
        cost += bits*(p**2)*log(2.)/h
    assert abs(cost-2*log(2.))<=1.e-9
    assert paired <=2*cost
    return [bits,same,paired,cost]


def exact_splice():
    # The minimum sees all actions. Omitting one changes its value.
    for b in range(1,29):
        for a in range(b+1):
            v = Fraction(a,b)
            for theta in [1,2,5]:
                size = sum(max(0,min(1,(2**j)*v/theta-1))/Fraction(2**j) for j in range(12))
                assert size == max(0,v/theta-Fraction(1,2**11))
    return 12*3*sum(b+1 for b in range(1,29))


def clean(x):
    if isinstance(x,list):
        return [clean(v) for v in x]
    if isinstance(x,dict):
        return {k:clean(v) for k,v in x.items()}
    if isinstance(x,float):
        return round(x,8)
    return x


if __name__=="__main__":
    print(json.dumps(clean(dict(original=check(7308,6,3,4,2,[0.,.25,.5,.75,1.]),
            transfer=check(7431,5,5,4,3,[.0625,.5,.75,.9375]),
            exact_dyadic_terms=exact_splice(), removed_independence_s_same_twin_I=[
               leakage(1<<b) for b in [4,8,12,16,20,24]])),sort_keys=True,indent=2))
