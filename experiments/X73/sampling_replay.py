"""Exhaustive small induced-sample and paired orientation tests for APPLICATIONS.md."""
import itertools
import json
import math
import numpy as np


def pack(x):
    if np.ndim(x)==0:
        return round(float(x),8)+0.
    return [pack(v) for v in x]


def enumerate_csp(seed,N,k,m,d,q):
    rng = np.random.default_rng(seed)
    labels = np.array(list(itertools.product(range(m), repeat=N)))
    edges = np.array(list(itertools.permutations(range(N),k)))
    tuples = labels[:,edges]
    index = tuples @ (m**np.arange(k))
    table = rng.choice([-1,0,1],size=(len(edges), m**k,d))
    losses = (rng.random((len(edges),m**k)) < .43).astype(int)
    # All coordinates share one actual assignment.
    profiles = table[np.arange(len(edges))[None,:],index,:]
    scores = losses[np.arange(len(edges))[None,:],index]
    allvals = np.unique(profiles.sum(1),axis=0)/N**k
    opt = np.min(scores.sum(1))/N**k
    assert opt > 0
    pure = labels[0]
    # Force one satisfying solution to test completeness on every sample.
    planted = losses.copy()
    planted[np.arange(len(edges)),index[0]] = 0
    planted_scores = planted[np.arange(len(edges))[None,:],index]
    assert np.all(pure == 0) and np.min(planted_scores.sum(1))==0
    records=[]
    for S in itertools.combinations(range(N),q):
        inside = np.isin(edges,S).all(1)
        assert inside.sum() == math.perm(q,k)
        subvals = np.unique(profiles[:,inside,:].sum(1),axis=0)/q**k
        sample_opt=np.min(scores[:,inside].sum(1))/q**k
        assert np.min(planted_scores[:,inside].sum(1))==0
        D = np.max(np.abs(allvals[:,None,:]-subvals[None,:,:]),axis=2)
        forward = D.min(1).max()
        reverse = D.min(0).max()
        H = max(forward,reverse)
        coordinate_gap=np.abs(allvals.max(0)-subvals.max(0)).max()
        assert H + 1e-12 >= coordinate_gap
        records.append([forward,reverse,H,coordinate_gap,sample_opt,
                        max(0,opt-math.e*sample_opt),int(sample_opt==0)])
    mean=np.mean(records,axis=0)
    assert opt*mean[6]<=mean[5]+1e-12
    # Check ghost-pair weight for all intersection sizes.
    for r in range(1,min(q,N-q)+1):
        t=(r+k-1)//k
        assert r/t<=k and (1+t/q)**(k-1)<=math.exp(2)
        assert r/math.sqrt(t)<=math.sqrt(k*r)+1e-12
    return {
        "seed_N_k_m_d_q":[seed,N,k,m,d,q],
        "subsets":len(records),"assignments":len(labels),"ordered_edges":len(edges),
        "full_profiles":len(allvals),"full_min_loss":pack(opt),
        "mean_directed_full_to_sample":pack(mean[0]),
        "mean_directed_sample_to_full":pack(mean[1]), "mean_hausdorff":pack(mean[2]),
        "mean_max_coordinate_opt_gap":pack(mean[3]),
        "sample_min_loss_mean":pack(mean[4]),"relative_positive_part_mean":pack(mean[5]),
        "sample_satisfiable_fraction":pack(mean[6]),"planted_accepted":len(records),
    }


def paired(seed,s,m,y,B,h,alpha):
    rng=np.random.default_rng(seed)
    # Eval M_f on all pure column strategies. Loss table entries are Bernoulli,
    # so rounding for h iid columns can be checked by direct multisets.
    strategies = np.array(list(itertools.product(range(B),repeat=y)))
    W = rng.integers(0,2,size=(y,B,2*s,m))
    costs = W[np.arange(y)[None,:],strategies,:,:]
    M = costs.mean(1).min(2)
    t = .5
    low = M > (1-alpha)*t
    high = M > (1+alpha)*t
    orientations = np.array(list(itertools.product((0,1),repeat=s)))
    ids = np.arange(0,2*s,2)[None,:]+orientations
    other = ids ^ 1
    def gap(U,V,c):
        return (U[:,ids].mean(2) - c*V[:,other].mean(2))
    c = (1+alpha)**2/(1-alpha)
    assert c<=1+5*alpha
    paired_sup = np.mean(np.maximum(gap(M,M,c).max(0),0.))
    # Threshold inequality integrated exactly, with breakpoints of both layers.
    breaks = sorted({0.,1.}.union(float(z) for b in (-1,1)
                    for z in (M/(1+b*alpha)).ravel() if 0<z<1))
    integral=0.
    for a,b in zip(breaks,breaks[1:]):
        tmid=(a+b)/2
        A = M>(1+alpha)*tmid
        C = M>(1-alpha)*tmid
        integral += (b-a)*np.mean(np.maximum(gap(A,C,1+alpha).max(0),0.))
    assert paired_sup <= (1+alpha)*integral + 1e-12
    thresh_target = np.mean(np.maximum(gap(high,low,1+alpha).max(0),0.))
    prob_ok=np.zeros(len(strategies))
    # Exact law of the rounded scores over all h-column multisets. These h
    # are deliberately small to make full enumeration possible.
    total=0.
    for I in itertools.combinations_with_replacement(range(y),h):
        counts=np.bincount(I,minlength=y)
        p=math.factorial(h)/y**h
        for a in counts:
            p/=math.factorial(int(a))
        empirical=(costs*counts[None,:,None,None]).sum(1).min(2)>h*t
        ok=np.all((~high|empirical)&(~empirical|low),axis=1)
        prob_ok+=ok*p
        total+=p
    assert abs(total-1)<1e-10
    assert prob_ok.min()>=.5
    # All binary tests on 2s endpoints, not just those realized by any column code.
    tests=np.array(list(itertools.product((0,1),repeat=2*s)))
    mgf=np.mean(np.exp((alpha/4)*s*gap(tests,tests,1+alpha)),axis=1)
    assert np.max(mgf)<=1+1e-12
    nonzero=np.any(tests,1)
    assert np.max(mgf[nonzero])<1
    return {
        "seed_s_m_y_B_h_alpha":[seed,s,m,y,B,h,alpha],
        "orientations":len(orientations),"strategies":len(strategies),
        "threshold_rounding_min_probability":pack(prob_ok.min()),
        "uniform_mgf_max_nonzero":pack(mgf[nonzero].max()),
        "threshold_positive_part":pack(thresh_target),
        "positive_part_and_integral_bound":pack([paired_sup,(1+alpha)*integral]),
    }


def counterexample():
    # Joint profile of two objectives rewarding only 00 and only 11.
    N=6
    vals=np.array([[a*(a-1),(N-a)*(N-a-1)] for a in range(N+1)])/N**2
    fake=vals.max(0)
    gap=np.max(np.abs(vals-fake[None,:]),axis=1).min()
    assert np.allclose(fake,[5/6,5/6]) and abs(gap-2/3)<1e-12
    return {"independent_maxima":pack(fake),"distance_to_common_profile":pack(gap)}


if __name__=="__main__":
    print(json.dumps({
        "original":enumerate_csp(71234,6,2,2,3,3),
        "transfer":enumerate_csp(73981,7,3,2,2,4),
        "removed_shared_assignment":counterexample(),
        "paired":paired(70088,5,3,3,2,55,.25),
        "paired_transfer":paired(73235,4,2,3,3,61,.2),
    },indent=2,sort_keys=True))
