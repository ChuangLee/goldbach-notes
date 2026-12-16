"""Finite checks for RATE.md. Python 3.9 and NumPy 2.0. No file I/O."""
import json
import math
from itertools import product
import numpy as np


def twice_entropy_loss(x):
    # Twice D(Ber((1+x)/2) || Ber(1/2)).
    return (1+x)*math.log1p(x)+(1-x)*math.log1p(-x)


def bernoulli_kl(x, y):
    # Parameters are magnetizations in (-1,1).
    return ((1+x)*(np.log1p(x)-np.log1p(y)) +
            (1-x)*(np.log1p(-x)-np.log1p(-y)))/2


def postmag(A, tau, Q, hilbert=False):
    # Q=<G d,d>, d=(F+ - F-)/2 in the original Hilbert space.
    if A*A/tau+Q/(tau*tau) <= 1:
        return 0.
    left, right = 0., math.nextafter(1., 0.)
    def gap(r):
        natural = A*r if hilbert else math.atanh(A*r)
        return math.atanh(r)-A*natural/tau-Q*r/(tau*tau)
    assert gap(right) > 0
    for _ in range(65):
        middle = (left+right)/2
        if gap(middle) < 0:
            left = middle
        else:
            right = middle
    answer = (left+right)/2
    assert abs(gap(answer)) <= 2e-7
    return answer


def cond_logmgf(mag, scale, t):
    return np.logaddexp(math.log((1+mag)/2)+t*scale*(1-mag),
                        math.log((1-mag)/2)-t*scale*(1+mag))


def binary(A, last, hilbert=False):
    # s=1, m=2, v=+/-1 or +/-(1,-1), offsets 0,-A/2.
    # Choose the better of two leaves for each of the two possible signs g.
    invnorm = 1. if hilbert else 2.
    Q = A*A/invnorm
    slope = A/4.
    outputs = np.max(np.outer([A,-A],[1.,-1.])+[0.,-A/2],axis=1)
    assert np.array_equal(outputs,[A,A/2])
    assert outputs.argmax()==0 and outputs.argmin()==1
    previous = 0.
    info = 0.
    sum_charge = 0.
    sum_pay = 0.
    sum_total = 0.
    energy = 0.
    t8own = t8cross = 0.
    scans = 0
    max_above = -math.inf
    stages = []
    for n in range(last+1):
        t = 2.**(-n)
        r = postmag(A,t,Q,hilbert)
        assert r >= previous
        def d(x,z):
            return ((x-z)**2/2 if hilbert else bernoulli_kl(x,z))/t+(x-z)**2/(2*invnorm*t*t)
        for origin in set([previous,-previous]):
            supports = [0.] if r == 0 else [r,-r]
            probs = [1.] if r == 0 else [(1+origin/r)/2,(1-origin/r)/2]
            assert min(probs) >= -1.e-12 and abs(sum(probs)-1)<1.e-12
            assert abs(sum(p*b for p,b in zip(probs,supports))-origin)<1.e-12
            # Joint law from the Bayes posterior construction must be Gibbs for each input.
            for latent in [-1,1]:
                bayes = np.array([p*(1+latent*b)/(1+latent*origin) for b,p in zip(supports,probs)])
                unnorm = np.array([p*math.exp(-d(latent*A,A*b)) for b,p in zip(supports,probs)])
                assert np.allclose(bayes,unnorm/unnorm.sum(),atol=2.e-10,rtol=1.e-8)
        for sign in set([r,-r]):
            p = A*sign
            z = np.unique(np.r_[np.linspace(-2. if hilbert else -.99999,
                                              2. if hilbert else .99999,2001), p, -p])
            scans += len(z)
            # These two residuals agree by the three-point Bregman identity.
            logt3 = np.logaddexp(math.log((1+sign)/2)+d(A,p)-d(A,z),
                                 math.log((1-sign)/2)+d(-A,p)-d(-A,z))
            h = ((z-p) if hilbert else (np.arctanh(z)-math.atanh(p)))/t+(z-p)/(invnorm*t*t)
            logt4 = cond_logmgf(sign,A,h)-h*(z-p)+d(z,p)
            assert np.max(np.abs(logt3-logt4)) < 1.e-8
            assert np.max(logt3) < 1.e-9
            max_above = max(max_above,float(logt3.max()))
            ts = np.linspace(-8,8,101)
            lhs = cond_logmgf(sign,A,ts/math.sqrt(t))
            upper = ts**2/2 if hilbert else cond_logmgf(p,math.sqrt(t),ts)/t
            assert np.max(lhs-upper) < 2.e-9
            assert np.max(lhs-invnorm*t*ts**2/2)<2.e-9
            assert A*A*(1-r*r) <= min(t,invnorm*t*t)+1.e-10
        # Tower and entropy costs T6.
        inc_var = r*r-previous*previous
        info_next = twice_entropy_loss(r)/2
        charge = t*(info_next-info)
        base = A*A*inc_var/2 if hilbert else (twice_entropy_loss(A*r)-twice_entropy_loss(A*previous))/2
        pay = base+Q*inc_var/(2*t)
        assert charge >= -1.e-12 and charge <= pay+1.e-10
        assert r*r <= 2*info_next+1.e-10
        sum_charge += charge
        sum_pay += pay
        sum_total += t*info_next
        # T7 for the finite code up to the present stage, using z_n instead of Z.
        energy += slope*slope*inc_var/t
        lhs = slope*r*r
        rhs = math.sqrt(2*sum_total*energy)
        assert lhs <= rhs+1.e-10
        for b in set([r,-r]):
            for x,xp in product([-1,1],repeat=2):
                prob = (1+b*x)*(1+b*xp)/(4*len(set([r,-r])))
                U = x
                a = U*A*(x-b)
                cross = U*A*(xp-b)
                t8own += prob*a*a/t
                t8cross += prob*cross*cross/t
                diff = slope*(x-xp)
                if diff>0:
                    assert diff <= a-cross+1.e-12
        stages.append(dict(n=n,posterior=r,conditional_entropy_paid=charge,pay_cap=pay))
        previous,info = r,info_next
    assert sum_total <= 2*sum_charge+1.e-12 and sum_charge<=sum_pay+1.e-12
    assert abs(t8own-t8cross) < 1.e-10
    return dict(A=A,hilbert=hilbert,stages=stages,grid_checks=scans,
                T3_max_log_residual=max_above,T6_cumulative=sum_total,
                T6_twice_information_charges=2*sum_charge,T6_twice_cap=2*sum_pay,
                T7_current_output=lhs,T7_bound=rhs,T7_terminal_output=slope,
                T8_own=t8own,T8_cross=t8cross)


def tree(seed, s, m, B, ny, branch, pure):
    # A general posterior martingale, not chosen by Gibbs.
    # Here we only test identities not using T3-T5.
    rng = np.random.default_rng(seed)
    nu = rng.uniform(.01,1,size=ny)
    nu /= nu.sum()
    basisweight = np.sqrt(np.repeat(nu,B))
    dim = len(basisweight)
    N = 2**len(branch)
    F = rng.exponential(size=(N,ny,B))
    F /= F.sum(axis=-1,keepdims=True)
    if pure:
        F = np.eye(B)[F.argmax(axis=-1)]
    F = F.reshape(N,dim)*basisweight
    V = rng.uniform(-1.,1.,size=(s*m,dim))*basisweight
    # All coordinates are now ordinary Euclidean coordinates.
    G = (V.T@V)/(s*m*B)
    val,vec = np.linalg.eigh(G)
    assert val.min()>-1.e-13 and val.sum()<=1.+1.e-12
    c = rng.normal(0,.1,size=(s,m))
    scores = (F@V.T).reshape(N,s,m)+c
    Z = scores.max(axis=2)
    U = scores.argmax(axis=2)+m*np.arange(s)
    L = math.ceil(math.log2(2*m*B))
    d = math.ceil(math.log2(m*B**3))+1
    end = max(branch)+d+2
    records = []
    t10_cost = 0.
    t10_lowonly = 0.
    own = 0.
    error = 0.
    cross = 0.
    max_lift = 0.
    drift_checks = 0
    max_drift_excess = -1.
    max_high_excess = -1.
    for n in range(end+1):
        t = 2.**(-n)
        nr = 2**sum(int(j<=n) for j in branch)
        T = N//nr
        low = t/(m*B*B)
        high = B*t
        Eminus = vec[:,val>=low]
        Eplus = vec[:,val>=high]
        Fpre = F.reshape(nr,T,dim).mean(axis=1)
        Zpre = Z.reshape(nr,T,s).mean(axis=1)
        expanded = np.repeat(Fpre,T,axis=0)
        z = np.repeat(Zpre,T,axis=0)
        error += np.mean((Z-z)**2)/t
        if n>0:
            before = records[-1]
            delta = expanded-before["p"]
            own += np.mean(np.sum(V[U]*delta[:,None,:],axis=-1)**2)/(2*t)
            t10_cost += np.mean(np.sum(before["low"]*delta[:,None,:],axis=-1)**2)*(m/(2*t))
        current = {name:np.zeros((N,s*m)) for name in ("r","sigma","D","H")}
        current["low"] = np.zeros((N,s*m,dim))
        current["q"] = np.zeros((N,s*m,dim))
        current["p"] = expanded
        for b in range(nr):
            sl = slice(b*T,(b+1)*T)
            w = (Fpre[b]/basisweight+1./B)/2
            assert w.min()>=1./(2*B)-1.e-12
            def proj(E):
                if not E.shape[1]:
                    return np.zeros((dim,dim))
                return E@np.linalg.solve(E.T@(w[:,None]*E),E.T*w)
            Pminus = proj(Eminus)
            Pplus = proj(Eplus)
            q = V@Pplus.T
            vlow = V@(np.eye(dim)-Pminus.T)
            R = V-vlow-q
            M = np.eye(dim)-Pminus.T
            # The adjoint acts as the identity on the ordinary low space.
            assert np.linalg.norm(Eminus.T@M)<1.e-9
            assert np.linalg.norm(M@vec[:,val<low]-vec[:,val<low])<1.e-9
            assert np.linalg.norm(M,ord=2)<=math.sqrt(2*B)+1.e-9
            assert np.linalg.norm(vlow,ord=2)**2<=2*s*t+1.e-9
            assert np.linalg.norm(vlow-V@M)<1.e-10
            R2 = (R**2)@w
            r = ((V-q)**2)@w
            assert np.min(R2)>-1.e-11 and np.max(R2-r)<1.e-10
            assert np.max(np.abs(R2+(vlow**2)@w-r))<1.e-9
            assert np.min(r)>-1.e-11 and np.max(r)<1.+1.e-10
            H = t*(((q@Eplus)**2)@(1./val[val>=high]))
            assert np.max(H)<2.+1.e-10
            qold = np.zeros_like(q) if n==0 else before["q"][b*T]
            D = np.minimum(1.,((q-qold)**2)@w)
            assert np.max(((q-qold)**2).sum(axis=1)-8*B*D)<1.e-8
            # T12 after undoing the sqrt(nu) change of variables.
            assert np.max(t*np.max((R/basisweight)**2,axis=1)-2*m*B*B*R2)<1.e-9
            max_lift = max(max_lift,float(np.max(np.abs(R/basisweight))))
            for field,x in (("r",r),("sigma",R2),("D",D),("H",H),("low",vlow),("q",q)):
                current[field][sl] = x
            # All pairs of independent terminal draws given one code, including collisions.
            centered = F[sl]-Fpre[b]
            var_by_action = np.mean((centered@V.T)**2,axis=0)
            cross += np.mean(var_by_action[U[sl]])/(nr*t)
            z_diff = Z[sl]-Zpre[b]
            on = np.mean(np.sum(V[U[sl]]*centered[:,None,:],axis=-1)**2)
            assert np.mean(z_diff*z_diff)<=on+np.mean(var_by_action[U[sl]])+1.e-10
            zlow = centered@vec[:,val<low]
            t10_lowonly += (m*B/(nr*t))*np.mean((zlow*zlow)@val[val<low])
        records.append(current)
    for n in range(end+1):
        size = N//(2**sum(int(j<=n) for j in branch))
        def cond(X):
            return X.reshape(-1,size,s*m).mean(axis=1)
        now = records[n]
        if n<end:
            nxt = records[n+1]
            ex = cond(nxt["r"]+nxt["D"]-now["r"])
            assert np.max(ex)<1.e-9
            max_high_excess = max(max_high_excess,float(ex.max()))
        if n+d<=end:
            ex = cond(records[n+d]["r"]-now["r"]+now["sigma"])
            assert np.max(ex)<1.e-9
            max_drift_excess = max(max_drift_excess,float(ex.max()))
            drift_checks += ex.size
    def maxcost(name):
        costs = sum(X[name] for X in records).reshape(N,s,m)
        return float(np.max(costs,axis=2).mean())
    kappa = (1.-1./math.sqrt(2.))**-1
    for n,rec in enumerate(records):
        bound = sum(2.**(-(n-j)/2.)*np.sqrt(records[j]["D"]) for j in range(n+1))
        assert np.max(np.sqrt(rec["H"])-math.sqrt(8.)*bound)<1.e-9
    for j in range(d):
        S = sum(rec["sigma"] for rec in records[j::d])
        assert np.max(np.mean(np.exp(S/4),axis=0))<=2.+1.e-9
    assert np.max(np.mean(np.exp(sum(rec["D"] for rec in records)/4),axis=0))<=2.+1.e-9
    assert maxcost("sigma")<=4*d*math.log(2*m)+1.e-8
    assert maxcost("H")<=8*kappa**2*maxcost("D")+1.e-8
    assert t10_cost<=2.+1.e-8 and t10_lowonly<=2./B+1.e-8
    own_tail = sum(np.mean(np.sum(V[U]*(F-rec["p"])[:,None,:],axis=-1)**2)*2**n
                   for n,rec in enumerate(records))
    assert own_tail<=kappa**2*own+1.e-9 and error<=own_tail+cross+1.e-9
    return dict(seed=seed,rows=s,row_actions=m,column_actions=B,columns=ny,leaves=N,
                endpoint=end,pure=pure,window=d,L=L,T8_output=error,T8_own=own_tail,
                T8_increment_cost=own,T8_cross=cross,T10_own=t10_cost,T10_low_cross=t10_lowonly,
                T11_high_max=maxcost("H"),T11_middle_max=maxcost("sigma"),
                T11_D_max=maxcost("D"),T11_drift_constraints=drift_checks,
                T11_middle_excess=max_drift_excess,T11_high_excess=max_high_excess,
                T12_peak_coordinate=max_lift)


def spike(power, height_exp):
    # B=2,m=1. Each row represents +/- v(y) across the actions.
    # Exactly one of s rows is v, the others are x. G is represented in the
    # ordinary orthonormal basis of centered (i.e. anti-symmetric) rows.
    delta = 2.**(-power)
    t = 2*delta
    eps = delta**2
    scale = 2.**(-height_exp)
    nu = np.array([1.-delta,delta])
    x = np.array([math.sqrt(delta),1.])
    v = np.array([scale,scale])
    X = x*np.sqrt(nu)
    V = v*np.sqrt(nu)
    G = (1-eps)*np.outer(X,X)+eps*np.outer(V,V)
    val,U = np.linalg.eigh(G)
    assert val[0]<t/4.<=val[1]<2*t
    projection = U[:,1]*np.dot(V,U[:,1])
    R = projection/np.sqrt(nu)
    sigma = np.sum(R*R*nu)
    maxR = np.max(np.abs(R))
    assert maxR>scale/(3*math.sqrt(delta))
    assert t*maxR**2<=8*sigma
    # Choose beta_n=.6. No signal at scale n. Nontrivial split at n+1.
    Xmean2 = (1-eps)*float(x@nu)**2+eps*float(v@nu)**2
    A = math.sqrt(.6*t/(1.+Xmean2/(2*t)))
    Q = A*A*Xmean2/2
    assert postmag(A,t,Q)==0.
    r = postmag(A,t/2,Q)
    assert 0.<r<1.
    W = A*r*float(v@nu)/math.sqrt(t)
    Xpeak = A*r*float(R@nu)/math.sqrt(t)
    z = min(abs(W),abs(Xpeak))
    assert Xpeak**2<=2*sigma and W<=1.
    L = 2
    cutoff = math.sqrt(16*math.log(2/sigma))
    tiny = bool(sigma<4.**(-12))
    if tiny:
        assert cutoff*math.sqrt(t)*maxR<=1.
        assert math.cosh(cutoff*Xpeak)-1 <= 3*cutoff*cutoff*sigma
    ratio = (256*L/sigma)*math.expm1(z*z/(256*L))
    assert ratio<=10.
    return dict(power=power,h_exp=height_exp,s=2**(2*power),
                tiny=tiny,active_posterior=r,sigma_log2=math.log2(sigma),
                R_peak=maxR,R_gain=maxR/scale,sqrt_tau_peak=math.sqrt(t)*maxR,
                W_over_v=W/scale,X_over_v=Xpeak/scale,T13_ratio=ratio)


def changing(m):
    # Exact compressed calculation for arbitrary m. The m=2 instance
    # also explicitly realizes the input using a Walsh table.
    win = (8*m-1).bit_length()
    spacing = win+1
    s = 4 << ((m-1)*spacing)
    supports = []
    for u in range(m):
        k = 1 << (u*spacing)
        # Spectral value is k/(s*m). Test both cutoff inequalities using integers.
        ns = [n for n in range(m*spacing+1) if (s*m <= (1<<n)*4*m*k and
                                                 (1<<n)*k < 2*s*m)]
        assert ns == list(range((m-1-u)*spacing,(m-1-u)*spacing+win))
        supports.append(ns)
    fixed = max(len(z) for z in supports)
    fresh = len(set(n for z in supports for n in z))
    assert fresh==m*fixed
    explicit = 0
    if m==2:
        # s=128, dimensions 132 in the compressed sign representation.
        sizes = [s//(1<<(u*spacing)) for u in range(m)]
        ny = 1 << (sum(sizes)-1).bit_length()
        Y = np.arange(ny)
        chars = np.array([[(-1.)**bin(int(y)&l).count("1") for y in Y]
                          for l in range(sum(sizes))])/math.sqrt(ny)
        assert np.allclose(chars@chars.T,np.eye(sum(sizes)))
        labels = [sum(sizes[:u])+(i>>(u*spacing)) for i in range(s) for u in range(m)]
        rows = chars[labels]
        G = rows.T@rows/(s*m)
        v = rows[:m]
        for u in range(m):
            lam = (1<<(u*spacing))/(s*m)
            assert np.linalg.norm(G@v[u]-lam*v[u])<1.e-10
        explicit = ny
    return dict(m=m,log2_s=s.bit_length()-1,columns_explicit=explicit,
                fixed_winner=fixed,fresh_per_scale=fresh,ratio=fresh//fixed)


def deleted_conditions():
    # Removing T3 or the tiny-sigma Bennett input.
    A = .4
    t = 2.**-10
    # Vanishing code at all scales. Both posterior leaves stay equiprobable.
    ratio = A**2/(2*t*t)
    assert ratio > 80000
    # W=X=+/-sqrt(u) with total probability exp(-u)/u. 2nd moment sigma=exp(-u).
    # Work in logs to avoid underflow. T13 is missing the T12/T5 small-scale premise.
    L = 2
    cases = []
    for u in [256,4096,65536]:
        a = u/(256*L)
        log_ratio = math.log(256*L/u)+a+math.log(-math.expm1(-a))
        cases.append(dict(u=u,log_T13_ratio=log_ratio))
    assert cases[-1]["log_T13_ratio"] > 100.
    return dict(no_optimality_variance_over_bound=ratio,no_small_sigma_input=cases)


def shatter(r):
    signs = np.array(list(product([-1.,1.],repeat=r)))
    outputs = (signs+1)/2
    rad = (signs@outputs.T).max(axis=1).mean()
    assert rad==r/2
    return dict(rows=r,actions=2**(r-1)+1,strategies=len(outputs),rad=rad)


def round_all(x):
    if isinstance(x,dict):
        return {k:round_all(v) for k,v in x.items()}
    if isinstance(x,list):
        return [round_all(v) for v in x]
    if isinstance(x,(float,np.floating)):
        return float(round(float(x),8)) or 0.
    if isinstance(x,np.integer):
        return int(x)
    return x


def main():
    res = dict(binary=[binary(.36,3),binary(.105,5),binary(.19,4,True)],
               martingales=[tree(731,4,5,3,5,[1,3,6,9,10,11,12],True),
                            tree(733,3,4,4,7,[2,4,7,8,10,13],False)],
               spike=[spike(k,h) for k in (8,20,32) for h in (0,20)],
               changing_winner=[changing(m) for m in (2,5,16,256)],
               deletions=deleted_conditions(),T1_lower=[shatter(r) for r in (5,9)])
    print(json.dumps(round_all(res),ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))


if __name__ == '__main__':
    main()
