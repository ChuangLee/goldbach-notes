#!/usr/bin/env python3
"""Memory estimate <48 MiB. Scalar rational panels, no sieve arrays or FFT.
Run: /root/ai-workspace/article/goldbach/tools/run-limited.sh -m 1 python3 -B /root/ai-workspace/article/goldbach/x/rev/gen/V4/run.py --check
The default prints the object. --record writes the V4 object. --check only reads.
"""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
import json
import math
from pathlib import Path
from tempfile import NamedTemporaryFile


ROOT = Path("/root/ai-workspace/article/goldbach")
HERE = ROOT / "x/rev/gen/V4"
OBJECT = HERE / "exchange.json"
V3 = ROOT / "x/rev/gen/V3/regions.json"
B, C, MU, ETA = Q(1, 2), Q(153, 256), Q(25, 128), Q(7, 32)
L0 = Q(57, 64)
U_VALUES = (Q(7, 2), Q(15, 4), Q(79, 20), Q(4))
K = Q(678273257, 10**8)
GRID = 10**16
P0 = (1 + 20*MU)/23
TBOX = (Q(199, 1000), Q(1, 5))
BBOX = (Q(377, 2000), Q(387, 2000))
QBOX = (Q(102, 1000), Q(115, 1000))
HIGH = Q(297, 500)


def local(t):
    return L0 - 3*t/2


def enclosed(lo, hi):
    assert lo <= hi
    return Q(math.floor(lo*GRID), GRID), Q(math.ceil(hi*GRID), GRID)


def plus(a, b):
    return a[0]+b[0], a[1]+b[1]


def minus(a, b):
    return a[0]-b[1], a[1]-b[0]


def times(k, a):
    assert k >= 0
    return k*a[0], k*a[1]


def bounds(iv, scale=10**9):
    return [str(Q(math.floor(iv[0]*scale), scale)), str(Q(math.ceil(iv[1]*scale), scale))]


def unit_log(x):
    h = (x-1)/(x+1)
    assert 0 <= h <= Q(1, 3)
    h2 = h*h
    s = Q(0)
    for k in reversed(range(16)):
        s = 1/Q(2*k+1) + h2*s
    v = 2*h*s
    return enclosed(v, v+2*h**33/(33*(1-h2)))


LOG2 = unit_log(Q(2))


@lru_cache(maxsize=256)
def ln(x):
    assert x > 0
    if x < 1:
        lo, hi = ln(1/x)
        return -hi, -lo
    power = 0
    while x > 2:
        x /= 2
        power += 1
    return plus(times(power, LOG2), unit_log(x))


def toll(a, b, intercept, slope):
    # Integral of 2/[t*(intercept-slope*t)].
    if b <= a:
        return Q(0), Q(0)
    ratio = b*(intercept-slope*a)/(a*(intercept-slope*b))
    return times(2/intercept, ln(ratio))


def simple_lower(level, t):
    assert 2 <= level/t <= 4
    return times(2/level, ln(level/t-1))


def inner():
    # Exact evaluation of the existing V3 C-local first-prime integral.
    # Enclose Euler's constant by the alternating Euler--Maclaurin bounds.
    n = 64
    h = sum(1/Q(k) for k in range(1,n+1))
    center = minus((h,h),ln(Q(n)))
    adjust = -1/Q(2*n) + 1/Q(12*n*n)
    gamma = enclosed(center[0]+adjust-1/Q(120*n**4),center[1]+adjust)
    def exp_sum(x, order):
        return sum((-x)**k/math.factorial(k) for k in range(order+1))
    exponential = enclosed(exp_sum(gamma[1],19),exp_sum(gamma[0],18))
    value = minus(times(4,ln((1-MU)/(2*MU))),exponential)
    return value, 4*math.log(103/50)-math.exp(-0.57721566490153286)


def j_bounds(z, n=384):
    # |(log((1-2t)/t)/(t*(1-t)))''| < 800 on [1/4,1/3].
    width = (Q(1, 3)-z)/n
    s = (Q(0), Q(0))
    for i in range(n):
        t = z+(i+Q(1, 2))*width
        s = plus(s, times(1/(t*(1-t)), ln((1-2*t)/t)))
    err = 800*n*width**3/24
    return plus(times(width, s), (-err, err))


def gauss(fn, a, b):
    # Eight-point Gauss-Legendre; used only for the decimal readings.
    nodes = (.1834346424956498, .5255324099163290, .7966664774136267, .9602898564975363)
    weights = (.3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763)
    if a >= b:
        return 0.
    mid, half = (b+a)/2, (b-a)/2
    return half*math.fsum(w*(fn(mid-half*t)+fn(mid+half*t)) for t,w in zip(nodes, weights))


def pair_delta(t, q):
    return min(1-2*t, C-3*q/8) - local(t)


def pair_price():
    # Whole open triangle; the two affine caps meet on q=(8/3)(C-1+2t).
    def at_t(t):
        qlo, qhi = (1-3*t)/5, 4*(t-float(MU))
        switch = min(qhi, max(qlo, 8*(float(C)-1+2*t)/3))
        def at_q(q):
            low = float(L0)-2.5*t-q
            high = min(1-2*t, float(C)-3*q/8)-t-q
            return (2*math.log(high/q-1)/high-2*math.log(low/q-1)/low)/(t*q)
        return gauss(at_q, qlo, switch)+gauss(at_q, switch, qhi)

    cuts = sorted({P0, ETA} | {t for t in ((3+40*(1-C))/89, (8*(1-C)-12*MU)/4)
                               if P0 < t < ETA})
    numeric = math.fsum(gauss(at_t, float(a), float(b)) for a,b in zip(cuts, cuts[1:]))
    # Enclose the integral by panels in t and s in [0,1], q=(1-s)*lo(t)+s*hi(t).
    # All affine/bilinear ranges take extrema at corners. Use dH_R(q)/dR.
    total = (Q(0), Q(0))
    n = 20
    step = (ETA-P0)/n
    for i in range(n):
        left, right = P0+i*step, P0+(i+1)*step
        def endpoints(t, j):
            lo, hi = (1-3*t)/5, 4*(t-MU)
            return (1-Q(j,n))*lo+Q(j,n)*hi
        for j in range(n):
            corners = [(t, endpoints(t,k)) for t in (left,right) for k in (j,j+1)]
            qlo, qhi = min(q for t,q in corners), max(q for t,q in corners)
            # min of the two gains has its lower bound at a corner.
            dlo = max(0, min(pair_delta(t,q) for t,q in corners))
            dhi = min(max((ETA-t)/2 for t,q in corners),
                      max(3*(t-MU)/2-3*q/8 for t,q in corners))
            rlo = local(right)-right-qhi
            rhi = min(1-2*left,C-3*qlo/8)-left-qlo
            slo, shi = max(Q(2),rlo/qhi), min(Q(4),rhi/qlo)
            assert 2 <= slo <= shi <= 4 and 0 <= dlo <= dhi
            deriv_lo = 2*(shi/(shi-1)-ln(shi-1)[1])/rhi**2
            deriv_hi = 2*(slo/(slo-1)-ln(slo-1)[0])/rlo**2
            # Area is exact, since hi-lo is affine in t.
            area = step*(endpoints(left,n)-endpoints(left,0)
                         + endpoints(right,n)-endpoints(right,0))/(2*n)
            total = plus(total, enclosed(area*dlo*deriv_lo/(right*qhi),
                                         area*dhi*deriv_hi/(left*qlo)))
    return total, numeric


def triple_price():
    # Box coordinates are (t,b=q+w,q), with unit Jacobian.
    ta,tb = TBOX
    ba,bb = BBOX
    qa,qb = QBOX
    wa,wb = ba-qb,bb-qa
    assert 2*HIGH-1 <= ba < bb <= (Q(57,32)-2*HIGH)/3
    assert 2*tb+bb < HIGH and HIGH-bb > Q(1,3)
    assert Q(1,16) < wa <= wb < qa < qb < (local(tb)-tb)/3
    assert HIGH-ta-ba < 3*wa and HIGH > local(ta)
    def gain(t,b,q):
        ell = L0-3*t/2
        return 2*(HIGH-ell)/(t*q*(b-q)*(ell-t-b)*(HIGH-t-b))

    def at_t(t):
        def at_b(b):
            return gauss(lambda q: float(gain(t,b,q)), float(qa), float(qb))
        return gauss(at_b, float(ba), float(bb))
    numeric = gauss(at_t, float(ta), float(tb))
    volume = (tb-ta)*(bb-ba)*(qb-qa)
    lo = 2*(HIGH-local(ta))/(tb*qb*wb*(local(ta)-ta-ba)*(HIGH-ta-ba))
    hi = 2*(HIGH-local(tb))/(ta*qa*wa*(local(tb)-tb-bb)*(HIGH-tb-bb))
    return enclosed(volume*lo,volume*hi), numeric


def outer(z):
    stop = min(z,Q(57,224))
    return plus(toll(MU,stop,L0,Q(5,2)), toll(stop,z,B,1))


MARK = (1-C)/2


def dual_mass(z, end):
    # One common measure on *all* squarefree divisor rows. The model at end
    # is also admissible on all cutoffs z <= end used in that panel.
    assert Q(1,4) <= z <= end <= Q(5,17)
    lines = ((Q(1),Q(2)), (L0,Q(3,2)), (C,C/end-2))
    assert 2*MARK < C < 3*MARK
    assert all(b >= C and k >= 0 for b,k in lines)
    cap = lambda t: max(b-k*t for b,k in lines)
    assert cap(MARK) == C and cap(end) >= 2*end
    cuts = {MARK,z}
    for i,(b,k) in enumerate(lines):
        for bb,kk in lines[i+1:]:
            t = (b-bb)/(k-kk)
            if MARK < t < z:
                cuts.add(t)
    mass = simple_lower(C,MARK)
    cuts = sorted(cuts)
    for left,right in zip(cuts,cuts[1:]):
        mid = (left+right)/2
        b,k = max(lines,key=lambda row:row[0]-row[1]*mid)
        mass = minus(mass,toll(left,right,b,1+k))
    return mass


def dual_continuum():
    z0, end = Q(57,224),Q(5,17)
    rows = 80
    hi = union_hi = Q(0)
    inner_loss = minus(simple_lower(C,MU),inner()[0])
    worst = None
    for i in range(rows):
        left = z0+(end-z0)*i/rows
        right = z0+(end-z0)*(i+1)/rows
        m = dual_mass(left,right)[1]
        denominator = 2*j_bounds(right,48)[0]
        value = m/denominator
        union_hi = max(union_hi,(m-inner_loss[0])/denominator)
        if value > hi:
            hi, worst = value,(left,right)
    at_four = ratio(dual_mass(Q(1,4),Q(1,4)),j_bounds(Q(1,4)))
    union_four = ratio(minus(dual_mass(Q(1,4),Q(1,4)),inner_loss),j_bounds(Q(1,4)))
    assert hi < at_four[0] and at_four[1] < K/2
    assert union_hi < union_four[0]
    return {"g":"d","maximum_at_u":"4","maximum_interval":bounds(at_four),
            "frozen_inner_union_maximum_interval":bounds(union_four),
            "frozen_inner_remaining_upper":bounds((0,union_hi))[1],
            "remaining_panels":rows,"remaining_upper_rational":bounds((0,hi))[1],
            "worst_remaining_panel_z":list(map(str,worst)),
            "check":"On [1/4,57/224], T is independent of z and its marginal price divided by -J' exceeds K. On each later [l,r], use the model for r, its decreasing mass evaluated at l, and the lower endpoint of J(1/r)."}


def ratio(m, j):
    return m[0]/(2*j[1]), m[1]/(2*j[0])


def positive(a):
    return max(0,a[0]), max(0,a[1])


def between(value, iv):
    assert float(iv[0])-1e-12 <= value <= float(iv[1])+1e-12, (value,iv)


def results():
    v3 = json.loads(V3.read_text())
    assert v3["id"] == "V3-lower-sieve-level"
    core, core_n = inner()
    seed = next(r for r in v3["numerics"]["rows"] if r["u"] == 4 and r["theta"] == float(C))
    assert abs(core_n - float(sum(outer(Q(1,4)))/2) - seed["m_with_core_X"]) < 1e-8
    pair, pair_n = pair_price()
    triple, triple_n = triple_price()
    for value, iv in ((core_n,core), (pair_n,pair), (triple_n,triple)):
        between(value,iv)
    assert pair[0] > 0 and triple[0] > 0 and TBOX[1] < P0
    table = []
    for u in U_VALUES:
        z = 1/u
        j = j_bounds(z)
        j_n = gauss(lambda t: math.log((1-2*t)/t)/(t*(1-t)), float(z), 1/3)
        between(j_n,j)
        cost = outer(z)
        m = positive(minus(plus(plus(core,pair),triple),cost))
        m_n = max(0., core_n+pair_n+triple_n-float(sum(cost)/2))
        between(m_n,m)
        joint = ratio(dual_mass(z,z),j)
        frozen = ratio(positive(minus(dual_mass(z,z),minus(simple_lower(C,MU),core))),j)
        table.append({"u":str(u),"J":round(j_n,12),"J_interval":bounds(j),
                      "shell_charge_X":bounds(cost),"m_scheme":round(m_n,9),"m_scheme_interval":bounds(m),
                      "kappa_scheme":round(m_n/(2*j_n),9),"kappa_scheme_interval":bounds(ratio(m,j)),
                      "joint_divisor_dual_interval":bounds(joint),
                      "joint_frozen_inner_union_cap_interval":bounds(frozen),
                      "divisor_class_kappa_bracket":bounds((ratio(m,j)[0],joint[1])),
                      "kappa_star_proved_bracket":bounds((ratio(m,j)[0],2/j[0])),
                      "kappa_star":None})
    j4 = j_bounds(Q(1,4))
    all_high = minus(minus(core,toll(MU,Q(1,5),L0,Q(5,2))),toll(Q(1,5),Q(1,4),C,1))
    # Both recovered cells are omitted in the conditional comparison.
    margin = minus(minus(all_high,(Q(1,100),Q(1,100))),times(K,j4))
    assert margin[0] > 0
    def crossing(t):
        coeff = minus(minus(core,toll(MU,t,L0,Q(5,2))),toll(t,Q(1,4),C,1))
        return minus(coeff,times(K,j4))
    # Enclose the unique zero using only endpoints with certified signs.
    left, right = Q(1,5), ETA
    assert crossing(left)[0] > 0 and crossing(right)[1] < 0
    for _ in range(32):
        m = (left+right)/2
        sign = crossing(m)
        if sign[0] > 0:
            left = m
        elif sign[1] < 0:
            right = m
        else:
            break
    assert Q(24,5) > K*LOG2[1] and Q(table[-1]["joint_divisor_dual_interval"][1]) < K/2
    return table, {"core_X":bounds(core), "core_numeric":round(core_n,10),
                   "pair_gain_X":bounds(pair,10**12),"pair_gain_numeric":round(pair_n,12),
                   "triple_gain_X":bounds(triple,10**12),"triple_gain_numeric":round(triple_n,12),
                   "conditional_m_before_error":bounds(all_high),
                   "conditional_margin_after_error_and_KJ":bounds(margin),
                   "conditional_cutoff_zero_error":bounds((left,right)),
                   "conditional_margin_if_cutoff_7_over_32":bounds(crossing(ETA))}


def divisor_dual():
    return {
        "g":"d","scope":"Common positive functional for all direct admissible divisor rows, positive Buchstab identities on their integer support, and a marginal upper bound on the literal W3,S. This tests lower minorants with these inputs even when they couple different first marks.",
        "continuum_certificate":dual_continuum(),
        "frozen_inner_union":"For the support with cutoff mu<a all mark incidences cancel; its mass under T0 is exactly the ordinary lower parity mass H_C(mu) in the limit. A scheme which fixes the V3 inner coefficient I0 and bounds the entire removed union S(A,N^mu) minus S(A,N^z) from above therefore has m<=max(0,I0-H_C(mu)+dual_mass(z,z)), even if the union bound couples different marks.",
        "parameters":"a=(1-C)/2=103/512. For z<=zR in [1/4,5/17], mark primes with a<=t<=z. H(t)=max(1-2t,57/64-3t/2,C-(C/zR-2)t). H(a)=C, H>=2z on [a,z], H nonincreasing. Each active line b-kt has b>=C. Also 2a<C<3a.",
        "rows":"For a direct modulus with a mark of exponent t, sigma<=H(t) is a relaxation: since t>=a>C/3, a violation fails BV, the triple split and V3 F1 at its largest prime (H is nonincreasing). Three marks already exceed C. Unmarked rows are granted all levels <=C.",
        "finite_lift":{
            "sequence":"Take x=N along powers of two. L=log x. h(n)=1_{2 does not divide n} times product_{odd l|n}(l-1)/(l-2). Its mean c_h=1/S(2^j), where S is the singular series in X. For squarefree odd d the normalized local density is g(d)=1/phi(d).",
            "kernel":"Choose a smooth nonnegative psi of integral 1 supported in (rho,2rho) for fixed rho>0 sufficiently small that C+2rho<3a. For sign e in {+1,-1} let B_e(s) be the small-part marginal of h(n)*(1+e*lambda(n))*psi(log_x(n)-s)/n. Small-part projection keeps exactly the prime powers of exponent <a; all other primes are hidden.",
            "divisor_moments":"For every squarefree small-prime divisor d and s>=log_x(d), the d moment of B_e(s) is c_h*L*g(d)+O_{A,rho}(g(d)*L^{-A}) for every A. Indeed h(dm)=h(d)h_d(m) where h_d suppresses local corrections at primes dividing d. Convolution of h_d with the Dirichlet inverse of 1, and of lambda*h_d (pointwise product) with the Dirichlet inverse of lambda, has uniformly bounded absolute series at 3/4: the odd-prime terms are O(1/p), supported at the first power, and the factor at 2 is bounded. Partial summation of the ordinary mean and the classical log-saving PNT for lambda applies at lengths >=x^rho. The ordinary mean times h(d)/d is c_h*g(d).",
            "prescriptions":["For every small pattern m, T0(m)=B_+(C)(m).",
                            "For each marked prime p, Tp(m)=g(p)*B_-(H(t)-t)(m).",
                            "For p!=q with mark exponents t,v, Tpq(m)=g(p)*g(q)*B_+(H(max(t,v))-t-v)(m)."],
            "atoms":"The atoms for prescribed exact sets of marks are Tpq, Tp-sum_{q!=p}Tpq, and T0-sum_p Tp+sum_{p<q}Tpq. Incidence summation gives the three prescribed marginals. Thus every granted divisor moment has the same c_h*L/phi(d) main term. Multiply all masses by X=pi(N)/(c_h*L).",
            "positivity":"For each small pattern of log-size sigma, divide by its common h(m)/m. In continuum prime sums fix v in the support of psi, write c=C+v, h_t=H(t)+v, s=c-sigma, r=h_t-t-sigma. An empty hidden part contributes a delta in log size, interpreted under the v integral. The hidden counts allowed by the three size caps are at most 2,1,0 respectively.",
            "odd_small_Omega":"Only one hidden prime in T0 and zero in Tp are possible. Tpq vanishes. The one-mark demand occurs when r=0 and has density 1/[t*(1-H'(t))] in sigma, after removing the common factor 2. At this point s=C-H(t)+t>=a; the T0 density is 1/s. The demand fits since H(t)-t*H'(t)>=C.",
            "even_small_Omega_single":"Tp has one hidden prime at exponent r>=a. The pair demand from a smaller mark q is at exponent r (r<=t). A larger mark q has r=q+H(t)-H(q)>t and uses density 1/[q*(1-H'(q))]<=1/r since H(q)-q*H'(q)>=C>=H(t). The two ranges are disjoint. Subtracting these demands preserves the single-mark atoms.",
            "even_small_Omega_empty":"Label each pair by its larger mark. Pair restoration cancels exactly the part of sum_p Tp with a<=r<=t. The remaining demand is int_{a<=t<=z, r>t} dt/(t*r). The two-hidden-prime capacity in T0 is int_a^(s/2) dy/[y*(s-y)] (zero for s<2a). Put D=h_t-sigma and y=s*t/D. Then a<=y<s/2 and dy/[y*(s-y)] = (D-t*H'(t))*dt/[s*t*r] >=dt/(t*r). The change of variable is increasing across all affine pieces. The zero-hidden term in T0 is nonnegative.",
            "discrete_errors":"Replacing sums over hidden primes and sums over restored mark primes by their log integrals costs O_{A,rho}(L^{-A}) times h(m)/m (and times g(p) in a single-mark atom), uniformly in sigma and the fixed mark. PNT with partial summation applies on the finitely many affine segments with smooth psi and the fixed cutoff a>0; repeated large primes and replacing g(p),h(p)/p by 1/p cost x^{-a+o(1)} after summation. Integrate the continuum positivity inequalities against psi(v). Clip negative discrete atoms to zero. Since sum_{m<=x} h(m)*tau_j(m)/m is polylogarithmic for every fixed j, clipping costs O_{A,rho}(L^{-A}) against all fixed divisor-bounded coefficient rows, choosing the PNT accuracy above their divisor cost.",
            "evaluation":"A representative is the small part times the selected marks times an inert prime >x^z. It can be taken below 2*x^z, so all representatives are <x. Divisors with primes <=x^z have the prescribed incidences. Empty small part and empty mark set leave one inert prime, hence W3,S=0. At this atom Tpq(1)=0 because H(max(t,v))>=t+v and psi is supported strictly right of 0. T0(1) has two hidden primes; Tp(1) has one. After x->infinity then rho->0 their difference is H_C(a)-int_a^z 2 dt/[t*(H(t)-t)].",
            "switch_domain":"A new upper bound on a switched family of products outside S_u reads the actual prime factors of the representative and the primality of its reflection. Erasure of hidden primes preserves the direct divisor rows and W3,S=0; it does not certify these extra product-box upper bounds."}}


def build():
    rows, cert = results()
    dual = divisor_dual()
    continuum = dual["continuum_certificate"]
    reached = Q(rows[-1]["kappa_scheme_interval"][0])
    l = "Lichtman 2309.08522"
    jr = "Jurkat–Richert f,F; Iwaniec modified box weights as in V3"
    pieces = [
        {"id":"inner","g":"d","polytope":["0 <= t <= mu"],"method":"Buchstab",
         "theorem":"V3 C-local core, "+l+" Prop. 6.6; JR (2.5)",
         "m_X":cert["core_X"],"formula":"S(A,N^mu) lower coefficient I0; see certificate_rules.inner"},
        {"id":"outer","g":"d","polytope":["mu < t <= min(z,57/224)"],"method":"level θ",
         "theta":"L(t)=57/64-3t/2","theorem":l+" Prop. 6.6 (6.2), §7.3; "+jr,
         "m_X":"-int 2 dt/[t*(L(t)-t)]"},
        {"id":"bv","g":"d","polytope":["57/224 < t <= z"],"method":"BV",
         "theorem":"Bombieri–Vinogradov; "+jr,"m_X":"-int 2 dt/[t*(1/2-t)]"},
        {"id":"open","g":"d","polytope":["t in projection(pair) or projection(triple)",
                                           "y=1/16 <= q < (L(t)-t)/3"],
         "method":"Buchstab","theorem":"Buchstab identity; "+l+" Prop. 6.6",
         "m_X":"0 incremental at L; upper S_p(y) minus lower S_pq(q) for S_p, with positive pq in M",
         "rule":"S_p(t) <= S_p(k) = S_p(y)-sum_{y<=q<k} S_pq(q), k=(L-t)/3. For triple's (t,q) projection expand S_pq(q)=S_pq(y)-sum_{y<=w<q} S_pqw(w). At fixed L both expansions have the outer main term by JR (2.5), since L-t>=3q. All unreplaced terminal estimates keep level L."},
        {"id":"pair","g":"d","coordinates":["t","q"],
         "polytope":["(1+20*mu)/23 < t < eta", "(1-3t)/5 < q < 4(t-mu)"],
         "method":"level θ","theta":"T=min(1-2t,C-3q/8)",
         "theorem":l+" Lemma 6.4 (second alternative), (6.3), Prop. 5.2, §6.1; "+jr,
         "m_X":cert["pair_gain_X"],"replace":"lower S_pq(q) at L by its lower at T",
         "formula":"int (H(T-t-q,q)-H(L-t-q,q)) dt dq/(t*q); H(R,q)=2 log(R/q-1)/R",
         "checks":["q<(L-t)/3 and q<2L-1<=2T-1", "2t<=1-T", "t3<=q<=(8/3)(C-T)=U(T)-v(T)",
                   "2<= (L-t-q)/q <= (T-t-q)/q <=4", "prefix and residual are in Dwell(T); take interior slack before boxing"]},
        {"id":"triple","g":"d","coordinates":["t","q","w"],
         "polytope":["199/1000<t<1/5","377/2000<q+w<387/2000","102/1000<q<115/1000"],
         "method":"level θ","theta":"T=297/500","theorem":l+" Lemma 6.3 (6.5), Eq. (6.3), Prop. 5.2, §6.1; "+jr,
         "replace":"upper S_pqw(w) at L by its upper at T, with negative sign in M",
         "m_X":cert["triple_gain_X"],
         "formula":"int 2(T-L) dt db dq/[t*q*(b-q)*(L-t-b)*(T-t-b)], b=q+w",
         "checks":["2T-1<b=q+w<U(T)", "2t+b<T and T-b>1/3",
                   "Reserve q,w in bin b. At every h in [0,1/3], bin caps h,T-b-h are nonnegative and one holds t. After each allocation the residual square conditions in Dwell(T-t-b) allow the next prime to fit in one of the two remaining capacities. Lemma 6.3 gives (6.3); use the V3 separated-box coefficient passage with slack.",
                   "0<(L-t-b)/w<(T-t-b)/w<3; use the JR upper plateau"]},
        {"id":"trivial","g":"p","polytope":["17/5<u<=4"],"method":"Buchstab",
         "theorem":"S_u has nonnegative mass","m_X":"take max(0,inner + outer + bv + pair + triple)"},
        {"id":"direct-loss","g":"d","polytope":["Dminus(theta,z)","t>=7/32",
                                              "sigma>1/2","2*sigma+3*t+7/32>2"],
         "method":"lost","theorem":"V3 F1","m_X":"0 incremental; the rollback is booked in outer or bv"},
        {"id":"literal-switch","g":"p","polytope":["mu<t<=z","p divides m","P^-(m)>N^z"],
         "method":"switch→W3","theorem":"marked divisibility and the definition of S_u",
         "m_X":0,"W3_X":0},
    ]
    return {
        "id":"V4-mlb-kappa-exchange","owner":"[B]","g":"d","outcome":None,
        "classification":{"divisor_rows_plus_literal_W3_marginal":"B",
                          "including_new_inequalities_on_switched_products":None,
                          "extremizing_partition":None},
        "domain":{"u":"17/5<u<=4","z":"1/u","C":str(C),"mu":str(MU),"eta":str(ETA),"K":str(K),
                  "t,q,w":"descending log_N exponents of marked sieve primes; p denotes the prime of exponent t",
                  "sigma":"sum of exponents of the modulus, including all marked primes",
                  "units":"m and all charges multiply X. Values of m are limiting coefficients, with every strictly smaller positive coefficient uniform for sufficiently large even N. Levels are approached from below."},
        "pieces":pieces,"accounting":"inner, outer, bv give the base. pair and triple are signed replacements in disjoint t-intervals, priced only by the difference. Their contribution to W3 is zero.",
        "table":rows,"certificates":cert,"joint_divisor_dual":dual,
        "continuum":{
            "g":"d","scheme_argmax":"4","scheme_max_interval":rows[-1]["kappa_scheme_interval"],
            "global_argmax":None,"global_supremum":None,"WZ3_K_at_global_supremum":None,
            "scheme_K_endpoint_interval":bounds(times(2,tuple(map(Q,rows[-1]["kappa_scheme_interval"])))),
            "K_endpoint_bracket_divisor_rows":bounds((2*reached,2*Q(continuum["maximum_interval"][1]))),
            "K_endpoint_bracket_frozen_inner_union":bounds((2*reached,2*Q(continuum["frozen_inner_union_maximum_interval"][1]))),
            "K_attainable_with_strict_margin":"5.72347",
            "strict":"For any uniform K_new below twice the certified lower endpoint, the scheme supplies m>K_new*J(4). The supremal endpoint alone supplies no strict margin.",
            "certificate":"On 1/4<=z<5/17 all scheme gains are constant. The charge density c=2/[z*R(z)] has R<=5/17. Writing j=-dJ/dz gives c/j=2(1-z)/(R*log((1-2z)/z)) >=24/(5 log 2)>K. The scheme ratio m(1/4)/J(4) is <K. Integration gives its maximum at z=1/4, also after zero truncation."},
        "limiting_polytope":{
            "g":"d","family":"r>=1, one intersection per rank; direct distribution estimate",
            "polytope":["0<t_r<...<t_1<=z","2t_1<theta<=C",
                        "s_(j-1)+3t_j<theta for even j<=r",
                        "t_1>=7/32","sigma>1/2","2*sigma+3*t_1+7/32>2"],
            "theorem":"V3 F1; for t>=7/32, 1-2t<=L(t) and t>C/3",
            "method":"lost","m_X":"No direct high-level remainder on this open family; the branch fallback is already charged in outer/bv. Its measure is not a signed loss.",
            "projection":"F1 excludes every supported box of sigma>max(1/2,L(t)) here, independently of t2,t3 and the tail. For mu<t<7/32 the direct ceiling is H(t)=min(C,max(1/2,L(t),1-2t)); if 3t<=C then H=C.",
            "slack":"Hyperplanes may be omitted in the integrals. This exclusion uses the V3 obstruction, with no new covering computation."},
        "switch":{
            "g":"p","method":"switch→W3","polytope":["mu<t<=z","p divides m=N-l","P^-(m)>N^z"],
            "support":"empty","m_X":0,"W3_X":0,
            "identity":"Every marked Buchstab descendant retains p|m; P^-(m)<=p<=N^z. Exchanging the primality test for N-m on a product box keeps this same m. A bound for off-support prime products would price a distinct sum.",
            "joint":"(M+2T)-2(W3+T)=M-2W3. A certificate on the joint functional with a nonzero T requires its own bound before extracting an MLB coefficient for the original M."},
        "upper_bounds":{
            "g":"d","global":"At BV the upper JR coefficient is 2/(1/2)=4 for every requested u. This gives kappa_star<=2/J(u). The table's kappa_star_proved_bracket pairs this with the constructed lower bound.",
            "scope":"joint_divisor_dual supplies a common functional for all original divisor rows, including cross-mark regroupings, and the literal W3,S marginal. An upper certificate for a re-sieved off-support product family must also respect its switched rows.",
            "status":"The unconditional interval for the unrestricted supremum at u=4 straddles K/2; neither the extremizing partition nor its WZ3 endpoint is identified."},
        "missing_estimate":{
            "g":"i","id":"outer-signed-upper","role":"One sufficient estimate for (A) at u=4; the exact optimality obstruction remains open.",
            "polytope":["1/5 < t1 < 1/4","q_i<t1 for all residual prime exponents","sigma<=theta",
                        "residual upper Rosser/Iwaniec support at total level theta=C-delta"],
            "quantifiers":"For every e>0 there exists delta0 in (0,1/100) such that for every 0<delta<delta0 there exists tau0(delta,e)>0 such that for every 0<tau<tau0 there exists N0(delta,tau,e) and the displayed inequality holds for every even N>=N0.",
            "boxes":"P=2^k*N^(1/5), k>=0 and P<N^(1/4); U_P=min(2P,N^(1/4)), D_P=N^(C-delta)/U_P, y_P=D_P^(1/3).",
            "coefficients":"lambda_P_tau^+(e') is the boxed ordinary upper Rosser weight of V3. Set D0=D_P^(1/(1+tau+tau^9)), small cutoff D0^(tau^2), beta level D0^tau, box ratio D_i -> D_i^(1+tau^9), sieve limit y_P. Use the ordinary upper region D_r^+(D0), with odd prefix cube tests, in the sum (5.16) of Lichtman 2109.02851: for each r<=tau^(-2) use (-1)^r/(product of factorials of box multiplicities) times the convolution (5.14)-(5.15) of the r labelled prime-box indicators with the small-prime upper beta weight for r even, lower beta weight for r odd. Mark p carries coefficient +1. The nominal shrink absorbs the last factor D0^(tau+tau^9) and vanishes in the tau limit.",
            "moduli":"d=p*e', p prime, P<p<=U_P, e'<=D_P squarefree, e'|product_{l<y_P} l, (d,N)=1. Thus d<=N^(153/256-delta).",
            "remainder":"E_N(d)=pi(N;d,N)-pi(N)/phi(d)",
            "inequality":"sum_P sum_{P<p<=U_P} sum_{e' as above} lambda_P_tau^+(e') E_N(p*e') <= (1/100+e)*X(N).",
            "use":"In the unmarked lower bound subtract the upper for S(A_p,y_P). Known BV/1.7/(6.3) cells can be removed with their V3 slack. Keep the existing L price from mu to 1/5. The comparison omits both V4 gains. The conditional_margin_after_error_and_KJ interval certifies strict crossing after the full 1/100 charge.",
            "zero_error_cut":"With this same inner mass and the entire remaining tail at C, the greatest starting t that permits crossing is the zero in conditional_cutoff_zero_error (strictly smaller starting t gives positive margin). With starting t=7/32 the remaining margin is conditional_margin_if_cutoff_7_over_32."},
        "certificate_rules":{
            "g":"d","log":"Range-reduce to [1,2], use 16 odd atanh terms and a geometric tail, round ratios out at 10^-16. Stored interval endpoints are rational strings.",
            "inner":"V3 at C uses ell=(1+t)/2 for 0<t<=mu. With bars denoting exp(-gamma) times the JR functions, the frozen coefficient is lim_{h->0} [exp(-gamma)/h-int_h^mu barF((1-t)/(2t)) dt/t^2]. Substitute s=(1-t)/(2t) in this integral and use the cited primitive (s+1)*barf(s+1) and the standard exponential approach to the limit. The result is 2*(s_mu+1)*barf(s_mu+1)-exp(-gamma)=4*log(103/50)-exp(-gamma). This prices the unchanged V3 construction. Bound gamma by H_n-log(n)-1/(2n)+1/(12n^2) and that value minus 1/(120n^4), n=64. Alternating Taylor polynomials of orders 19 and 18 enclose exp(-gamma).",
            "J":"J=integral_z^(1/3) log((1-2t)/t)/(t*(1-t))dt. For each of the log and reciprocal factors the 0th,1st,2nd absolute derivative bounds are (1,10,52) and (11/2,73/4,135), respectively. Midpoint error <=800*(1/3-z)^3/(24*384^2).",
            "gain":"pair uses interval bounds for dH_R(q)/dR in a 20x20 subdivision of a triangle. triple uses positive corner bounds for numerator and denominators in (t,b,q). Decimal readings use separate quadrature. Clipping is applied only after assembling all signed terms.",
            "sources":{"box": "https://arxiv.org/html/2309.08522v1#S6",
                       "weights":"https://arxiv.org/html/2109.02851#S5",
                       "sieve":"https://arxiv.org/html/2109.02851#S2.SS2",
                       "parity_comparison":"https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/",
                       "positive_product_bound":"https://arxiv.org/html/2612.04863v1#S4"},
            "V3":str(V3),"finite_LP_rows_used":0}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if HERE.resolve(strict=True) != HERE or Path(__file__).resolve().parent != HERE:
        raise SystemExit("V4 directory mismatch")
    if OBJECT.is_symlink() or OBJECT.resolve().parent != HERE:
        raise SystemExit("V4 object path mismatch")
    obj = build()
    if args.check:
        stored = json.loads(OBJECT.read_text())
        if obj != stored:
            raise SystemExit("exchange.json replay differs")
        print(json.dumps({"g":"d","rows":len(obj["table"]),"pieces":len(obj["pieces"]),
                          "kappa4_scheme":obj["table"][-1]["kappa_scheme_interval"],
                          "global_supremum":obj["continuum"]["global_supremum"]}))
    elif args.record:
        if OBJECT.exists():
            old = json.loads(OBJECT.read_text())
            if old.get("id") != obj["id"] or old.get("owner") != obj["owner"]:
                raise SystemExit("existing object has a different identity")
        payload = json.dumps(obj,ensure_ascii=False,indent=2)+"\n"
        with NamedTemporaryFile("w", dir=HERE, prefix=".exchange-", encoding="utf-8", delete=False) as out:
            pending = Path(out.name)
            try:
                out.write(payload)
                out.flush()
                pending.chmod(0o644)
                pending.replace(OBJECT)
            finally:
                pending.unlink(missing_ok=True)
    else:
        print(json.dumps(obj,ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
