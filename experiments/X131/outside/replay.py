"""X131 outside. Run with Python's standard library. Print one JSON record."""
import cmath
import json
import math
from fractions import Fraction as F
from pathlib import Path

TAU = math.tau
HERE = Path(__file__).resolve().parent


def traffic():
    data = json.loads((HERE / "observations.json").read_text())
    rows = []
    for trial in data["uncontrolled_wave_intervals"]:
        n, L = trial["vehicles"], data["circumference_m"]
        t = trial["to_s"] - trial["from_s"]
        v = F(trial["throughput_vehicles_per_h"] * L, 3600 * n)
        b = F(trial["wave_m_per_s"])
        def crossing_interval(speed):
            centre = n * (v - speed) * t / L
            return [math.floor(centre - n) + 1, math.ceil(centre + n) - 1]
        rows.append(dict(name=trial["name"], vehicle_speed=float(v),
                         observer_speed=float(b), elapsed=t,
                         centre=float(n * (v-b) * t/L),
                         crossing_bounds=crossing_interval(b),
                         fixed_observer_bounds=crossing_interval(0)))
    assert [r["crossing_bounds"][0] for r in rows] == [38, 48, 51]
    return rows


def interface(r, s, ratio):
    # h = 2 rho, U = 3 - rho. With lambda = 1, ratio = exp(-t).
    # ratio = 1 is also the entire unrelaxed history.
    speed, a = 3 - (r+s), r*s*ratio
    records = []
    for sign in (-1, 1):
        mass, momentum = [], []
        for rho in (r, s):
            u = 3-rho + sign*a/rho
            # The time derivative of each plateau matches the source term.
            assert -sign*a/rho == 3-rho-u
            mass.append(rho*(u-speed))
            momentum.append(rho*(u-speed)*(u+2*rho))
        assert mass[0] == mass[1]
        records.append(momentum[1]-momentum[0])
    assert records[0] == records[1] == (s-r)*r*s*(1-ratio**2)
    return dict(densities=[str(r), str(s)], ratio=str(ratio),
                speed=str(speed), both_defects=list(map(str, records)))


def smooth_traffic_kick():
    # Compute C'' via j_t, using the original smooth velocity equation.
    lam, cells = .8, 128
    p, naive, correction = 0., 0., 0.
    for i in range(cells):
        x = i*TAU/cells
        s, c = math.sin(x), math.cos(x)
        s2, c2 = math.sin(2*x), math.cos(2*x)
        rho, rx = 2+.2*s2+.5*c, .4*c2-.5*s
        u, ux = 2+.4*c2, -.8*s2
        p += rho*u
        correction += 2*rho**2*s*s + lam*rho*c*s
        for sign in (-1, 1):
            v, vx = u+sign*c, ux-sign*s
            rt = -rx*v-rho*vx
            vt = (2*rho-v)*vx + lam*(3-rho-v)
            C2 = -s*(rt*v+rho*vt)
            S1 = s2*rt
            naive += -sign*C2/2-S1/4
    x, y, z = [v/cells for v in (p, naive, correction)]
    assert abs(x-y-z)<1e-12
    return dict(normalization="dx/(2 pi)", true=x, raw=y, correction=z, recovered=y+z)


def gates():
    # Support of a smooth compact pulse on the unit circle.
    out = []
    for r, ell in [(F(1,8),F(5,8)),(F(1,4),F(1,4)),(F(5,8),F(1,8))]:
        zeros = []
        for i in range(32):
            t = F(i,32)
            def empty(x):
                return all(min((x-sign*t)%1, (sign*t-x)%1)>=F(1,8) for sign in (-1,1))
            mask = sum((1<<k) for k,x in enumerate((F(0), F(1,2))) if empty(x))
            assert mask
            zeros.append(str(mask))
        out.append(dict(weights=[str(r),str(ell),str(1-r-ell)], rotation=str(r-ell),
                        empty_door_bitmask="".join(zeros)))
    assert len({r["empty_door_bitmask"] for r in out})==1
    return out


def harmonic(a, b, q):
    """Fourier coefficient of a times conjugate b."""
    return sum(a.get(k+q, 0)*v.conjugate() for k,v in b.items())


def density_modes(a, time):
    a = free(a, time)
    return [harmonic(a, a, q) for q in range(12)]


def free(a, t):
    return {k:v*cmath.exp(-.5j*k*k*t) for k,v in a.items()}


def multiply(a, b):
    out = {}
    for k,v in a.items():
        for r,w in b.items():
            out[k+r] = out.get(k+r, 0)+v*w
    return out


def mask(alpha, angle=0, frequency=1):
    """Exp(i alpha sin(frequency*x-angle)) via powers of a two-term polynomial."""
    u = alpha*cmath.exp(-1j*angle)/2
    step = {frequency:u, -frequency:-u.conjugate()}
    m = term = {0:1}
    m = dict(m)
    for k in range(1,23):
        term = {n:v/k for n,v in multiply(term, step).items()}
        for n,v in term.items():
            m[n] = m.get(n,0)+v
    return m


def quantum_kick(a):
    # Analytic time derivatives from the Schrodinger equation. Same potential.
    potential = {0:3, 1:complex(.6,.4), -1:complex(.6,-.4), 3:.25, -3:.25}
    def dt(a):
        u = multiply(a,potential)
        return {k:-1j*(v+k*k*.5*a.get(k,0)) for k,v in u.items()}
    terms = []
    for sign in (-1,1):
        b = multiply(a,mask(sign))
        c = dt(b)
        d = dt(c)
        C2 = (harmonic(d,b,1)+2*harmonic(c,c,1)+harmonic(b,d,1)).real
        S1 = -(harmonic(c,b,2)+harmonic(b,c,2)).imag
        terms.append((C2,S1))
    (c0,s0),(c1,s1) = terms
    norm = sum(abs(v)**2 for v in a.values())
    p = sum(k*abs(v)**2 for k,v in a.items())/norm
    recovered = (-(c1-c0)/2-(s1+s0)/4)/norm
    assert abs(p-recovered)<1e-11
    return dict(momentum=p, first_term=-(c1-c0)/(2*norm), estimate=recovered)


def bessel(k,x):
    if k<0:
        return (-1)**k*bessel(-k,x)
    v = (x/2)**k/math.factorial(k)
    total = v
    for j in range(1,25):
        v *= -(x/2)**2/(j*(j+k))
        total += v
    return total


def clock():
    a, alpha, t = {0:1, 2:1, 5:.25j}, .6, TAU*(math.sqrt(5)-1)/2
    b = {k+7:v for k,v in a.items()}
    even_plus, even_minus = {0:1,1:1}, {0:1,1:-1}
    errs, clock7, irr, parity, repaired, repaired_sensor = [], [], [], [], [], []
    probes = [(1,0), (3,2), (4,3), (2,5)]
    scan = {pair:[] for pair in probes}
    for l in range(64):
        theta = TAU*l/64
        m = mask(alpha,theta)
        u, v = multiply(a,m), multiply(b,m)
        for t0, net in [(TAU/7,clock7), (t,irr)]:
            net.extend(abs(x-y) for x,y in zip(density_modes(u,t0),density_modes(v,t0)))
        y = density_modes(u,t)
        for q,p in probes:
            scan[q,p].append(y[q]*cmath.exp(1j*(q-p)*theta))
        for r, sensors, net in [(2,[2,4,6],parity),(1,[2,4,6],repaired),(2,[1,3,5],repaired_sensor)]:
            mr = mask(alpha,theta,r)
            h,k = [density_modes(multiply(w,mr),t) for w in (even_plus,even_minus)]
            net.extend(abs(h[q]-k[q]) for q in sensors)
    reconstructed = []
    for q,p in probes:
        s,k = q*t,q-p
        g = (-1j)**k*cmath.exp(-.5j*k*s)*bessel(k,2*alpha*math.sin(s/2))
        value = sum(scan[q,p])/64*cmath.exp(-.5j*q*s)/g
        direct = harmonic({n:w*cmath.exp(-1j*n*s) for n,w in a.items()}, a, p)
        errs.append(abs(value-direct))
        reconstructed.append(dict(q=q,p=p,multiplier=abs(g),error=errs[-1]))
    assert max(errs)<1e-10 and max(clock7)<1e-10 and max(irr)>.1
    assert max(parity)<1e-12 and min(max(repaired),max(repaired_sensor))>.1
    return dict(theta_grid=64, coefficients=reconstructed, shift7_rational=max(clock7),
                shift7_irrational=max(irr), even_sensor_even_mask=max(parity),
                restore_mask_frequency_1=max(repaired), allow_odd_sensor=max(repaired_sensor),
                amplitude=alpha, time=t)


def replay():
    a,b = {-1:2,3:1},{-1:1,3:2}
    passive = max(abs(x-y) for t in (0,.4,1.3,1.7)
                  for x,y in zip(density_modes(a,t),density_modes(b,t)))
    assert passive<1e-12
    return dict(traffic=traffic(), void=gates(),
                shock=[interface(F(1),s,ratio) for s in (F(1,2),F(1,3)) for ratio in (F(1),F(1,2))],
                smooth_ARZ=smooth_traffic_kick(), passive_density_max_error=passive,
                active_wave=[quantum_kick(u) for u in (a,b,{0:1,2:1,5:.25j})], clock=clock())


if __name__=="__main__":
    print(json.dumps(replay(),indent=2,ensure_ascii=False))
