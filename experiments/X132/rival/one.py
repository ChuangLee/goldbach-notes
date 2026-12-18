"""Exact checks for the one-frequency input and its signed winding tests."""
from fractions import Fraction as F
import json


def times(x, y, D):
    return x[0]*y[0]+D*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def congruent_unit(a, D, modulus):
    assert a[0]**2-D*a[1]**2 == 1
    x = (1, 0)
    for power in range(1, 100):
        x = times(x, a, D)
        if x[0] % modulus == 1 and x[1] % modulus == 0:
            return power, x
    raise AssertionError("The fixed example exceeded its unit-power search.")


def trial(s, unit, grow_seed, samples, sites):
    D = (s*s-1)*(s*s-9)
    delta = F(2*s, s*s-3)
    assert 1-delta**2 == F(D, (s*s-3)**2)
    seed = s*s+3, 1
    if grow_seed:
        seed = times(seed, congruent_unit(unit, D, 8)[1], D)
    p0 = seed[1]
    modulus = 4*(p0+1)
    power, step = congruent_unit(unit, D, modulus)
    eta = F(-1, modulus)
    data = {"s": s, "D": D, "delta": str(delta), "seed": seed,
            "eta0_and_eta1": str(eta), "unit": unit, "power": power,
            "step": step, "inputs": [], "checks": 0}
    point = seed
    for _ in range(samples):
        point = times(point, step, D)
        L, p = point
        assert L**2-D*p**2 == 16*s*s
        assert p % 8 == 1 and (p-p0) % modulus == 0
        lam = F(4*s, L)
        assert 0 < lam < delta < 1
        assert 1-lam**2 == D*F(p, L)**2
        assert delta**2*(1-lam**2) == F(p*p, 4)*lam**2*(1-delta**2)
        c_over_root_D = (lam-delta)/(F(4*s, p)-2*s)
        h = F(2-p, 4)
        assert h*c_over_root_D == (1-delta/lam)*F(p, 2*L)
        signs = []
        untwisted = 0
        for k0 in [1, -1]:
            for k1 in [p, -p]:
                for hz in [h, -h]:
                    r = hz+eta*(k0+k1)
                    if r.denominator == 1:
                        signs.append((k0, k1//p, int(hz/h), int(r)))
                    untwisted += int(hz.denominator == 1)
        assert untwisted == 0 and len(signs) == 2
        assert signs[0][:3] == (1, 1, 1) and signs[1] == tuple(-v for v in signs[0])
        energies, wrong_h, wrong_k0, wrong_k1 = set(), set(), set(), set()
        for u in sites:
            R, G = 1+lam*u, 1+delta*u
            P = G*(-lam*u/(2*R) - lam**2*(1-u*u)/(4*R**2))
            P += delta*lam*(1-u*u)/(2*R)
            c2 = D*c_over_root_D**2
            axial = h*h*c2/(G*R**2)
            result = P-axial
            expected = (-1+2*delta/lam)/4 - 3*delta*u/4 - (1-delta**2)*p*p/(16*G)
            assert result == expected
            B00 = 1-3*delta*u/4
            B11 = 1-(1-delta**2)*(1/G-1)/16
            assert B00 > 0 and B11 > 0
            E2 = B00+p*p*B11+axial-P
            assert E2 == 1+p*p+(1-delta**2)*p*p/16+(1-2*delta/lam)/4
            energies.add(E2)
            wrong_h.add(E2+((h+1)**2-h**2)*c2/(G*R**2))
            wrong_k0.add(E2+3*B00)
            wrong_k1.add(E2+(2*p+1)*B11)
            data["checks"] += 1
        sizes = list(map(len, [energies, wrong_h, wrong_k0, wrong_k1]))
        assert sizes[0] == 1 and min(sizes[1:]) > 1
        data["inputs"].append({"lambda": str(lam), "p": p,
                               "signed_integer_z": signs, "untwisted": untwisted,
                               "energy_counts_original_h_k0_k1": sizes})
    return data


def main():
    sites = [F(i, 7) for i in range(-7, 8)]
    transfer = [F(i, 11) for i in [-11, -9, -4, 1, 7, 11]]
    print(json.dumps({"original": trial(4, (41, 4), True, 3, sites),
                      "transfer": trial(5, (4801, 245), False, 2, transfer)},
                     ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
