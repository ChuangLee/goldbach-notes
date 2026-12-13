"""Keep the M34 target and machine fixed. Change only the source of weights."""
import json
from math import log

from build import first, letters, place
from ear import A, H, HERE, contact, shift, tick, walk
from returning import grow
from target import WORLD, prime, sieve


def compare():
    rows = json.loads((HERE / "target.json").read_text())["rows"]
    n, q = rows[0]["N"], rows[0]["q"]
    r, p, key, real, original = rows[0]["pins"]["rest"]
    assert n == p + q*q*r and all(row["pins"]["rest"][2] == key for row in rows)
    primes = sieve(n)
    sites = [t for t in primes if q <= t <= r and prime(n-q*q*t, primes)]
    assert r == next(t for t in sites if t**3 > n-q*q*t)
    g, *_ = grow((HERE / "sound.bin").read_bytes())
    j, _, _, _, c = first(g)
    u, v = letters(j, c)
    left, rail = place(u, sites), walk(H)

    def read(active):
        step = tick(rail, contact(left, place(v, active)))
        return step[shift(A, r-1)] // H

    assert read(sites) == real
    weights, bits = {}, {}
    for source in (65536, 16384):
        name = WORLD.replace("65536", str(source))
        table = json.loads((HERE.parents[1] / "x/rev/pred/worlds" / name).read_text())
        assert table["N"] == source and table["eps"] == 0.1

        def cell(t):
            return ",".join(str(int(table["G"]*log(x)/log(n))) for x in (q, q, t))

        assert cell(r) == key
        weights[source] = table["w"][key]
        bits[source] = read([t for t in sites if table["w"].get(cell(t), 1) > 0])
        assert bits[source] == int(weights[source] == 0)
    assert bits[65536] == original
    return dict(N=n, q=q, r=r, p=p, cell=key, real=real, weights=weights, bits=bits)


if __name__ == "__main__":
    print(json.dumps(compare()))
