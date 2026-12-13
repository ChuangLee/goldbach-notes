"""Read A's new point weights with the unchanged M46 rule."""
import json
from machine import BASE, RULE, book, fiber, records, sieve
from joint import read

path = BASE.parents[1]/'x/rev/gen/R12/world_R_14.json'
world = json.loads(path.read_text())
n = world['N']
scale = 100000
weights = {m: round(w*scale) for m, w in zip(world['m'], world['w'], strict=True)}
least = sieve(n)
sample = list(records(n, least))
ms = [m for m, *_ in sample]
third = {m for m, factors, left, _ in sample if not left and len(factors) == 3}
assert len(ms) == len(weights) and set(ms) == set(weights)
data = list(fiber(n, least, book(n, least), RULE))
unit = sum(not left for _, _, left, _ in sample)
out = {}
for name in ['real', path.stem]:
    packet = [0]*6
    direct = add = 0
    for m, (_, pulse, target) in zip(ms, data, strict=True):
        w = scale if name == 'real' else weights[m]
        lo, hi = read(RULE, pulse)
        assert lo <= RULE['unit']*target <= hi and w >= 0
        for j, x in enumerate(pulse):
            packet[j] += w*x
        direct += w*target
        if m in third:
            add += 2*w
    out[name] = dict(packet=[x/scale for x in packet], direct=direct/scale,
                     bracket=[round(x/(scale*RULE['unit']), 6) for x in read(RULE, packet)],
                     twice_C3=add/scale, R12_ratio=round((direct+add)/(unit*scale), 7))
assert abs(out[path.stem]['R12_ratio']-world['val']) < 0.00001
print(json.dumps(dict(N=n, real_M=unit, readings=out), indent=2))
