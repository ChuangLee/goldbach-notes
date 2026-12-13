"""One cross-channel coincidence, with two independent readings of its cost."""
from math import comb
import json
from pathlib import Path


def compile_rule(ranks, least, most):
    # Every complete nonempty face has zero response, including its empty subface.
    code = [1]
    for i in range(1, ranks + 1):
        code.append(-sum(comb(i, j)*c for j, c in enumerate(code)))
    # Seek bounds from U(1-D) + a U(U-1) + b U k. Only the two innermost
    # nonzero signed amplitudes are needed when the quadratic opens outwards.
    unit = 2*least
    def choose(direction):
        for b in range(0, direction*unit+direction, direction):
            for a in range(0, direction*(most*unit+1), direction):
                if all(direction*u*(unit*(1-d)+a*(u-1)+b*k) >= 0
                       for u in (-1, 1) for d in (0, 1) for k in (least, most)):
                    return [a, b]
        raise ValueError('no bracket')
    return dict(code=code, band=[least, most], unit=unit,
                lower=choose(-1), upper=choose(1))


def observe(rule, faces, d):
    # The first five entries use at most one side. Only the last joins the sides.
    u = sum(x*y for x, y in zip(rule['code'], faces, strict=True))
    k = faces[1]
    return (1, u, d, u*(u-1), u*k, u*d)


def read(rule, packet):
    mass, u, d, self_hit, marked, together = packet
    unit = rule['unit']
    def score(side):
        a, b = rule[side]
        return unit*(u-together) + a*self_hit + b*marked
    return score('lower'), score('upper')


def display(rule, entry):
    total = entry['scale']
    result = []
    for packet in entry['packets']:
        mass, u, d, _, _, together = packet
        # Replace the shared sample by independent draws with the same marginals.
        change = (mass*together-u*d)/(mass*total)
        bounds = [x/(total*rule['unit']) for x in read(rule, packet)]
        result.append(dict(bracket=[round(x, 7) for x in bounds],
                           excess=round(change, 7),
                           independent=[round(x+change, 7) for x in bounds]))
    return result


if __name__ == '__main__':
    data = json.loads(Path(__file__).with_suffix('.json').read_text())
    rule = data['rule']
    print('move', [[v/rule['unit'] for v in read(rule, p)] for p in data['move']])
    for key, entry in data['readings'].items():
        print(key, [v['bracket'] for v in display(rule, entry)])
