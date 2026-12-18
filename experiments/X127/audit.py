"""Check A's archived inputs, the new Mac runs and both meanings of R46."""
from pathlib import Path
import json
import math

here = Path(__file__).resolve().parent


def read(name, key):
    return {r[key]: r for r in json.loads((here / name).read_text())}


def audit():
    small = read('../R41/scale.json', 'X')
    scale = read('../R41/scale-big.json', 'X')
    for x in (2**20, 2**23):
        assert all(math.isclose(v, scale[x][k], rel_tol=1e-10)
                   for k, v in small[x].items())
    ratios = [scale[2**e]['ratio'] for e in (25, 27)]
    prior = read('../R46/ledger.json', 'N') | read('../R46/ledger-big.json', 'N')
    prior.update(read('ledger-cut.json', 'N'))
    rows = []
    for n, full in read('ledger-full.json', 'N').items():
        cut = prior[n]
        for key in ('primes', 'goldbach_r', 'no_large_factor', 'total_log',
                    'small_window', 'large_window', 'goldbach_mass'):
            assert math.isclose(full[key], cut[key], rel_tol=1e-12)
        assert math.isclose(full['small_window'] + full['large_window'],
                            full['total_log'], rel_tol=1e-12)
        counts = full['counts']
        assert sum(counts.values()) + full['no_large_factor'] == full['primes']
        assert all(counts.get(k, 0) == v for k, v in cut['counts'].items())
        tail = sum(v for k, v in counts.items() if int(k) > 6)
        name = 'Omega_odd_share_in_large_window'
        rows.append(dict(n=n, tail=tail, cut=cut[name], full=full[name],
                         cut_pass=abs(cut[name] - .5) <= .001,
                         full_pass=abs(full[name] - .5) <= .001))
    before, after = [r for r in json.loads((here / 'farey.json').read_text())
                     if r['kind'] == 'squarefree']
    assert abs(before['lam_min'] - .6598537108783421) < 1e-10
    assert after['Q'] == round(math.sqrt(8192))
    case, = [r for r in rows if r['n'] == 256000000]
    assert case['tail'] == 3920 and not case['cut_pass'] and case['full_pass']
    assert max(ratios) < .5 and after['lam_min'] > .6
    print(json.dumps(dict(ledger=rows, fano=ratios,
                          squarefree_min=after['lam_min']), indent=1))


if __name__ == '__main__':
    audit()
