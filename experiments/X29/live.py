"""Evaluate the CURRENT agenda separately from the frozen X29 split."""
from contextlib import closing
from frames import atlas,memory,pulse
from research import portfolio


def scan():
    tasks = portfolio()
    n = complete = projected = 0
    failures = []
    with closing(atlas.connect()) as db:
        for name in tasks:
            s = memory.state(db,name)
            pulse.verify(s)
            ids = s['header']['observations']
            if not ids:
                continue
            for role in ['lead',*pulse.ROLES]:
                h,order,keys = pulse.layout(db,name,role)
                g = memory.request(h,order,keys,ids)['groups']
                need = {k for a in ('core','move','read','tool') for k in g[a]}
                v = pulse.frame(db,name,role)
                pulse.verify(v)
                assert memory.size(v)<=h['limit']
                seen = set(ids)&v['cards'].keys()
                assert not seen or seen==set(ids)
                if not seen:
                    assert set(v['header']['observations']['missing'])==set(ids)
                if 'measurement_base' in v['header']:
                    projected += 1
                    readings = memory.readings(v)
                    for k in ids:
                        card = s['cards'][k]
                        expected = dict(card['measure'],scope=card['guard'])
                        assert all(pulse.encode(x)==pulse.encode(expected[a]) for a,x in readings[k].items())
                missing = sorted(need-v['cards'].keys())
                n += 1
                complete += not missing
                if missing:
                    failures.append([name,role,missing])
    return dict(tasks=len(tasks),measured_frames=n,complete=complete,projected=projected,missing=failures)


if __name__=='__main__':
    print(pulse.encode(scan()))
