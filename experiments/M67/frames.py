"""Fixed cost vectors from the X29 allocator, collected before changing selection."""
from contextlib import closing
import sys
from model import ROOT, dump, read
sys.path.insert(0,str(ROOT/'x/kg'))
import atlas, pulse, memory, measure


def freeze():
    # Capture both full and projected costs, never the result of choosing a new priority.
    costs,items = {},[]
    with closing(atlas.connect()) as db:
        active = dict(measure.active(db))
        for row in atlas.records('x/kg/controls.jsonl'):
            task = row['task']
            for role in ['lead',*pulse.ROLES]:
                h,order,keys = pulse.layout(db,task,role)
                h.pop('controls',None)
                rows = {k:measure.check(active[k]) for k in keys if k in active}
                spec = memory.request(h,order,keys,list(rows))
                common = {}
                for area in (('target','domain') if rows else ()):
                    sample = next(iter(rows.values()))[area]
                    common[area] = {k:x for k,x in sample.items() if all(
                        k in m[area] and pulse.encode(m[area][k])==pulse.encode(x) for m in rows.values())}
                short = {}
                for k in dict.fromkeys(order+sum(spec['groups'].values(),[])):
                    card = pulse.evidence(db,k)
                    costs[k] = memory.cost(k,card)
                    if k in rows:
                        m = rows[k]
                        delta = [{a:b for a,b in m[z].items() if a not in common[z]} for z in ('target','domain')]
                        short[k] = memory.cost(k,[card[0],card[1],[m['metric'],m['value'],*delta,card[2][3]]])
                fetch = lambda k:pulse.evidence(db,k)
                guard = memory.common_guard(row['ids'],fetch)
                small = {k:memory.cost(k,memory.control_card(k,fetch(k),guard)) for k in row['ids']}
                items.append(dict(spec=spec,ids=row['ids'],compact=short,common=common,
                                  control_cost=small,guard=guard))
    return dict(costs=costs,items=items)


def trial(item,costs,limit,mode):
    spec = item['spec']
    h = dict(spec['header'],limit=limit)
    g = spec['groups']
    ids = set(item['ids'])
    core = set(g['core']+g['read']+g['move']+g['tool'])
    required = core.copy()
    if mode!='old':
        h['controls'] = item['ids']
        required |= ids

    def pack(cost,h):
        head,chosen = memory.choose(dict(spec,header=h),cost.__getitem__,
                                    memory.POLICY if g['read'] else 'legacy')
        size = memory.size(memory.envelope(head,{}))+sum(cost[k] for k in chosen)-bool(chosen)
        assert size<=limit
        ks = set(chosen)
        for key,entries in (('observations',g['read']),('controls',ids)):
            if key in head:
                assert bool(ks.intersection(entries))==head[key]['complete']==(set(entries)<=ks)
        return ks,size

    ks,size = pack(costs,h)
    if not required<=ks and (g['read'] or mode!='old'):
        c = costs|item['compact']
        if item['common']:
            h['measurement_base'] = item['common']
        if mode=='factored':
            c.update(item['control_cost'])
            if item['guard']:
                h['control_scope'] = item['guard']
        small,n = pack(c,h)
        if required<=small:
            ks,size = small,n
    return [int(core<=ks),int(ids<=ks),int(bool(ids & ks) and not ids<=ks),size]


def replay():
    frozen = read('costs')
    out = {}
    for limit in (3072,4096,6144):
        for mode in ('old','group','factored'):
            rows = [trial(i,frozen['costs'],limit,mode) for i in frozen['items']]
            core,complete,partial,size = zip(*rows)
            out[f'{limit}-{mode}'] = dict(core=sum(core),complete=sum(complete),
                partial=sum(partial),max_bytes=max(size),
                both=sum(x*y for x,y in zip(core,complete)),frames=len(rows))
    return out


if __name__=='__main__':
    print(dump(freeze() if '--freeze' in sys.argv else replay()))
