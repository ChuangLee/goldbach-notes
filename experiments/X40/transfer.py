"""One carrier for decision menus, real switches, route obligations and common sums."""
from pathlib import Path
import json,subprocess,sys
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path[:0]=[str(ROOT/'x/kg'),str(HERE.parent/'M39')]
import higher as h
import observer
import loom
from read import counts,flip


def doc(k):
    return json.loads((HERE.parent/(k+'.json')).read_text())


def buttons():
    n,prime,pairs=loom.weave()
    old,words=loom.load(HERE.parent/'M39/words.bin')
    index={tuple(w):i for i,w in enumerate(words)}
    assert n==old
    names=[str(index[tuple(w)]) for pair in pairs[:2] for w in pair]
    targets=doc('M39/result')['protected']['targets']
    before=counts(prime,targets)
    changes=[]
    for i in range(16):
        after=counts(flip(prime,[x for j,k in enumerate(names) if i>>j&1 for x in words[int(k)]]),targets)
        assert after[1:]==before[1:]
        changes.append(before[0]-after[0])
    table=dict(ports=names,values=[int(d>0) for d in changes])
    return dict(ports=names,n=n,loss=changes,table=table,law=h.infer(table))


def smallest_gluing():
    # One input cannot glue distinct children. Try the two nonconstant
    # binary rules depending on both inputs, with one port per child.
    actions={'0':h.law([['x']]),'1':h.law([['x']])}
    for family in ([['0'],['1']],[['0','1']]):
        outer=h.law(family)
        fresh=h.substitute(outer,actions,'fresh')
        shared=h.substitute(outer,actions)
        if h.width(fresh)!=h.width(shared):
            return dict(outer=outer,children=actions,free=fresh,real=shared)
    raise AssertionError('no two-child collision')


def panel(r):
    f=r['two']['law']
    assert r['two']['all_minimal']
    p=f['ports']
    # Two questions, one fixed table. Only the slot order changes.
    d={p[0]:p[1],p[1]:p[0]}
    perm=lambda s:{d.get(a,a) for a in s}
    second=h.law([perm(s) for s in f['minimal']],p)
    both=h.law([set(s)&perm(s) for s in f['minimal']],p)
    independent=h.substitute(h.law([['a','b']]),dict(a=f,b=second),'across')
    assert all(h.evaluate(independent,s) for s in both['minimal'])
    piece=next((s for s in independent['minimal'] if not h.evaluate(both,s)),None)
    return dict(x=r['x'],permutation=d,free=h.report(independent),same=h.report(both),separates=piece)


def run():
    worlds=doc('X42/tables')
    switches=buttons()
    menus=doc('X36/decision-input')
    # Keep the proof obligations at the pre-test tree. Live changes belong
    # to 'think laws', not the 52-law test.
    rev=doc('X40/entry')['base']
    def raw(path):
        return subprocess.check_output(['git','show',rev+':'+path],cwd=ROOT)
    tree={r['id']:r for r in map(json.loads,raw('x/rev/tree.jsonl').splitlines())}
    cuts=list(map(json.loads,raw('x/rev/cuts.jsonl').splitlines()))
    routes=observer.branches((json.loads(raw('x/kg/model.json')),tree,cuts))
    roots=[p for rows in routes.values() for p in rows]
    sample={k:h.convert(v) for k,v in menus.items()}
    sample.update({k:h.law(v) for k,v in routes.items() if v})
    sample.update(root=h.law(roots),buttons=switches['law'])
    for r in worlds:
        sample['b'+str(r['x'])]=r['two']['law']
    for r in doc('X42/matching'):
        sample['a'+str(r['x'])]=r['law']
    recorded={k:h.report(f) for k,f in sample.items()}
    # Check every transfer pair. The held-out data verified exact port sets,
    # these application checks verify the induced scalar recurrence.
    tests=0
    cache={}
    for i,u in recorded.items():
        for j,v in recorded.items():
            key=u['width'],j
            if key not in cache:
                cache[key]=h.report(h.exchange(sample[i],sample[j]))
            z=cache[key]
            d=u['width']
            assert z['rho']==(None if v['rho'] is None else (v['rho']+d-1)//d)
            assert z['always']==v['always']
            tests+=1
    p=panel(worlds[0])
    print('forms',len(recorded),'pairs',tests,'distinct',len(cache),'glued',p)
    return dict(switches=switches,identification=smallest_gluing(),scans=recorded,
                pairs=tests,distinct=len(cache),alignment=[panel(w) for w in worlds])


if __name__=='__main__':
    r=run()
    raw=json.dumps(r,sort_keys=True,separators=(',',':'))+'\n'
    dst=HERE/'transfer.json'
    if '--check' in sys.argv:
        assert raw==dst.read_text()
    else:
        dst.write_text(raw)
