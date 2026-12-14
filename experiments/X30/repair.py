"""Holdout after the seven-group failure. Keep structural and finite diagnostics separate."""
from math import gcd
from trial import HERE,adjacent,vm,ladder,rectangle,actual,hashlib,json,sys
import panels

raw=(HERE/'repair-plan.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='41d242effff6824fd99617ae7e7035471eb090a5943a7ffb20c06446a6eb1219'
plan=json.loads(raw)
d=plan['width']
args=[d,plan['threshold'],plan['period'],plan['padding']]


def impossible(n,d):
    # x=2k+1 mod 2(d-1). A common divisor with H rules out an entire slot.
    h=gcd(panels.H,2*(d-1))
    return [k for k in range(d-1) if gcd(h,(2*k+1)*(n-2*k-1))>1]


def code(n,mode,w):
    return [['panel',n],[mode,*args],['relabel',w],['seal'],
            ['levels' if mode=='opengrid' else 'chord']]


def sample(source,n,mode,w):
    out=vm.execute(code(n,mode,w),panels=source)
    p=out['report']
    support=out['support']
    if mode=='opengrid':
        assert support['open_floor']>=plan['padding']
        try:
            ladder.path(p)
        except ValueError as exc:
            assert 'adjacent support' in str(exc)
        else:
            raise AssertionError('wrong specialization')
    else:
        lo,hi=out['chord']['interval']
        assert support['dimension']==int(lo<hi)
    a=adjacent.build(source.rows(n),*args,variant=mode).rotate(w)
    assert a.report()==p
    if mode=='ladder':
        for k in impossible(n,d):
            assert p['open'][k+1][k]==0
    alt=a.lift(out['certificate']['residual'])
    assert actual(alt)==out['value']
    x=a.truth()
    both=~a.left_closed&~a.right_closed
    coarse=max(0,int((a.left[both]+a.right[both]).sum())-int(both.sum()))
    blind=ladder.solve(ladder.plain(ladder.forget(p)))['value']
    score=out['value']
    assert blind<=score<=actual(a)
    return dict(n=n,mode=mode,world=w,digest=out['sealed'],raw_floor=out['raw_floor'],
                open_floor=support['open_floor'],dimension=support['dimension'],
                frozen_slots=impossible(n,d) if mode=='ladder' else [],
                signed=score,actual=actual(a),ordinary=blind,coarse=coarse,binary=out['binary'],
                direct=sum(max(0,-z) for row in x for z in row),rectangle=rectangle(x),
                movable=len(support['movable']),separate=min(p['row']+p['col'])>=0)


def run():
    x,y,h=plan['offsets']
    nums=[plan['base']+i for i in range(x,y+1,h)]
    source=panels.Source(max(nums))
    out={}
    for mode in plan['variants']:
        group=[]
        stats={}
        for n in nums:
            triple=[sample(source,n,mode,w) for w in plan['controls']]
            real,rotated,avoid=triple
            assert real['digest']==avoid['digest'] and real['signed']==avoid['signed']
            group.extend(triple)
        for w in plan['controls']:
            part=[r for r in group if r['world']==w]
            stats[w]=dict(sums=len(part),movable=sum(r['movable']>0 for r in part),
                separate=sum(r['separate'] for r in part),
                dimensions=sorted(set(r['dimension'] for r in part)),
                floor=min(r['open_floor'] for r in part),
                wins=sum(r['signed']>max(r['binary'],r['rectangle']) for r in part),
                above_pooled=sum(r['signed']>r['coarse'] for r in part),
                **{k:sum(r[k] for r in part) for k in
                   ('signed','actual','ordinary','coarse','binary','direct','rectangle')})
        out[mode]=dict(rows=group,stats=stats)
    return out


if __name__=='__main__':
    out=run()
    data=(vm.encode(out)+'\n').encode()
    f=HERE/'repair.json'
    if '--write' in sys.argv:
        f.write_bytes(data)
    if data!=f.read_bytes():
        raise ValueError('changed repair')
    for k,v in out.items():
        print(k,v['stats']['real'],v['stats']['right']['movable'])
    print(hashlib.sha256(data).hexdigest())
