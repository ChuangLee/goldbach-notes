"""Assemble exact lower bounds from disjoint differences of upper and lower sieves."""
from pathlib import Path
import json
import sys
from bounds import Q, Audit, K, below, above, x22
from third import transition


def data(path):
    def rows(s):
        out=[]
        for l in (path/(s+'.jsonl')).read_text().splitlines():
            a=json.loads(l)
            assert a['charged']==sum(n for _,n,_ in a['slots'])
            assert a['units']==sum(w for _,_,w in a['slots'])
            assert a['scale']==10**17 and 0<a['charged']<=a['visited']
            out.append(a)
        return out
    old=json.loads((path/'third.json').read_text())
    a=Audit()
    u=Q(199,50)
    t=1/u
    gain=Q(old['integrated'][-1]['units'],a.g.unit)
    baseline=Q(transition(a,gain)['all_lower'])
    A3=a.shape(u)[1][1]
    assert baseline==Q(old['transition']['all_lower'])
    def fee(beta):
        assert t<beta<Q(1,2)
        return K*(A3+x22.log_interval(beta*(1-t)/(t*(1-beta)))[1])
    fourth,fifth=rows('fourth'),rows('fifth')
    def profit(item,two=False):
        return Q(sum(w for s,n,w in item['slots'] if not two or s in ('14','24')),item['scale'])
    def case(g):
        total=baseline+g
        def one(b):
            b=Q(b)
            return dict(beta=str(b),cost_upper=above(fee(b)),gap_lower=below(total-fee(b)))
        return dict(extra=below(g),total=below(total),tests=[one(b) for b in
          ('3/11','.2729','.273','.2731','.27315','.2732','.2733')])
    small=profit(fourth[2],True)
    four=profit(fourth[-1])
    both=four+profit(fifth[-1])
    assert baseline+small>fee(Q(3,11))
    assert baseline+four>fee(Q('.273'))
    assert fee(Q('.2731'))<baseline+both<fee(Q('.2732'))
    return dict(t=str(t),after_third=below(baseline),small_n=fourth[2]['n'],only_14_24=case(small),
               fourth_n=fourth[-1]['n'],four=case(four),
               fifth_n=fifth[-1]['n'],five=case(both))


if __name__=='__main__':
    print(json.dumps(data(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent),indent=2))
