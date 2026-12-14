"""Replay the retired empty-cue inference, in this experiment only."""
from unittest.mock import patch
import history_test
import pack_test
from snap import briefing,emit,snap,read


original=briefing.Index.anchors


def before_fix(idx,actions):
    catalog,(all_,direct,possible)=original(idx,actions)
    for dropped,ids in catalog.get('restore',[]):
        if len(dropped)==len(set(actions)):
            for k in ids:
                possible.update(idx.task_rows[k][1]-direct-all_)
    return catalog,(all_,direct,possible)


def compare():
    idx=snap(read('plan')['base']).index()
    outside=[]
    for k in sorted(idx.actions):
        raw=[set().union(*fn(idx,[k])[1]) for fn in (before_fix,original)]
        assert raw[1]<=raw[0]
        if raw[1]!=raw[0]:
            assert not any(k in t for t,e in idx.task_rows.values())
            outside.append([k,*map(len,raw)])
    old,new=[read('temporal'+tag) for tag in ('','-active')]
    assert len(old['records'])==len(new['records'])
    for a,b in zip(old['records'],new['records']):
        assert all(a[k]==b[k] for k in a if k not in ('blind','given'))
    total=[sum(r[t] for r in outside) for t in (1,2)]
    print(len(outside),total)
    emit('change',dict(actions=outside,exposures=total))


if __name__=='__main__':
    with patch.object(briefing.Index,'anchors',before_fix):
        history_test.run('')
        pack_test.run('')
    compare()
