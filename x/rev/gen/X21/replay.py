"""Retrospective, with today's operators and no future data per snapshot."""
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'kg'))
from observe import observe


def retrospective():
    old = observe('rev:EV19', at='53b593f', seed='R19', limit=100)
    post = observe('rev:MK20', at='b52a54b', without=['o:MKcenter'])
    union = observe('rev:MN50', at='be4cc7e', seed='R19')
    assert old['tree_round'] == 17 and 'X20' not in json.dumps(old)
    assert old['routes']['top'][0] == ['o:EVcenter',4]
    assert old['finite']['pooled_collision']
    assert post['routes']['samples'] == [['o:MKan7','o:MKlambda','o:MKmove']]
    hits = [row['files'] for row in old['hypotheses']['contacts']]
    return dict(mode='retrospective, present operators, historical records, no fitted probabilities',
                pre=dict(commit=old['snapshot'], top=old['routes']['top'][:2],
                         contacts=hits, trials=old['finite'],
                         anchors={k:old['hypotheses']['actions'][k] for k in ('degree','mark','sf')}),
                post=dict(commit=post['snapshot'], blocked=post['routes']['without'],
                          survivors=post['routes']['samples']),
                later=dict(commit=union['snapshot'], contacts=union['hypotheses']['contacts']))


if __name__=='__main__':
    print(json.dumps(retrospective(), ensure_ascii=False,indent=2))
