"""Replay the emitted readers on distinct states, weighting by actual visit counts."""
import json
import sys
from learn import HERE, HIDDEN, records, words
from machine import Panel
from triad import Vote

def main(data):
    panel=Panel()
    vote=Vote()
    reads=miss=vote_reads=vote_miss=0
    for row,w in zip(data,words(data)):
        n=int(row[76:80].sum())
        if not n:
            continue
        seen=set()
        def fetch(i):
            assert i not in seen and i!=HIDDEN
            seen.add(i)
            return (w>>i)&1
        y=vote.read(fetch)
        vote_miss+=n*(y!=((w>>HIDDEN)&1))
        vote_reads+=n*len(seen)
        seen.clear()
        _,bits=panel.read(fetch)
        reads+=n*len(seen)
        miss+=n*any(((w>>i)&1)!=b for i,b in bits.items())
    score=json.loads((HERE/'panel-test.json').read_text())
    assert reads==sum(score[k]['mix']['reads'] for k in ('24-27','27-28'))
    assert miss==sum(score[k]['mix']['wrong'] for k in ('24-27','27-28'))
    print('panel',reads,miss,'vote',vote_reads,vote_miss)


if __name__=='__main__':
    main(records(sys.argv[1]))
