"""Rejoin the blind readout and the experimental terminal moves."""
from pathlib import Path
import json
import sys


def meet(loom, trace, front):
    ports = loom['ports']
    blocks = [[i for i, x in enumerate(ports) if x >= 0 and x//2 == tag//2]
              for tag in [trace['rare'], trace['partner']]]
    first = trace['reads'][0]['field']
    predicted = [i for i in front['choices'] if first[i] != '.']
    observed = [i for i, delta in zip(front['choices'], front['solos']) if delta]
    assert observed == predicted
    body = sorted(blocks[0]+blocks[1])
    assert front['outside'] == body and all(t == body for t in front['solos'] if t)
    other = trace['reads'][3]['field']
    assert all(other[i] == y and first[i] in '+-' and first[i] != y
               for i, y in zip(body, front['echo'], strict=True))
    assert all(other[i] == b for i, b in enumerate(loom['base']) if i not in body)
    print(dict(rare=trace['rare'], partner=trace['partner'], blocks=list(map(len, blocks)),
               predicted=predicted, opposite=len(body), sectors=trace['sectors'],
               written=[r['changed'] for r in trace['reads']]))


if __name__ == '__main__':
    meet(*(json.loads(Path(p).read_text()) for p in sys.argv[1:]))
