"""Grow two hidden ternary relations inside the M18 symbol that lost one port."""
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'M18'))
from dual import graph


def build():
    m17 = HERE.parent / 'M17'
    m18 = HERE.parent / 'M18'
    book = json.loads((m17 / 'loop.json').read_text())
    edit = json.loads((m18 / 'splice.json').read_text())
    loom = json.loads((m18 / 'loom.json').read_text())
    core = [e for e in book['core'] if e not in edit['remove']] + [edit['insert']]
    hole, = [i for changes in edit['delta'].values() for i, _, _ in changes]
    ports = loom['ports']
    h = graph(len(ports), core)
    face = ports[hole]
    left = [i for i, t in enumerate(ports) if t == face]
    right = [i for i, t in enumerate(ports) if t == face ^ 1]
    sites = set(left + right)
    edges = [e for e in core if not set(e) <= sites]

    def exposed(i):
        return any(j not in sites for j in h[i])

    # Preserve all external contacts. Use four hubs to carry the old phase.
    hubs = [i for i in left if exposed(i)]
    hubs += [i for i in left if not exposed(i) and i != hole][:4-len(hubs)]
    rim = [i for i in right if exposed(i)]
    inner = [i for i in right if not exposed(i)]
    for k, u in enumerate(rim):
        edges.append([u, hubs[k % 4]])
        if k < 4:
            edges.append([u, hubs[(k+1) % 4]])
    for k, u in enumerate(inner[10:]):
        edges.extend([[hubs[k], u], [hubs[k+2], u]])

    # Three inputs with copies, then two inputs with complementary copies.
    # The old hole is a copy of the third input.
    z = [i for i in left if i not in hubs]
    inputs = z[:6:2] + z[6:8]
    copies = z[1:6:2]
    assert len(z) == 10 and len(inner) == 12 and copies[2] == hole
    for u, a in zip(inputs, rim):
        edges.append([u, a])
    for k, leaf in enumerate(copies):
        for w in inner[2*k:2*k+2]:
            edges.extend([[inputs[k], w], [leaf, w]])
            if k:
                edges.append([z[7+k], w])
    for k in (0, 1):
        edges.extend([[inputs[3+k], inner[6+k]], [inputs[3+k], inner[8+k]]])
    edges.append([copies[0], inner[6]])

    # Two simultaneous exchanges keep the original degree of each port
    # across the variants. Their duplicated contacts keep the binary rules.
    switches = []
    for side in (0, 1):
        add = []
        for k in (0, 1):
            add.append([copies[1+(k ^ side)], inner[6+k]])
            add.append([z[8+(k ^ side ^ 1)], inner[8+k]])
        switches.append(add)
    return dict(n=len(ports), hole=hole, symbol=face, sites=sorted(sites),
                core=edges, switches=switches, inputs=inputs, copies=copies,
                buttons=edit['buttons'], limits=book['limits'])


if __name__ == '__main__':
    Path(sys.argv[1]).write_text(json.dumps(build(), separators=(',', ':'))+'\n')
