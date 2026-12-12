"""Position-free M07 column reader. The program only queries individual bits."""
from base64 import b85decode
from pathlib import Path
import json
import lzma

HERE = Path(__file__).resolve().parent
HIDDEN = 1222
PULSE = (15, 48, 911, 176, 1897)


def path(tree, word):
    t = 0
    while t >= 0:
        q, a, b = tree[t]
        t = b if (word >> q) & 1 else a
    return ~t


class Panel:
    def __init__(self, name='machine.json'):
        rec = json.loads((HERE/name).read_text())
        self.tree = rec['tree']
        self.keys = rec['keys']
        self.plan = [rec['probes'][k] for k in rec['buckets']]
        data = lzma.decompress(b85decode(rec['blob']))
        self.table = [int.from_bytes(data[j:j+256],'little') for j in range(0,len(data),256)]

    def read(self, fetch):
        known = {}
        t = 0
        while t >= 0:
            i, a, b = self.tree[t]
            known[i] = int(fetch(i))
            t = b if known[i] else a
        word = self.table[~t]
        for i in self.plan[~t]:
            if i in known:
                continue
            known[i] = int(fetch(i))
            if known[i] != (word>>i & 1):
                for j in self.keys:
                    if j not in known and j!=HIDDEN:
                        known[j] = int(fetch(j))
                known[HIDDEN] = sum(known[j] for j in PULSE) & 1
                return True, known
        return False, {j:(word>>j)&1 for j in self.keys}
