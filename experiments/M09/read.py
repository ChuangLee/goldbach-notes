"""Two-stage M09 reader. Input is a callback for individual M07 address bits."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


class Panel:
    def __init__(self, plan='mixed'):
        m = json.loads((HERE.parent/'M08/readout.json').read_text())
        c = json.loads((HERE/'code.json').read_text())
        self.free = m['free']
        self.base = [(int(i),int(bits,16)) for i,bits in m['codes'].items()]
        self.basis = [(i,int(v,16)) for i,v in c['basis']]
        self.gate = c['plans'][plan]['gate']
        self.verify = c['plans'][plan]['verify']

    def read(self, fetch):
        known = {i:fetch(i) for i in self.free+self.gate}
        code = sum(int(known[i])<<j for j,i in enumerate(self.free))
        word = sum(((code&bits).bit_count()%2)<<i for i,bits in self.base)
        stage = 0
        if any(known[i]!=(word>>i & 1) for i in self.gate):
            stage = 1
            for i,v in self.basis:
                if i not in known:
                    known[i] = fetch(i)
                if known[i]!=(word>>i & 1):
                    word ^= v
            for i in self.verify:
                if i not in known:
                    known[i] = fetch(i)
            if any(bit!=(word>>i & 1) for i,bit in known.items()):
                stage = 2
                known.update((i,fetch(i)) for i,_ in self.base if i not in known)
                return stage,known
        return stage,{i:(word>>i)&1 for i,_ in self.base}
