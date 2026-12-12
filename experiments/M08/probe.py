"""Execute the M08 code with a one-bit address reader. Refill on a syndrome."""
from pathlib import Path
import json


class Panel:
    def __init__(self,plan='joint'):
        f = json.loads(Path(__file__).with_name('readout.json').read_text())
        self.free = f['free']
        self.guards = f['plans'][plan]
        self.masks = {int(k):int(v,16) for k,v in f['codes'].items()}

    def read(self, fetch):
        known = {k:fetch(k) for k in self.free+self.guards}
        word = sum(known[k]<<i for i,k in enumerate(self.free))
        guess = {k:(word & v).bit_count() & 1 for k,v in self.masks.items()}
        syndrome = sum((known[k]^guess[k])<<i for i,k in enumerate(self.guards))
        if syndrome:
            known.update((k,fetch(k)) for k in self.masks if k not in known)
            return syndrome,known
        return 0,guess
