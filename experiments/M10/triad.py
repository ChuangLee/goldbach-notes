"""A reader with three disjoint sets of signed addresses and an erasure symbol."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


class Triad:
    def __init__(self):
        self.rules=json.loads((HERE/'triad.json').read_text())['selected']

    def read(self,fetch):
        # Stop after the first two matches or the first two erasures.
        out=[]
        for row in self.rules:
            s=None
            for i,flip in row:
                v=int(fetch(i))^flip
                if s is None:
                    s=v
                elif s!=v:
                    s=None
                    break
            out.append(s)
            if len(out)==2 and (out[0] is None)==(out[1] is None):
                break
        if sum(i is not None for i in out)<2:
            return None
        if len(out)==2:
            out.append(None)
        if None in out:
            i=out.index(None)
            out[i]=out[(i+1)%3]^out[(i+2)%3]
        return sum(x<<j for j,x in enumerate(out))


class Vote:
    """Read each address at most once. Stop when 25 decisions coincide."""
    def __init__(self):
        catalog=json.loads((HERE/'triad.json').read_text())['catalog']
        self.rules=[row for _,_,row in catalog]

    def read(self,fetch):
        cache={}
        counts=[0,0]
        for row in self.rules:
            first=None
            match=1
            for i,flip in row:
                if i not in cache:
                    cache[i]=int(fetch(i))
                bit=cache[i]^flip
                if first is None:
                    first=bit
                elif bit!=first:
                    match=0
                    break
            counts[match]+=1
            if counts[match]*2>len(self.rules):
                return match
