"""Retarget the block optimizer using the best simultaneous width on the S(p) table."""
import json
import sys
from block import optimize,block
from search import BASE


def extend():
    target=json.loads((BASE/'history.json').read_text())['first_T_desc'][0][0]
    R=target//3+1
    upper=int(json.loads((BASE.parent/'M51/lift.json').read_text())['chain'][-1]['N'])
    out=[]
    for s in (2,-2):
        for z,labels in optimize(s,47,R,8,1500)[:4]:
            d=block(s,47,R,8,10**22,upper,labels=labels)
            d['score']=z
            out.append(d)
            if d['found']:
                print(s,d['found'],flush=True)
                break
    return out


if __name__=='__main__':
    out=json.dumps(extend(),separators=(',',':'))+'\n'
    if '--check' in sys.argv:
        assert out==(BASE/'extend.json').read_text()
    else:
        (BASE/'extend.json').write_text(out)
