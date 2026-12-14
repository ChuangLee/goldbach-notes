"""The checkout is the reference during a replay. Never update it in check mode."""
import hashlib
import json
import os
from pathlib import Path


def write(name,value):
    path=Path(__file__).resolve().parent/(name+'.json')
    actual=(json.dumps(value,ensure_ascii=False,sort_keys=True,separators=(',',':'))+'\n').encode()
    if os.environ.get('X34_CHECK')=='1':
        wanted=path.read_bytes()
        if actual!=wanted:
            first=next((i for i,(x,y) in enumerate(zip(actual,wanted)) if x!=y),min(len(actual),len(wanted)))
            where=str(first)+' of '+str((len(wanted),len(actual)))
            diff=[b[max(0,first-45):first+85].decode('utf-8','replace') for b in [wanted,actual]]
            raise ValueError(str(path)+' first change at '+where+' '+repr(diff))
        print('verified',path.name,hashlib.sha256(actual).hexdigest()[:16],flush=True)
    else:
        path.write_bytes(actual)
