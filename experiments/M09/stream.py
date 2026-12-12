"""Generate anonymous columns from frozen M06, M07 and M08 machine artifacts."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/'M08'
sys.path.insert(0, str(OLD))
from atlas import ADDRESSES, BANK, tokens

READ = json.loads((OLD/'readout.json').read_text())


def dump(exe, limit, workers, reverse, path):
    assert BANK == [[-2,2],[1,1],[2,0],[4,0]]
    free = {key:i for i,key in enumerate(READ['free'])}
    rows = []
    for tag, (e,j,op,mask) in sorted(tokens(),key=lambda pair:pair[1]):
        key = ADDRESSES[tag]
        code = int(READ['codes'][str(key)],16)
        rows.append(f'{e} {j} {op} {mask} {key} {free.get(key,-1)} {code:025x}\n')
    with open(path, 'wb') as f:
        subprocess.run([exe,str(limit),str(workers),str(reverse)], stdout=f,
                       input=''.join(rows).encode(), check=True)


def load(path):
    rows = np.fromfile(path, '<u8').reshape(-1,33)
    return {int(row[0]):int.from_bytes(row[1:].tobytes(),'little') for row in rows}


if __name__ == '__main__':
    dump(sys.argv[1], *map(int,sys.argv[2:5]), sys.argv[5])
