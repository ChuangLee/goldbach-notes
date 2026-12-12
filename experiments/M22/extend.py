"""Execute the synthesized joins. No coordinates enter either experiment."""
from pathlib import Path
import json
import sys
import numpy as np

from mature import plane, source


def extend(tmp, n):
    rec = json.loads((tmp/f'edit{n}.json').read_text())
    ops, joins = source(n)
    for i, (old, new) in enumerate(zip(joins, rec['add'], strict=True)):
        s = plane(n+1, ops+[old, new])
        np.save(tmp/f'x{n}-{i}', s)
        print(n, i, int(s.max()+1), int((s[n] == s[rec['row']]).sum()), flush=True)
    # Give one more port exactly the same instruction on the central plane.
    i = rec['center']
    extra = [[n+1, rec['missing'][i]], rec['add'][i][1]]
    t = plane(n+2, ops+[joins[i], rec['add'][i], extra])
    np.save(tmp/f'y{n}', t)
    print(n, 'extra', int(t.max()+1), int((t[n] == t[rec['row']]).sum()), flush=True)


if __name__ == '__main__':
    for size in (563,1899):
        extend(Path(sys.argv[1]), size)
