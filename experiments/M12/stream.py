"""Execute the frozen ternary program and its cancellation against larger tapes."""
import sys
import subprocess
import os
from cover import HERE,World,detect,json

if __name__=='__main__':
    model=json.loads((HERE/'model.json').read_text())['chosen']
    v=detect(World(262144))
    # Duplicate the shortest repeating suffix common to both halves.
    a,b=model['code'][:5],model['code'][5:]
    width=next(k for k in range(1,5) if all(x[k:]==x[:-k] for x in [a,b]))
    width=width if os.environ.get('M12_GROW')=='1' else 0
    for n in sys.argv[2:]:
        args=[sys.argv[1],n,*map(str,[model['gate'],*model['code'],*v,width])]
        row=json.loads(subprocess.check_output(args))
        print(json.dumps(dict(code=v,duplicate=width,**row)),flush=True)
