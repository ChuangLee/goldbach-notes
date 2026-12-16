"""只在重新寻找一份证书时使用。复验证书运行 python3 -B cov_cert.py --verify。"""
from cov_cert import *
import numpy as np
p=np.load(ROOT/'bounded_66_51_1270.npz')
assert np.array_equal(p['quad'], [(*t,e) for t,e in quads()])
data={k:[int(round(max(0,t)*1e10)) for t in p[k]] for k in ['n','g','q']}
data['g']=[a+(b+99999)//100000 for a,b in zip(data['g'],data['n'])]
WITNESS.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),compresslevel=9,mtime=0))
