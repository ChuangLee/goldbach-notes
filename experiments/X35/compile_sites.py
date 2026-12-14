"""Prepare request-only policies; serialize for independent replay."""
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import json
import os
import subprocess
import tempfile
from time import monotonic

from public import ROOT,HERE,read,emit,catalog,clauses,members


@lru_cache(None)
def truth(u):
    # Number variables densely in increasing word order.
    names=list(members(u))
    data=bytearray(1<<len(names))
    for i,g in enumerate(clauses(u)[:3]):
        for s in g:
            data[sum(1<<names.index(j) for j in members(s))]|=1<<i
    for v in range(len(data)):
        for j in members(v):
            data[v]|=data[v-(1<<j)]
    return list(data)


def jobs():
    orbit,_=catalog()
    seen=set()
    for u in orbit:
        mult=tuple(u>>j&1 for j in range(16))
        yield mult
        seen.add(mult)
    for x in read('public')['requests']:
        mult=tuple(map(len,x['sites']))
        if mult not in seen:
            yield mult
            seen.add(mult)


def minimal(mask):
    a=[]
    for i in range(32):
        if (mask>>i&1) and not any(k&i==k for k in a):
            a.append(i)
    assert all(bool(mask>>i&1)==any(i&k==k for k in a) for i in range(32))
    return a


def compile_cpp(path,src='sites.cpp'):
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-Wall','-Wextra',
                    str(HERE/src),'-o',path],check=True)


def one(exe,mult):
    u=sum(1<<j for j,w in enumerate(mult) if w)
    active=list(members(u))
    profile=[mult[j] for j in active]
    line=' '.join(map(str,[len(active),*profile,*truth(u)]))+'\n'
    r=json.loads(subprocess.check_output([exe],input=line,text=True))
    r.update(u=u,counts=list(mult),minimal=minimal(r['menus']))
    return r


def run():
    results=[]
    timing=[]
    with tempfile.TemporaryDirectory() as temp:
        exe=Path(temp)/'sites'
        compile_cpp(exe)
        for i,mult in enumerate(jobs()):
            t=monotonic()
            w=one(exe,mult)
            timing.append(monotonic()-t)
            results.append(w)
            print(i,w['u'],sum(mult),w['states'],w['loss'],w['interrupt'],w['minimal'],
                  len(w['nodes']),round(timing[-1],4),flush=True)
    return results,timing


if __name__=='__main__':
    import resource
    results,timing=run()
    emit('policies',results)
    r=resource.getrusage(resource.RUSAGE_CHILDREN)
    print('wall',round(sum(timing),4),'child cpu incl build',r.ru_utime+r.ru_stime,
          'peak rss',r.ru_maxrss,flush=True)
