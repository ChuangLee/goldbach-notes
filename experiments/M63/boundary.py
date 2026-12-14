"""Extend the prime boundary with the 214 columns left after reserving nine binary choices."""
from collections import defaultdict
from hashlib import sha256
from math import gcd,prod
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from floor import recipe
from window import HERE, P, Z, allowed, primes, emit
from words import ROWS, LETTERS

fixed=dict(json.loads((HERE/'floor.json').read_text())['plan'])
base=recipe(fixed,Z)
columns=[p for p in P if 563<p<=Z]
write=columns[-9:]
work=columns[:-9]
core=int(base['step'],16)//prod(columns+base['keys'])
n0=int(base['N00'],16)


def menu(limit):
    todo=[r for r in primes(limit) if gcd(n0-r,core)==1]
    chunks=[]
    for j,p in enumerate(work):
        groups=defaultdict(list)
        inverse=pow(3,-1,p)
        for i,r in enumerate(todo):
            a=r%p
            if a not in ROWS and allowed(p,(a-11)*inverse%p):groups[a].append(i)
        for a,v in groups.items():
            chunks.append(' '.join(map(str,[j,a,len(v),*v])))
    return str(len(todo))+' '+str(len(work))+'\n'+'\n'.join(chunks)+'\n'


def search(exe,mode,limit,budget,seed):
    task=f'{mode} {budget} {seed} '+menu(limit)
    response=subprocess.run([exe],text=True,input=task,check=True,capture_output=True).stdout.splitlines()
    print(mode,limit,response[0],flush=True)
    if len(response)>1:return list(map(int,response[1].split()))


def compile_solver(folder):
    exe=Path(folder)/'solver'
    subprocess.run(['c++','-std=c++17','-O3',str(HERE/'boundary.cpp'),'-o',exe],check=True)
    return exe


def certificate(solver):
    seed=63
    upto=44500
    stop=56500
    assignment=search(solver,0,upto,10000,seed)
    weights=search(solver,1,stop,1800,seed)
    assert len(assignment)==len(work) and weights
    plan=fixed.copy()
    for p,a in zip(work,assignment):
        assert 0<=a<p and a not in ROWS
        plan[p]=(a-11)*pow(3,-1,p)%p
        assert allowed(p,plan[p])
    for p in write:plan[p]=1
    blank=recipe(plan,Z)
    Q=int(blank['step'],16)
    N=int(blank['N00'],16)
    x=(N-11)//3
    changes=[]
    for j,p in enumerate(write):
        insert=(Q//p)*pow(Q//p,-1,p)
        a=(LETTERS[j+1]-11)*pow(3,-1,p)%p
        changes.append((a-x)*insert%Q)
    digest=sha256()
    for k in range(512):
        y=(x+sum(inc for j,inc in enumerate(changes) if k>>j&1))%Q
        digest.update((hex(3*y+11)+'\n').encode())
    prefix=core*prod(work)
    R=primes(stop)
    first=next(r for r in R if gcd(N-r,prefix)==1)
    assert first>upto
    # Store every witness via the least available prime divisor in the fixed part.
    pool=[p for p in P if p<=Z and p not in write]
    factors=[next(p for p in pool if (N-r)%p==0) for r in R if r<first]
    todo=[r for r in R if gcd(n0-r,core)==1]
    assert len(todo)==len(weights)
    def price(w):
        caps=[]
        for p in work:
            row=defaultdict(int)
            for r,v in zip(todo,w):
                a=r%p
                if a not in ROWS and allowed(p,(a-11)*pow(3,-1,p)%p):row[a]+=v
            caps.append(max(row.values()))
        return sum(caps)
    cap=price(weights)
    assert cap<sum(weights)
    return dict(seed=seed,target=upto,columns=work,free=write,plan=assignment,blank=blank,
                increments=list(map(hex,changes)),sha256=digest.hexdigest(),first=first,
                last=R[len(factors)-1],count=len(factors),factors=factors,
                left_before=sum(r<first for r in todo),
                dual=dict(stop=stop,last=todo[-1],weights=weights,total=sum(weights),capacity=cap,
                          plain=price([1]*len(todo)),rows=len(todo)))


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as folder:
        solver=compile_solver(folder)
        if len(sys.argv)==1 or '--write' in sys.argv:
            record=certificate(solver)
            emit('boundary',record)
            print({k:v for k,v in record.items() if isinstance(v,int)})
            print({k:v for k,v in record['dual'].items() if isinstance(v,int)})
        else:
            for task in sys.argv[1:]:
                search(solver,*map(int,task.split(',')))
