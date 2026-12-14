"""Compile M64's shared-denominator witnesses into independently checked X28 cases."""
from fractions import Fraction
from pathlib import Path
import json
import sys

from exact import HERE, basis, values
from support_price import flags, support
from repeat import addresses

sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import price


def cases():
    for key,item in json.loads((HERE/'orient.json').read_text())['three'].items():
        n = int(key)
        yield key,3,support(flags(n),n,3,210)[0],item['cert']
    for key,item in json.loads((HERE/'repeat.json').read_text()).items():
        yield key,4,addresses(item['N'],item['roll']),item['cert']


def compile_case(k,words,c):
    terms = basis(k)
    sites = sorted(words)
    problem = dict(mode='uniform',labels=[str(x)+','+str(y) for x,y in sites],
                   target=[bin(x&y).count('1') for x,y in sites],
                   cells=list(map(list,zip(*(values(x,y,terms) for x,y in sites)))))
    def q(z):
        return str(Fraction(z,c['den']))
    mass = {(x,y):w for x,y,w in c['atoms']}
    point = [q(max(0,s*mass.get(site,0))) for s in (1,-1) for site in sites]
    uses = {'mass':q(c['error'])}
    for u,v,z in c['weights']:
        key = str(terms.index((u,v)))+('.hi' if z>0 else '.lo')
        uses[key] = q(abs(z))
    cert = dict(status='optimal',point=point,uses=uses)
    return dict(problem=problem,solution=dict(result=price.inspect(problem,cert),certificate=cert))


def main(write=False):
    dest = HERE/'cases'
    if write:
        dest.mkdir(exist_ok=True)
    for key,k,words,c in cases():
        file = dest/(key+'.json')
        data = compile_case(k,words,c)
        if write:
            file.write_text(json.dumps(data,separators=(',',':'))+'\n')
        if json.loads(file.read_text())!=data:
            raise ValueError('stale X28 export '+key)
        print(key,price.command('@M64-'+key,'')['result']['value'])


if __name__=='__main__':
    main('--write' in sys.argv)
