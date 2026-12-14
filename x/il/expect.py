"""Executable settlements over typed observation programs. Never evaluate IL text."""
from fractions import Fraction
from pathlib import Path
import json
import operator
import re
import sys

ROOT=Path(__file__).resolve().parents[2]
CMP={'=':operator.eq,'!=':operator.ne,'<':operator.lt,'<=':operator.le,'>':operator.gt,'>=':operator.ge}


def parse(text):
    fields=text.split()
    if len(fields)!=6:
        raise ValueError('expected all|any hits/size program#hash key comparator rational')
    mode,counts,source,key,op,value=fields
    path,_,sha=source.partition('#')
    if (mode not in ('all','any') or op not in CMP or
            not re.fullmatch(r'\d+/\d+',counts) or
            not re.fullmatch(r'[A-Za-z]\w*(?:\.[A-Za-z]\w*)*',key) or
            not re.fullmatch(r'[0-9a-f]{64}',sha) or
            not re.fullmatch(r'experiments/[\w-]+/[\w-]+\.json|@[\w-]+',path) or
            not re.fullmatch(r'-?\d+(?:/[1-9]\d*)?',value)):
        raise ValueError('invalid executable settlement')
    hits,n=map(int,counts.split('/'))
    if n<1 or hits>n:
        raise ValueError('invalid counts')
    return mode,hits,n,path,sha,key,op,Fraction(value)


def validate(text,outcome):
    mode,hits,n,*_=parse(text)
    expected=(hits==n if mode=='all' else hits>0)
    if outcome!=('hit' if expected else 'miss'):
        raise ValueError('outcome disagrees with declared count')


def programs(source,vm):
    if source.startswith('@'):
        return [vm.expand([['call',source[1:]]],vm.library())]
    file=(ROOT/source).resolve()
    if ROOT not in file.parents:
        raise ValueError('outside workspace')
    bundle=json.loads(file.read_text(encoding='utf-8'))
    if not isinstance(bundle,dict) or not isinstance(bundle.get('defs'),dict) or not isinstance(bundle.get('programs'),list):
        raise ValueError('expected a learned bundle')
    return [vm.expand(code,bundle['defs']) for code in bundle['programs']]


def replay(row):
    if str(ROOT/'x/kg') not in sys.path:
        sys.path.insert(0,str(ROOT/'x/kg'))
    import procedure as vm
    kv=row['kv']
    validate(kv['expect'],kv.get('outcome'))
    mode,hits,n,path,sha,key,op,target=parse(kv['expect'])
    codes=programs(path,vm)
    if len(codes)!=n or vm.digest(codes)!=sha:
        raise ValueError('changed program or sample')
    passed=[]
    for code in codes:
        value=vm.execute(code)
        for field in key.split('.'):
            if not isinstance(value,dict) or field not in value:
                raise ValueError('missing reading '+key)
            value=value[field]
        if type(value) not in (int,str):
            raise ValueError('expected exact rational')
        passed.append(CMP[op](Fraction(value),target))
    if sum(passed)!=hits:
        raise ValueError(f'expected {hits}/{n}, observed {sum(passed)}/{n}')
    return dict(was=kv['was'],outcome=kv['outcome'],mode=mode,passed=hits,size=n,
                first_failed_index=passed.index(False) if False in passed else None)
