"""Enumerate marked worlds, eliminate sparse readouts by counterexamples, save the rule."""
from itertools import product,combinations,combinations_with_replacement
import json
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import procedure as vm
import weigh

FEATURES = ['row1','col0','m11','col1','row0','m00','m01','m10']


def cells(i,j,limit,marked):
    letters = [(l,r) for l,r in product(range(2),repeat=2)
               if not marked or (not i*l and not j*r)]
    for size in range(limit+1):
        for w in combinations_with_replacement(letters,size):
            yield size,sum(1-l-r for l,r in w),sum(l*r for l,r in w)


def examples(limit,marked=True):
    for word in product(*(cells(i,j,limit,marked) for i,j in product(range(2),repeat=2))):
        (a,b,c,d),(x,y,z,t),pairs = zip(*word)
        r = [x+y,z+t]
        s = [x+z,y+t]
        if min(r+s)<0:
            continue
        report = dict(row=r,col=s,m=[[a,b],[c,d]])
        value = weigh.margins(report)['pairs']
        if marked:
            assert value==max(0,-x) and value<=sum(pairs)
        yield [r[1],s[0],d,s[1],r[0],a,b,c],value,report


def grammar(width):
    for k in range(width+1):
        for support in combinations(range(len(FEATURES)),k):
            for signs in product([1,-1],repeat=k):
                yield tuple(zip(support,signs))


def predict(terms,x):
    return max(0,sum(x[i]*k for i,k in terms))


def synthesize():
    models = list(grammar(3))
    n = len(models)
    progress = []
    history = []
    for limit in (1,2):
        size = 0
        for x,y,report in examples(limit):
            size += 1
            remaining = [t for t in models if predict(t,x)==y]
            if len(remaining)!=len(models):
                history.append([x,y,len(models)-len(remaining)])
                models = remaining
        progress.append([limit,size,len(models)])
    shortest = min(map(len,models))
    winner = models[0]
    failure = next(dict(report=d,correct=y,predicted=predict(winner,x))
                   for x,y,d in examples(1,False) if predict(winner,x)!=y)
    return dict(features=FEATURES,candidates=n,progress=progress,counterexamples=history,
                shortest=shortest,models=[m for m in models if len(m)==shortest],
                unmarked=failure)


if __name__=='__main__':
    print(vm.encode(synthesize()))
