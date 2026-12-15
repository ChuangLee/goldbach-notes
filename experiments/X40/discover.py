"""Learn an operator on entire increasing families, then its law of iteration.

The literal data source forms the matrix truth table and knows nothing
about witness intersections. All inputs are small bit masks. No numpy.
"""
from collections import Counter
from functools import lru_cache,reduce
from itertools import combinations,product
from operator import and_,or_
from pathlib import Path
import json,sys

HERE=Path(__file__).resolve().parent


def minimal(sets):
    out=[]
    for a in sorted(set(sets),key=lambda u:(u.bit_count(),u)):
        if not any((b&a)==b for b in out):
            out.append(a)
    return tuple(out)


def families(n):
    # A Boolean assignment to each subset, then order validation.
    for v in range(2,1<<(1<<n),2):
        if v>>(2**n-1) and all(not (v>>m&1) or all(v>>(m|1<<i)&1 for i in range(n))
                              for m in range(2**n)):
            yield minimal(m for m in range(2**n) if v>>m&1)


def preimage(n,transpose):
    """One bit per binary matrix. Classify all matrices by row/column answers."""
    size=1<<(n*n)
    full=(1<<size)-1
    cells=[]
    for k in range(n*n):
        width=1<<k
        cells.append((full//((1<<(width*2))-1))*((1<<width)-1)<<width)
    rows={}
    for f in families(n):
        vectors=[reduce(or_,(reduce(and_,(cells[j*n+i if transpose else i*n+j]
                       for j in range(n) if term>>j&1)) for term in f)) for i in range(n)]
        parts=[full]
        for v in vectors:
            parts=[a&~v for a in parts]+[a&v for a in parts]
        assert sum(x.bit_count() for x in parts)==size
        rows[f]=parts
    return rows


def accepts(f,a):
    return any(x&a==x for x in f)


def oracle(n):
    rows=preimage(n,False)
    cols=preimage(n,True)
    for f,col in cols.items():
        ok=[i for i in range(1<<n) if accepts(f,i)]
        for g,row in rows.items():
            premise=reduce(or_,(row[v] for v in ok))
            known=[u for u,c in enumerate(col) if c&premise]
            # The law is the upward closure of the exact possible answers.
            yield f,g,minimal(known)


@lru_cache(None)
def fold(f,r,op='and'):
    a=f
    for _ in range(1,r):
        new=minimal((u&v) if op=='and' else (u|v) for u in a for v in f)
        if new==a:
            break
        a=new
    return a


def dual(f,n):
    return minimal(v for v in range(1<<n) if not accepts(f,v^((1<<n)-1)))


@lru_cache(None)
def features(f,n):
    sizes=[x.bit_count() for x in f]
    return dict(ports=n,count=len(f),shortest=min(sizes),longest=max(sizes),
                incidence=sum(sizes),union=reduce(or_,f).bit_count(),
                core=reduce(and_,f).bit_count(),one=1,two=2)


def predict(word,f,g,n):
    op,source,feature=word
    base={'outer':f,'inner':g}
    which,measure=feature.split('.')
    seq=base[source.removeprefix('dual.')]
    if source.startswith('dual.'):
        seq=dual(seq,n)
    return fold(seq,max(1,features(base[which],n)[measure]),op)


def infer(examples,words,read):
    """Ask for the smallest unused separating example. Keep all survivors."""
    fits=list(words)
    queries=[]
    for *data,observed in examples:
        outs=Counter(read(w,*data) for w in fits)
        if len(outs)==1 and observed in outs:
            continue
        before=len(fits)
        fits=[w for w in fits if read(w,*data)==observed]
        queries.append(dict(input=data,seen=observed,answers=len(outs),before=before,left=len(fits)))
        if not fits:
            break
    return dict(programs=fits,questions=queries,checked=len(examples),space=len(words))


def stage_one():
    examples=sorted(oracle(3),key=lambda row:(sum(x.bit_count() for f in row[:2] for x in f),row))
    words=list(product(('or','and'),('outer','inner','dual.outer','dual.inner'),
          (src+'.'+a for src in ('outer','inner') for a in features((1,),3))))
    learned=infer(examples,words,lambda word,f,g:predict(word,f,g,3))
    return learned


def validate(word,n):
    eq=0
    wrong=[]
    k=0
    for f,g,observed in oracle(n):
        k+=1
        eq+=int(observed==g)
        proposed=predict(word,f,g,n)
        if proposed!=observed:
            wrong.append([f,g,observed,proposed])
    return dict(ordered=k,matrices=1<<(n*n),evaluations=k*(1<<(n*n)),
                exact_exchange=eq,mismatch=len(wrong),first=wrong[:1])


def depth(f):
    if reduce(and_,f):
        return None
    g=f
    r=1
    while g!=(0,):
        g=minimal(a&b for a in f for b in g)
        r+=1
    return r


OPS=dict(sum=lambda x,y:x+y,product=lambda x,y:x*y,min=min,max=max,first=lambda x,y:x,
         last=lambda x,y:y,overlap=lambda x,y:x+y-1,delta=lambda x,y:abs(x-y),
         floor=lambda x,y:x//y,ceil=lambda x,y:(x+y-1)//y,
         plus=lambda x,y:x+1,decrement=lambda x,y:x-1,less=lambda x,y:x-y+1)


def cycle(n):
    return minimal(((1<<n)-1)^((1<<i)|(1<<((i+1)%n))) for i in range(n))


def threshold(n):
    return tuple(sorted(((1<<n)-1)^(1<<i) for i in range(n)))


def iterated(word):
    # Use only whole outputs of the previously inferred predictor as examples.
    def call(f,k,n):
        return predict(word,((1<<k)-1,),f,n)
    def replay(name,x,y,n):
        r=OPS[name](x,y)
        return call(threshold(n),r,n) if r>0 else None
    examples=[(x,y,n,call(call(threshold(n),x,n),y,n))
              for n in (4,5,6,7,8) for x,y in [(2,2),(2,3),(3,2),(3,3)]]
    law=infer(examples,list(OPS),replay)
    p=[(depth(f),x,depth(call(f,x,n))) for n in range(3,9) for f in [threshold(n)]
                                      for x in range(1,5)]
    quotient=infer(p,list(OPS),lambda name,x,y:OPS[name](x,y))
    tests=[]
    for n in range(6,12):
        f=cycle(n)
        for a,b in product(range(1,6),repeat=2):
            z=call(call(f,a,n),b,n)
            tests.append((all(z==call(f,OPS[op](a,b),n) for op in law['programs']),
                         all(depth(z)==OPS[op](OPS[op](depth(f),a),b) for op in quotient['programs'])))
    return dict(composition=law,empty=quotient,held=len(tests),failures=[
        sum(not b[i] for b in tests) for i in (0,1)])


def main():
    r=stage_one()
    print('fit',r['programs'],len(r['questions']),flush=True)
    if len(r['programs'])!=1:
        raise ValueError('no unique program for the current grammar')
    word=r['programs'][0]
    test=validate(word,4)
    print('unseen four',test,flush=True)
    next_law=iterated(word)
    print('iterated',next_law['composition']['programs'],next_law['empty']['programs'],next_law['failures'])
    result=dict(synthesis=r,four=test,iteration=next_law)
    raw=json.dumps(result,separators=(',',':'),sort_keys=True)+'\n'
    path=HERE/'discovery.json'
    if '--check' in sys.argv:
        assert raw==path.read_text()
    else:
        path.write_text(raw)


if __name__=='__main__':
    main()
