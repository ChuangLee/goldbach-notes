"""Write nonleast prime labels at real prime rows. One residue per column, no extra primes."""
from hashlib import sha256
import json
from window import HERE, P, Z, allowed, emit
from floor import recipe

ROWS=[p for p in P if 2<p<=32]
LETTERS=[0]+[r for r in ROWS if r!=11]


def table(plan,cut):
    columns=[p for p in P if cut<p<=Z]
    actions={}
    for p in columns:
        choices=[]
        for r in LETTERS:
            a=(r-11)*pow(3,-1,p)%p if r else 1
            assert allowed(p,a)
            assert [v for v in ROWS if (3*a+11-v)%p==0]==([r] if r else [])
            choices.append(a)
        assert len(set(choices))==10
        actions[p]=choices
    frozen={p:a for p,a in plan if p<=cut}
    return frozen,columns,actions


def write(tab,word):
    frozen,columns,actions=tab
    assert len(word)==len(columns)
    return recipe(frozen|{p:actions[p][int(d)] for p,d in zip(columns,word)},Z)


def readout(N,columns):
    # Decode just from the named prime labels and the ten physical right endpoints.
    digits=[0]*len(columns)
    for r in ROWS:
        for i,p in enumerate(columns):
            if (N-r)%p==0:
                assert not digits[i] and r!=11
                digits[i]=LETTERS.index(r)
    return ''.join(map(str,digits))


def observe(r,tab,word):
    n=int(r['N00'],16)
    assert readout(n,tab[1])==word
    least=[next(p for p in P if (n-t)%p==0) for t in ROWS]
    assert max(least)<min(tab[1])
    return least


def produce():
    d=json.loads((HERE/'floor.json').read_text())
    out=dict(letters=LETTERS,rows=ROWS)
    for cut,key in ((563,'plan'),(1601,'strict')):
        tab=table(d[key],cut)
        count=len(tab[1])
        cycle=''.join(str(i%10) for i in range(count))
        sample=write(tab,cycle)
        least=observe(sample,tab,cycle)
        out[key]=dict(cut=cut,columns=tab[1],residues=list(tab[2].values()),
                      words=str(10**count),cycle=cycle,sample=sample,least=least)
    # Store every witness losslessly as the blank X and nine independent displacements.
    Q=int(sample['step'],16)
    empty=write(tab,'0'*count)
    x=int(empty['classes']['00'],16)
    increments=[]
    for i,p in enumerate(tab[1][:9]):
        v=tab[2][p][i+1]
        increments.append((v-x)*pow(Q//p,-1,p)*(Q//p)%Q)
    digest=sha256()
    for mask in range(512):
        y=(x+sum(inc for j,inc in enumerate(increments) if mask>>j&1))%Q
        n=3*y+11
        word=''.join(str(j+1) if mask>>j&1 else '0' for j in range(9))+'0'*(count-9)
        assert observe(dict(N00=hex(n)),tab,word)==least
        digest.update((hex(n)+'\n').encode())
    out['masks']=dict(count=512,X=hex(x),step=hex(Q),increments=list(map(hex,increments)),
                      sha256=digest.hexdigest())
    return out


if __name__=='__main__':
    data=produce()
    for key in ('plan','strict'):
        r=data[key]
        print(key,len(r['columns']),r['least'])
    emit('words',data)
