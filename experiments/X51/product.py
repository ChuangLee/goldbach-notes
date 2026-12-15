"""Recombine existing columns before pooling, never inspecting a goal per row."""
from fractions import Fraction
from math import prod
import json,sys
from density import HERE,jobs
import continuation


def machine(key,d):
    j=jobs()[key]
    return dict(mode='worlds',starts={'first':j['start']},moves={'step':j['move']},
                outputs={k:j['outputs'][k] for k in j['left']},goal=j['outputs']['goal'],
                products=d)


def trial(key,d):
    problem=machine(key,d)
    response=continuation.solve(problem)
    choice=response['decision']
    # Independent formulas for the two local measurements, including
    # their decaying common offset. Remaining tail checked by interpolation.
    def sample(j):
        x=int(j in (0,1))
        y=int(j in (0,4))
        u=Fraction(1,2**j)
        val=dict(total=1,a=x,b=y,pa=x+u,pb=y+u,pow=u)
        return {**{k:val[k] for k in problem['outputs']},
                **{k:prod(val[m] for m in names) for k,names in response.get('factors',{}).items()}}
    if choice['possible']:
        for j in [*range(6+d),101,999]:
            v=sample(j)
            assert sum(Fraction(c)*v[k] for k,c in choice['formula'].items())==int(j==0)
    else:
        a,b=response['first_rivals']['worlds']
        literal=lambda name:len(response['words'][name])-1
        assert sum(c for k,c in a.items() if not literal(k))!=sum(c for k,c in b.items() if not literal(k))
        for k in sample(0):
            values=[sum(c*sample(literal(i))[k] for i,c in g.items()) for g in (a,b)]
            assert values[0]==values[1]
    print(key,d,response['first_failure'],choice.get('formula'))
    return response


def outside():
    # Unbounded histories over three letters. A row stores whether
    # x,y,z have each appeared in any order, with arbitrary repetitions.
    ops={}
    for letter,bit in zip('xyz',[1,2,4]):
        ops[letter]={str(i):{str(i|bit):1} for i in range(8)}
    out=dict(total={str(i):1 for i in range(8)})
    for a,b in zip('xyz',[1,2,4]):
        out[a]={str(i):1 for i in range(8) if b&i}
    job=dict(mode='worlds',starts={'empty':{'0':1}},moves=ops,outputs=out,goal={'7':1})
    r=[continuation.solve(dict(job,products=d)) for d in (1,2,3)]
    assert [row['decision']['possible'] for row in r]==[False,False,True]
    assert r[2]['decision']['formula']=={'["x","y","z"]':'1'}
    return dict(input=job,out=r)


if __name__=='__main__':
    data={k:[trial(k,d) for d in range(1,1+(6 if k=='dual' else 2))]
          for k in ['both','dual','triple']}
    data['extra']=outside()
    for name,out in [('product',data),('product-input',machine('both',2))]:
        path=HERE/(name+'.json')
        s=json.dumps(out,sort_keys=True,separators=(',',':'))+'\n'
        if '--check' in sys.argv:
            assert path.read_text()==s
        else:
            path.write_text(s)
