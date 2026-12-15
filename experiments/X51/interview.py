"""Fail even the union of all minimum-arity pairwise examinations."""
from itertools import combinations
from pathlib import Path
import sys,json

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import ability,repair


def labels(n):
    if not n:
        yield ()
    else:
        for prefix in labels(n-1):
            for j in range(2+max(prefix,default=-1)):
                yield prefix+(j,)


def challenge(m,b):
    # First m+1 elements are zero and the named methods. Last b-2 are
    # sentinels. Common reads cover arities through b except the m cuts.
    n=m+b-1
    points=['0']+[str(i+1) for i in range(m)]+['s'+str(i) for i in range(b-2)]
    excluded={tuple([0]+[int(i==j) for i in range(m)]+list(range(2,b))) for j in range(m)}
    common=[list(p) for p in labels(n) if max(p)<b and p not in excluded]
    def method(i):
        strong=list(ability.labels(0 if j==i else j for j in range(n)))
        return dict(worlds=points,budget=1,actions=[['@',str(j),1,t,None]
                   for j,t in enumerate([strong,*common])])
    return [method(i) for i in range(1,m+1)]


def grade(m,b):
    methods=list(map(ability.reach,challenge(m,b)))
    d=(m-1).bit_length()
    ids=[str(i+1) for i in range(m)]
    plan=lambda **kw:ability.examine(methods,dict(names=ids,budget=d,**kw))
    narrow=plan(arity=b)
    old=plan(side='both')
    widened=plan(arity=b+1)
    assert len({ability.token(x) for x in widened['given']})==1
    assert {tuple(r[3]) for r in old['actions']}=={tuple(r[3]) for r in narrow['actions']}
    assert len(narrow['actions'])==m
    assert len(widened['actions'])==2**m-2
    assert all(sum(row[3])==m-1 for row in narrow['actions'])
    for row in widened['actions']:
        task=json.loads(row[1])
        for answer,method in zip(row[3],methods):
            assert ability.score(method,task)['possible']==answer
        assert len(set(task))==(b if sum(row[3])==m-1 else b+1)
    def cost(x):
        q=repair.search(dict(x,budget=m-1),ids,[])
        assert q['possible']
        return q['cost']
    assert cost(narrow)==m-1 and cost(widened)==d
    report=dict(methods=m,base_arity=b,minimum_tests=len(old['actions']),
                global_tests=len(widened['actions']),price=[m-1,d])
    if m==4:
        result=ability.contrast(ability.reach(narrow),ability.reach(widened))
        assert any(result['gain'])
        report.update(gap=result['test'])
    return report


if __name__=='__main__':
    # All comparisons use the same cost of one yes/no capability test.
    out=[grade(m,b) for m,b in [(4,2),(4,3),(5,2),(6,2)]]
    print([(r['methods'],r['base_arity'],r['price']) for r in out])
    path=HERE/'interview.json'
    raw=json.dumps(out,ensure_ascii=False,indent=2)+'\n'
    if '--check' in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)
