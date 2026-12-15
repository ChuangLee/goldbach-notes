"""A finite upward-closed family can be an observation, an input or an output.

Names are semantic. Port identification in substitution is deliberate. The
strongest free-matrix conclusion need not be tight under shared constraints.
"""
from functools import reduce
from operator import and_
import logic


def names(xs):
    return isinstance(xs,list) and all(isinstance(x,str) and x for x in xs) and len(set(xs))==len(xs)


def law(terms,ports=None):
    if isinstance(terms,(str,bytes,dict)):
        raise ValueError('expected a family of clauses')
    try:
        terms=list(terms)
    except TypeError as exc:
        raise ValueError('expected a family of clauses') from exc
    if not all(isinstance(s,(list,set,tuple,frozenset)) and names(list(s)) for s in terms):
        raise ValueError('expected clauses of distinct named ports')
    used={x for s in terms for x in s}
    if ports is None:
        ports=sorted(used)
    if not names(ports) or not used<=set(ports):
        raise ValueError('undeclared or repeated port')
    return dict(ports=ports,minimal=[sorted(s) for s in logic.minimal(terms)])


def checked(doc):
    if not isinstance(doc,dict) or set(doc)!={'ports','minimal'} or not isinstance(doc['minimal'],list):
        raise ValueError('expected {ports,minimal}')
    return law(doc['minimal'],doc['ports'])


def infer(data,p=None):
    """Little-endian increasing truth tables. Return a failed edge verbatim."""
    if p is not None or not isinstance(data,dict) or set(data)!={'ports','values'} or not names(data['ports']):
        raise ValueError('expected {ports,values}')
    ports,v=data['ports'],data['values']
    if not isinstance(v,list) or len(v)!=1<<len(ports) or any(x is not None and
            (type(x) not in (bool,int) or x not in (0,1)) for x in v):
        raise ValueError('expected binary table, null for an unknown cell')
    if None in v:
        return dict(incomplete=[i for i,x in enumerate(v) if x is None])
    def decode(i):
        return [x for j,x in enumerate(ports) if i>>j&1]
    terms=[]
    for i in sorted(range(len(v)),key=lambda i:(i.bit_count(),i)):
        if not v[i]:
            continue
        minimal=True
        for j in range(len(ports)):
            if i>>j&1:
                minimal &= not v[i^(1<<j)]
            elif not v[i|(1<<j)]:
                return dict(nonmonotone=[decode(i),decode(i|(1<<j))])
        if minimal:
            terms.append(decode(i))
    return law(terms,ports)


def evaluate(f,observed):
    f=checked(f)
    if not names(observed) or not set(observed)<=set(f['ports']):
        raise ValueError('observation must name available ports')
    return any(set(s)<=set(observed) for s in f['minimal'])


def combine(a,b):
    """Minimise after every composition. [] is false, [[]] is true."""
    if not a or not b:
        return []
    terms=set()
    for x in a:
        for y in b:
            if x.isdisjoint(y):
                return [frozenset()]
            terms.add(x&y)
    return logic.minimal(terms)


def fold(f,r):
    f=checked(f)
    if type(r) is not int or r<1:
        raise ValueError('positive integer repetition count required')
    terms=list(map(frozenset,f['minimal']))
    if len(terms)<2 or r==1:
        return f
    common=reduce(and_,terms)
    if r>=1+len(terms[0])-len(common):
        return law([common],f['ports'])
    out=[frozenset(f['ports'])]
    while r:
        if r&1:
            out=combine(out,terms)
            if len(out)==1 and out[0]==common:
                break
        r>>=1
        if r:
            terms=combine(terms,terms)
    return law(out,f['ports'])


def width(f):
    return max(map(len,checked(f)['minimal']),default=0)


def exchange(f,g):
    """The strongest increasing prediction about F-passing columns given F(G(rows))."""
    d=width(f)
    if not d:
        raise ValueError('outer rule must be nonconstant')
    return fold(g,d)


def substitute(f,children,mode='shared'):
    """Evaluate on the actual names, on fresh copies, or across different conditions."""
    f=checked(f)
    if not isinstance(children,dict) or set(children)!=set(f['ports']):
        raise ValueError('a child is required for every named port')
    children={k:checked(v) for k,v in children.items()}
    if mode=='across':
        if not width(f):
            raise ValueError('outer rule must be nonconstant')
        nameset=set(next(iter(children.values()))['ports'])
        if any(set(g['ports'])!=nameset for g in children.values()):
            raise ValueError('all child rules must be on the same columns')
    elif mode not in ('shared','fresh'):
        raise ValueError('unknown binding mode')
    def rename(k,x):
        return str(len(k))+':'+k+x if mode=='fresh' else x
    labels=sorted({rename(k,x) for k,g in children.items() for x in g['ports']})
    ans=[]
    for s in f['minimal']:
        parts=[[frozenset(rename(k,x) for x in t) for t in children[k]['minimal']] for k in s]
        ans.extend(reduce(combine,parts) if mode=='across' else logic.cross(parts))
    return law(ans,labels)


def report(f):
    """At step k return the least number of common answers among k possibilities."""
    f=checked(f)
    a=list(map(frozenset,f['minimal']))
    cur=a
    sizes=[]
    while cur:
        sizes.append([len(cur),len(cur[0])])
        if len(cur)==1:
            break
        cur=combine(cur,a)
    return dict(ports=len(f['ports']),width=width(f),steps=sizes,
                rho=len(sizes) if cur and not cur[0] else None,
                always=sorted(cur[0]) if cur else None)


def convert(value,ports=None):
    """Lift a bare antichain, decision table, literal table or existing law."""
    if isinstance(value,list):
        if not all(isinstance(s,list) for s in value):
            raise ValueError('expected an array of clauses')
        return law(value,ports)
    if isinstance(value,dict) and set(value)=={'keys','rows'}:
        if not isinstance(value['rows'],list) or not value['rows'] or not all(
                isinstance(r,list) and len(r)==3 and names(r[2]) for r in value['rows']):
            raise ValueError('expected decision rows')
        return law([r[2] for r in value['rows']],ports)
    if ports is not None:
        raise ValueError('only bare families accept a new port list')
    if isinstance(value,dict) and 'values' in value:
        return infer(value)
    return checked(value)


def scan(graph,ids):
    """Route groups are live alternatives only, including conditional obligations."""
    import terms
    if ids:
        def read(k):
            row=terms.evaluate(graph,k)
            f=convert(row['value'])
            if 'minimal' not in f:
                return f
            return dict(report(f),trace=row['sha256'])
        return {k:read(k) for k in ids}
    rows=terms.evaluate(graph,'term:branches')['value']
    out={b:report(law(v)) for b,v in rows.items() if v}
    return dict(root=report(law(terms.evaluate(graph,'term:root')['value'])),
                fixed={k:v['always'] for k,v in out.items()
                       if len(rows[k])>1 and v['always']},
                disjoint=[k for k,v in out.items() if v['rho']==2],
                branches=out)

def probe(f,g):
    """Compile the smallest visible difference into two row rules on common columns.

    If S is a facet on one side, a subset of S absent from the other
    downward closure must hit S minus T for each opposing facet T.
    """
    from panel import cover
    f,g=checked(f),checked(g)
    if set(f['ports'])!=set(g['ports']) or not min(width(f),width(g)):
        raise ValueError('probe needs nonconstant laws on the same named ports')
    best=None
    for side,(a,b) in enumerate(((f,g),(g,f))):
        other=list(map(frozenset,b['minimal']))
        for s in a['minimal']:
            if any(t.issuperset(s) for t in other):
                continue
            rows=[sum(1<<i for i,t in enumerate(other) if x not in t) for x in s]
            face,_=cover(rows,s,len(other))
            key=(len(face),face,side,s)
            if best is None or key<best:
                best=key
    if best is None:
        return dict(equal=True)
    t,face,side,witness=best
    columns=[str(i) for i in range(max(2,t))]
    active=law([columns[:i]+columns[i+1:] for i in range(t)],columns)
    fixed=law([columns],columns)
    # To omit the first t columns one needs t distinct active rows.
    query={x:active if x in face else fixed for x in f['ports']}
    answers=[side==0,side==1]
    return dict(equal=False,face=face,witness=witness,columns=len(columns),
                homogeneous=[width(f),width(g)],rules=query,
                test=columns[t:],answers=answers)
