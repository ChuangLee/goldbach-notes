"""Finite affine reports. Compare operators, not names or word embeddings.
Read only small literal matrices. Never evaluate an expression from the corpus.
"""
import ast
from fractions import Fraction
from itertools import permutations,product


def rectangular(a):
    return (isinstance(a,list) and 2<=len(a)<=12 and isinstance(a[0],list)
            and 2<=len(a[0])<=12 and all(isinstance(r,list) and len(r)==len(a[0])
            and all(type(v) is int for v in r) for r in a))


def dual(words):
    """For d+1 affinely independent d-bit words, recover their multiplicities
    from total and first margins. Rows correspond to the given word order.
    """
    n=len(words)
    if not (2<=n<=12 and all(isinstance(r,list) and len(r)==n-1 and
            all(type(x) is int and x in (0,1) for x in r) for r in words)):
        raise ValueError('expected d+1 rows of d bits')
    a=[[Fraction(1 if i==0 else w[i-1]) for w in words]+
       [Fraction(i==j) for j in range(n)] for i in range(n)]
    for i in range(n):
        j=next((j for j in range(i,n) if a[j][i]),None)
        if j is None:
            raise ValueError('dependent reports')
        a[i],a[j]=a[j],a[i]
        a[i]=[x/a[i][i] for x in a[i]]
        for j in range(n):
            if j!=i:
                a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    from math import lcm
    den=lcm(*(x.denominator for row in a for x in row[n:]))
    return dict(den=den,matrix=[[int(v*den) for v in row[n:]] for row in a])


def literals(tree):
    seq=(ast.Tuple,ast.List)
    def integer(node):
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,ast.USub):
            v=node.operand
            return -v.value if isinstance(v,ast.Constant) and type(v.value) is int else None
        if isinstance(node,ast.Constant) and type(node.value) is int:
            return node.value
    parents={}
    for n in ast.walk(tree):
        if isinstance(n,(ast.Assign,ast.AnnAssign)):
            value=n.value
            parents[value]=n
            # Record the enclosing assignment of the literal argument. No
            # imports or type conversions are assumed to be executed here.
            if (isinstance(value,ast.Call) and value.args and
                    isinstance(value.func,ast.Attribute) and value.func.attr in ('array','asarray')):
                parents[value.args[0]]=n
    for f in ast.walk(tree):
        if not (isinstance(f,seq) and 2<=len(f.elts)<=12 and
                all(isinstance(r,seq) and 2<=len(r.elts)<=12 for r in f.elts)):
            continue
        a=[[integer(x) for x in r.elts] for r in f.elts]
        if rectangular(a):
            decl=parents.get(f)
            name=''
            if decl:
                var=decl.target if isinstance(decl,ast.AnnAssign) else decl.targets[0]
                if isinstance(var,ast.Name):
                    name=var.id
            yield dict(name=name,line=f.lineno,column=f.col_offset,matrix=a)


def substitute(mat,order,flip):
    """Column zero is the constant. Old bit i reads new bit order[i] XOR flip[i]."""
    d=len(mat[0])-1
    if sorted(order)!=list(range(d)) or len(flip)!=d or not set(flip)<={0,1}:
        raise ValueError('expected a signed permutation')
    result=[]
    for row in mat:
        r=[row[0]]+[0]*d
        for i,(j,b) in enumerate(zip(order,flip)):
            v=row[i+1]
            r[0]+=b*v
            r[1+j]=v*(1-2*b)
        result.append(r)
    return result


def match(want,stored):
    """Exact equality after a change of input reports and reordering the outputs."""
    if not rectangular(want) or len(want[0])>7 or not rectangular(stored):
        raise ValueError('small integer matrices, up to six variable inputs')
    if len(stored)!=len(want) or len(stored[0])!=len(want[0]):
        return
    def invariant(m):
        return sorted(sorted(map(abs,r[1:])) for r in m)
    if invariant(want)!=invariant(stored):
        return
    target=sorted(want)
    d=len(want[0])-1
    for perm in permutations(range(d)):
        for flip in product(range(2),repeat=d):
            r=substitute(stored,perm,flip)
            if sorted(r)==target:
                used=set()
                order=[]
                for v in want:
                    j=next(j for j,a in enumerate(r) if v==a and j not in used)
                    used.add(j)
                    order.append(j)
                return dict(perm=list(perm),flip=list(flip),rows=order)


def expressions(form,path=()):
    if isinstance(form,list):
        yield list(path),form
        if form[0]!='mat':
            for i,item in enumerate(form[1:],1):
                yield from expressions(item,path+(i,))


def search(db,request):
    """A query may originate in an observation, an executable or a survey.
    Normalize each mathematical expression as a whole before taking subterms.
    A local matrix match carries the enclosing guard and does not fuse records.
    """
    import conclusion
    from terms import decode
    if not isinstance(request,dict):
        raise ValueError('expected a matrix, words or mathematical form')
    forms=[]
    for k,raw,path in db.execute("select id,t,path from unit where kind='knowledge' order by id"):
        t=decode(raw)
        if isinstance(t[4],list):
            forms.append((k,t,path,conclusion.canonical(t[4][1])))
    if 'form' in request:
        want=conclusion.canonical(request['form'])
        same=[dict(id=k,in_form=where,at=path,guard=t[3],status=t[1])
              for k,t,path,f in forms for where,v in expressions(f)
              if conclusion.canonical(v)==want]
        return dict(goal=want,same=same,operators=[
            dict(in_goal=p,matches=search(db,{'matrix':v[1]}))
            for p,v in expressions(want) if v[0]=='mat' and rectangular(v[1]) and len(v[1][0])<=7])
    if 'words' in request:
        goal=dual(request['words'])
    elif 'matrix' in request:
        goal=dict(den=request.get('den',1),matrix=request['matrix'])
    else:
        raise ValueError('missing words, matrix or form')
    if type(goal['den']) is not int or goal['den']<=0:
        raise ValueError('expected positive integer denominator')
    if not rectangular(goal['matrix']) or len(goal['matrix'][0])>7:
        raise ValueError('expected a matrix with at most six variables')
    hits=[]
    for k,raw,path in db.execute("select id,t,path from unit where kind='matrix' order by id"):
        r=decode(raw)[4]
        witness=match(goal['matrix'],r['matrix'])
        if witness:
            hits.append(dict(id=k,at=path,name=r['name'],matrix=r['matrix'],change=witness))
    records=[]
    for k,t,path,f in forms:
        for where,v in expressions(f):
            if v[0]=='mat' and rectangular(v[1]):
                witness=match(goal['matrix'],v[1])
                if witness:
                    records.append(dict(id=k,at=path,guard=t[3],status=t[1],
                                        in_form=where,matrix=v[1],change=witness))
    return dict(goal=goal,candidates=hits,records=records,
                scope='Numerators with constant column first. Check denominator, domain and site reuse separately.')
