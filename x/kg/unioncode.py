"""Zero-suppressed decision diagram of missing coordinates.

At budget t take each cut, erase at most t entries of it and close the
resulting family under unions. Its members are precisely the complements
of the class maxima. Use paths in that diagram as enumerative codes.
"""
from functools import lru_cache

from pivotal import Memory,components


class Diagram:
    def __init__(self,n,limit=650000):
        self.n=n
        self.limit=limit
        self.nodes=[(n,0,0),(n,0,0)]
        self.sizes=[0,1]
        self.ids={}
        # Per-instance caches. No graph is retained by a global memoizer.
        self.either=lru_cache(maxsize=190000)(self._either)
        self.containing=lru_cache(maxsize=190000)(self._containing)

    def node(self,i,a,b):
        if b==0:
            return a
        tpl=(i,a,b)
        if tpl not in self.ids:
            if len(self.nodes)>=self.limit:
                raise ValueError('decision diagram node budget exceeded')
            self.ids[tpl]=len(self.nodes)
            self.nodes.append(tpl)
            self.sizes.append(self.sizes[a]+self.sizes[b])
        return self.ids[tpl]

    def _either(self,a,b):
        if not a or a==b:
            return b
        if not b:
            return a
        i,l,h=self.nodes[a]
        j,u,v=self.nodes[b]
        if i<j:
            return self.node(i,self.either(l,b),h)
        if i>j:
            return self.node(j,self.either(a,u),v)
        return self.node(i,self.either(l,u),self.either(h,v))

    def _containing(self,a,b):
        """Keep the members of a which contain some member of b."""
        if a==0 or b==0:
            return 0
        if b==1 or a==b:
            return a
        i,l,h=self.nodes[a]
        j,u,v=self.nodes[b]
        if i<j:
            return self.node(i,self.containing(l,b),self.containing(h,b))
        if i>j:
            return self.containing(a,u)
        return self.node(i,self.containing(l,u),self.containing(h,self.either(u,v)))

    def fragments(self,indices,t):
        """One cut offers the empty set or any fragment missing <= t elements.
        Unions of several fragments of the same cut are fragments again.
        """
        depth=min(t,len(indices))
        prev=[1]*(depth+1)
        for i in reversed(indices):
            prev=[self.node(i,prev[k-1] if k else 0,v) for k,v in enumerate(prev)]
        return self.either(1,prev[-1])

    def compile(self,cuts,t):
        generators=1
        free=set()
        keep=[]
        for c in cuts:
            if len(c)<=t+1:
                free.update(c)
            else:
                keep.append(c)
        if free:
            keep=[c for c in keep if not free.issuperset(c)]+[(i,) for i in free]
        for c in sorted(keep,reverse=True):
            generators=self.either(generators,self.fragments(c,t))
        return self.span(generators)

    def product_cuts(self,factors):
        """One cut from each disjoint block, with no member expanded globally."""
        root=1
        for family in reversed(factors):
            all_choices=0
            for c in family:
                node=root
                for i in reversed(c):
                    node=self.node(i,0,node)
                all_choices=self.either(all_choices,node)
            root=all_choices
        return root

    def shadow(self,cuts,t):
        """Shared deletion budget across factors, including an erased last bit."""
        @lru_cache(None)
        def drop(z,k):
            if z<2 or not k:
                return z
            i,l,h=self.nodes[z]
            return self.node(i,self.either(drop(l,k),drop(h,k-1)),drop(h,k))
        ans=drop(cuts,t)
        drop.cache_clear()
        return ans

    def span(self,generators):
        @lru_cache(None)
        def closure(a):
            if a<2:
                return 1
            i,l,h=self.nodes[a]
            # To contain i, a union needs one generator containing i.
            # Thereafter it may use any generator, projected off i.
            low=closure(l)
            rest=closure(self.either(l,h))
            z=h
            while z>=2:
                z=self.nodes[z][1]
            # rest is union-closed and already contains h. Joining
            # h to rest is exactly the filter "contains some member of h".
            high=rest if z else self.containing(rest,h)
            return self.node(i,low,high)
        root=closure(generators)
        closure.cache_clear()
        self.containing.cache_clear()
        self.either.cache_clear()
        return root

    def reduce(self,root):
        """Drop construction intermediates. Keep numbering independent of their order."""
        old=self.nodes
        self.nodes=old[:2]
        self.sizes=[0,1]
        self.ids.clear()
        mapped={0:0,1:1}
        def visit(k):
            if k not in mapped:
                i,l,h=old[k]
                mapped[k]=self.node(i,visit(l),visit(h))
            return mapped[k]
        return visit(root)

    def rank(self,root,subset):
        value=0
        remaining=set(subset)
        while root>=2:
            i,l,h=self.nodes[root]
            if i in remaining:
                value+=self.sizes[l]
                remaining.remove(i)
                root=h
            else:
                root=l
        if root!=1 or remaining:
            raise ValueError('set is not in the union family')
        return value

    def unrank(self,root,code):
        if type(code) is not int or not 0<=code<self.sizes[root]:
            raise ValueError('code is not assigned')
        s=set()
        while root>=2:
            i,l,h=self.nodes[root]
            if code<self.sizes[l]:
                root=l
            else:
                code-=self.sizes[l]
                s.add(i)
                root=h
        return s


def ordering(cuts):
    """Keep independent factors contiguous. Group identical incidence columns."""
    out=[]
    for group in components(cuts):
        sub=[h for h in cuts if h<=group]
        out.extend(sorted(group,key=lambda x:(tuple(i for i,c in enumerate(sub) if x in c),x)))
    return out


class Code:
    def __init__(self,menu,t):
        if type(t) is not int or t<0:
            raise ValueError('nonnegative erasure budget required')
        self.menu=menu
        self.t=t
        scalar=isinstance(menu,Memory)
        order=([x for b in reversed(menu.parts) for x in sorted(b.atoms)]
               if scalar else ordering(list(menu.height)))
        self.index={x:i for i,x in enumerate(order)}
        self.order=order
        self.graph=Diagram(len(order))
        if scalar:
            cuts=[[sorted(self.index[x] for x in h) for h in b.cuts] for b in reversed(menu.parts)]
            product=self.graph.product_cuts(cuts) if menu.paths!=[frozenset()] else 0
            self.generators=self.graph.sizes[product]
            root=self.graph.span(self.graph.shadow(product,t))
        else:
            cuts=[tuple(sorted(self.index[x] for x in h)) for h in menu.height]
            self.generators=len(cuts)
            root=self.graph.compile(cuts,t)
        self.allocated=len(self.graph.nodes)
        self.root=self.graph.reduce(root)
        self.size=self.graph.sizes[self.root]
        self.width=(self.size-1).bit_length()
        from terms import digest
        # Bind the codec, not the names of questions. Two menus with
        # identical generators may decode the same state to different answers.
        self.key=digest(['root' if scalar else 'menu',t,order,cuts])

    def pack(self,a):
        v=self.menu.close(a,self.t)
        rank=self.graph.rank(self.root,(self.index[x] for x in self.menu.atoms-v))
        return dict(key=self.key,t=self.t,bits=format(rank,'0'+str(self.width)+'b') if self.width else '')

    def unpack(self,packet):
        if not isinstance(packet,dict):
            raise ValueError('expected a packet')
        w=packet.get('bits')
        if packet.get('key')!=self.key or type(packet.get('t')) is not int or packet['t']!=self.t:
            raise ValueError('wrong question codebook')
        if not isinstance(w,str) or len(w)!=self.width or set(w)-set('01'):
            raise ValueError('invalid binary code')
        ids=self.graph.unrank(self.root,int(w or '0',2))
        return self.menu.atoms-{self.order[i] for i in ids}

    def summary(self):
        return dict(t=self.t,classes=self.size,bits=self.width,nodes=len(self.graph.nodes)-2)

    def step(self,packet,action,after=None):
        a=self.unpack(packet)
        if not isinstance(action,(list,tuple)) or len(action)!=2:
            raise ValueError('expected a pair [add|erase,address]')
        op,x=action
        if type(x) not in (int,str) or x not in self.menu.atoms:
            raise ValueError('unknown coordinate')
        if op=='add':
            return self.pack(a|{x})
        if op=='erase' and self.t>0:
            if after is None:
                after=Code(self.menu,self.t-1)
            if after.menu is not self.menu or after.t!=self.t-1:
                raise ValueError('wrong continuation')
            return after.pack(a-{x})
        raise ValueError('unknown operation or insufficient erasure budget')


def solve(data,request):
    from observer import Menu
    if not isinstance(request,dict):
        raise ValueError('expected a coding request')
    scalar=request.get('single',False)
    if type(scalar) is not bool:
        raise ValueError('single must be a Boolean')
    menu=Memory(data) if scalar else Menu(data)
    if 'start' in request and 'packet' in request:
        raise ValueError('use either a starting state or a prior packet')
    p=request.get('packet')
    if 'packet' in request and (not isinstance(p,dict) or 't' not in p):
        raise ValueError('expected a packet with a budget')
    t=request.get('t',p['t'] if p is not None else 0)
    book=Code(menu,t)
    if p is None and 'start' not in request:
        if request.get('ops'):
            raise ValueError('updates require an initial state')
        return book.summary()
    if p is None:
        p=book.pack(request['start'])
    def emit():
        a=book.unpack(p)
        answer=menu.truth(a) if scalar else dict(zip(menu.names,menu.evaluate(menu.cuts,a)))
        return dict(packet=p,answer=answer)
    out=[emit()]
    for op in request.get('ops',[]):
        after=Code(menu,book.t-1) if isinstance(op,(list,tuple)) and op and op[0]=='erase' and book.t>0 else book
        p=book.step(p,op,after)
        book=after
        out.append(emit())
    return out
