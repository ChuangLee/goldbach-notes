"""Byte-priced, literal decision pages with a common correction graph."""
from collections import Counter
import re

import briefing
import kernel
import terms


MAGIC='!B1\t'
LEVEL=dict(zip((*briefing.LEVELS,'link'),'CcDdPp-'))
GUARD={**kernel.GUARD,'settle':'S','why':'Y','via':'V','fact':'F','re':'R',
       'need':'n','tool':'T','smell':'m'}
LINK={'settles':'s','was':'w','replies_to':'r','via:x':'x','grow:break':'b',
      'grow:repair':'p','supersedes':'u','via':'v'}


def key(k):
    if not isinstance(k,str) or not k.startswith(('fact:','il:')) or re.search(r'\s',k):
        raise ValueError('invalid decision identifier')
    return 'F'+k[5:] if k.startswith('fact:') else k[3:]


def restore(k):
    if not k or re.search(r'\s',k):
        raise ValueError('invalid decision identifier')
    return 'fact:'+k[1:] if k.startswith('F') else 'il:'+k


def line(r):
    k,role=r[:2]
    tag=LEVEL[role]
    if k.startswith('fact:'):
        grade,rel,text,scope=r[2:-1]
        head=tag+kernel.GRADE[grade]+kernel.REL[rel]
        fields=[kernel.esc(scope)]
    else:
        grade,text,guard=r[2:-1]
        head=tag+grade
        fields=[GUARD.get(a,'='+a+'=')+kernel.esc(v) for a,v in sorted(guard.items())]
    # A repeated link target is still its original address. Unpack needs no DB.
    links=' '.join(LINK[rel]+key(v) for rel,v in r[-1])
    return '\t'.join([head+' '+key(k)+' '+kernel.esc(text),*fields,links])+'\n'


def parse_line(raw):
    first,*fields,last=raw.split('\t')
    tag,ident,text=first.split(' ',2)
    k=restore(ident)
    r=[k,kernel.flip(LEVEL)[tag[0]]]
    if k.startswith('fact:'):
        scope,=fields
        r.extend([kernel.flip(kernel.GRADE)[tag[1]],kernel.flip(kernel.REL)[tag[2]],
                  kernel.unesc(text),kernel.unesc(scope)])
    else:
        guard={}
        for g in fields:
            if g.startswith('='):
                a,v=g[1:].split('=',1)
            else:
                a,v=kernel.flip(GUARD)[g[0]],g[1:]
            guard[a]=kernel.unesc(v)
        r.extend([tag[1:],kernel.unesc(text),guard])
    r.append([[kernel.flip(LINK)[s[0]],restore(s[1:])] for s in last.split()])
    if line(r)!=raw+'\n':
        raise ValueError('noncanonical decision row')
    return r


def header(info,stamp,before):
    counts=','.join(str(info['total'].get(k,0)) for k in briefing.LEVELS)
    cols=[stamp,format(before,'x'),counts,' '.join(info['use']),' '.join(info['match'])]
    extra={k:info[k] for k in ('conflict','outside','adjacent') if k in info}
    if extra:
        cols.append(terms.code(extra))
    return MAGIC+'\t'.join(cols)+'\n'


def unpack(text):
    if not text.startswith(MAGIC) or not text.endswith('\n'):
        raise ValueError('missing decision page boundary')
    try:
        head,*lines=text[:-1].split('\n')
        stamp,mask,cs,names,hits,*extra=head[len(MAGIC):].split('\t')
        if not re.fullmatch('[0-9a-f]{24}',stamp) or not re.fullmatch('[0-9a-f]+',mask):
            raise ValueError('invalid page stamp')
        counts=[int(n) for n in cs.split(',')]
        if len(counts)!=len(briefing.LEVELS) or min(counts)<0:
            raise ValueError('invalid page counts')
        info=dict(total={k:v for k,v in zip(briefing.LEVELS,counts) if v},
                  use=names.split(),match=hits.split())
        if extra:
            data=terms.decode(extra[0])
            if (not isinstance(data,dict) or set(data)-{'conflict','outside','adjacent'}
                    or ('adjacent' in data and data['adjacent'] is not True)):
                raise ValueError('invalid conflict or outside list')
            info.update(data)
        if header(info,stamp,int(mask,16))!=head+'\n':
            raise ValueError('noncanonical page header')
        rows=[parse_line(s) for s in lines]
        ids={r[0] for r in rows}
        if len(ids)!=len(rows):
            raise ValueError('repeated row')
        needed={k for r in rows for rel,k in r[-1]}-ids
        if needed and not int(mask,16):
            raise ValueError('first page lacks an updated decision')
        given=Counter(r[1] for r in rows if r[1]!='link')
        if any(n>info['total'].get(k,0) for k,n in given.items()):
            raise ValueError('bad role counts')
        return dict(info,stamp=stamp,before=mask,body=rows,
                    remaining=sum(counts)-sum(given.values()),previous=sorted(needed))
    except (KeyError,IndexError,TypeError,ValueError) as exc:
        raise ValueError('invalid decision page') from exc


class Book:
    def __init__(self,index,actions,*,cascade=True,adjacent=False):
        self.info,self.groups,self.rows,self.weights=index.catalog(actions)
        self.links=index.links
        self.parent=None
        if adjacent:
            self.parent=Book(index,actions)
            reached=index.adjacent(self.rows)
            self.info=dict(self.info,adjacent=True)
            self.groups={k:briefing.closure([k],self.links) for k in reached}
            rest=frozenset().union(*self.groups.values())-self.rows.keys()
            for k in rest:
                role=('possible*' if index.priority(k) else 'possible') if k in reached else 'link'
                self.rows[k]=index.row(k,role)
            self.weights={k:(1+len(rest) if index.priority(k) else 1) for k in reached}
            self.info['total']=Counter(self.rows[k][1] for k in reached)
        # A successor is itself a complete decision. Cycles remain indivisible.
        self.support={k:briefing.closure([k],self.links) for k in self.rows
                      if cascade and k not in self.groups}
        self.order=sorted(self.rows,key=lambda k:(self.rows[k][1],k))
        self.render={k:line(r) for k,r in self.rows.items()}
        self.prices={k:len(v.encode()) for k,v in self.render.items()}
        self.stamp=terms.digest([self.info,[self.rows[k] for k in self.order]])[:24]

    def prefix(self,seen):
        labels=Counter(self.rows[k][1] for k in self.groups if k not in seen)
        before=sum(1<<i for i,k in enumerate(self.order) if k in seen)
        return header(dict(self.info,total=labels),self.stamp,before)

    def validate(self,prior):
        if prior is None:
            if self.parent:
                raise ValueError('finish the first book before its neighbors')
            return frozenset()
        p=unpack(prior)
        if self.parent and not p.get('adjacent'):
            if self.parent.validate(prior)!=self.parent.rows.keys():
                raise ValueError('finish the first book before its neighbors')
            return frozenset(self.parent.rows)
        before=int(p['before'],16)
        if self.stamp!=p['stamp'] or before>>len(self.order):
            raise ValueError('stale page, regenerate the first page')
        seen={k for i,k in enumerate(self.order) if before>>i&1}
        if self.parent and not self.parent.rows.keys()<=seen:
            raise ValueError('missing initial decisions')
        if not prior.startswith(self.prefix(seen)) or briefing.closure(seen,self.links)!=seen:
            raise ValueError('incompatible page')
        for row in p['body']:
            k=row[0]
            if k in seen or k not in self.rows or terms.code(self.rows[k])!=terms.code(row):
                raise ValueError('incompatible page body')
            seen.add(k)
        if briefing.closure(seen,self.links)!=seen:
            raise ValueError('incomplete page')
        return frozenset(seen)

    def residual(self,seen,support=False):
        base=self.support if support else self.groups
        return {k:g-seen for k,g in base.items() if k not in seen}

    def minimum(self,seen):
        sizes=(sum(self.prices[t] for t in g) for extra in (False,True)
               for g in self.residual(seen,extra).values())
        return len(self.prefix(seen).encode())+min(sizes,default=0)

    def page(self,budget=4096,after=None):
        seen=self.validate(after)
        head=self.prefix(seen)
        groups=self.residual(seen)
        floor=self.minimum(seen)
        if type(budget) is not int or budget<floor:
            raise ValueError('next complete group requires at least '+str(floor)+' bytes')
        limit=budget-len(head.encode())
        result=briefing.choose(groups,self.prices,self.weights,limit)
        if groups and not result:
            # Only fall back once *every* remaining anchor exceeds this page.
            # The prefix must therefore still contain all updates of each row.
            extra=self.residual(seen,True)
            result=briefing.choose(extra,self.prices,dict.fromkeys(extra,1),limit)
        text=head+''.join(self.render[k] for k in self.order if k in result)
        if (len(text.encode())>budget or (groups and not result) or result&seen
                or self.validate(text)!=(seen|result)):
            raise AssertionError('invalid allocation')
        return text
