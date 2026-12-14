"""Which observations identify a family and which merely preserve its answers?

The same compiler accepts experiment libraries and truth tables. All rows of
a positive observation must be present. Absence of a record has no truth value.
"""
import delta
import logic


def sets(xs):
    if not isinstance(xs,(list,tuple,set,frozenset)) or not all(type(x) is str and x for x in xs):
        raise ValueError('expected string ids')
    return frozenset(xs)


def compile_table(table,at,vocabulary=()):
    """All minimal positive inputs preserving the chosen outputs. No guessing."""
    if not isinstance(table,dict) or not table:
        raise ValueError('a nonempty table is required')
    q=sets(at)
    if len(q)>32:
        raise ValueError('at most 32 observations per identification')
    rows={}
    for k,r in table.items():
        if not isinstance(k,str) or not k or not isinstance(r,(list,tuple)) or len(r)!=2:
            raise ValueError('each record needs an id and [inputs,outputs]')
        rows[k]=sets(r[0]),sets(r[1])
    if not q<=sets(vocabulary).union(*(v[0] for v in rows.values())):
        raise ValueError('unknown observation')
    misses={k:q-x for k,(x,y) in sorted(rows.items())}
    yes=[k for k,v in misses.items() if not v]

    def keys(rejected):
        cuts=[misses[k] for k in rejected]
        groups=delta.blocker(cuts,limit=125000)
        ans=[]
        for g in groups:
            # A row brought back by each single deletion. It was absent before.
            witness={v:next(k for k in rejected if misses[k]&g=={v}) for v in sorted(g)}
            ans.append([sorted(g),witness])
        return ans

    result=dict(at=sorted(q),match=yes)
    if not yes:
        # The observed combination never occurred. Report obstructions and
        # inclusion-minimal deletions restoring support, with the newly hit rows.
        result['conflict']=keys(list(misses))
        result['restore']=[[sorted(d),[k for k,m in misses.items() if m==d]]
                           for d in logic.minimal(misses.values())]
        return result
    union=frozenset().union(*(rows[k][1] for k in yes))
    common=frozenset.intersection(*(rows[k][1] for k in yes))
    result.update(all=sorted(common),some=sorted(union-common))
    result['identify']=keys([k for k,d in misses.items() if d])
    result['retain']=keys([k for k in misses if not common<=rows[k][1]])
    result['answers']=keys([k for k in misses if not common<=rows[k][1]<=union])
    return result


def solve(table,p):
    if not isinstance(p,dict) or set(p)!={'at'}:
        raise ValueError('expected at')
    return compile_table(table,p['at'])
