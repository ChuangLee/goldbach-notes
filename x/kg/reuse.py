"""Batch prior lookup and reading ledger audit, on the ordinary atlas database.

Example: python3 x/kg/reuse.py C4 rev:SCrect 'gain graph' 1103.2879
         python3 x/kg/reuse.py --audit X25-rectangle
"""
import argparse
from collections import defaultdict
import json
import unicodedata

import atlas
import prior


def name(s):
    return ' '.join(unicodedata.normalize('NFKC',s).casefold().split())


def linked(db,source,rel):
    return [b for b, in db.execute('select b from edge where a=? and rel=? order by b',(source,rel))]


def content(db,key):
    row=db.execute('select kind,body from node where id=?',(key,)).fetchone()
    if not row:
        raise ValueError('unknown evidence node '+key)
    return row[0],json.loads(row[1])


def audit(db,survey):
    key=survey if survey.startswith('survey:') else 'survey:'+survey
    kind,doc=content(db,key)
    if kind!='survey':
        raise ValueError('expected survey')
    refs=defaultdict(list)
    facts=linked(db,key,'records')
    for f in facts:
        for p in linked(db,f,'documented-by'):
            if p.startswith('paper:'):
                refs[p].append(f)
    # Older sheets have no independent reading log. Mark their coverage as inferred.
    ledger=doc.get('reading_log')
    registered={}
    for status,papers in (ledger or {}).items():
        if status not in ('read','reused','pending') or not isinstance(papers,list):
            raise ValueError('invalid reading log '+status)
        for p in papers:
            if p in registered or not p.startswith('paper:'):
                raise ValueError('duplicate or invalid reading '+p)
            registered[p]=status
    missing=[]
    cards=[]
    for p in sorted(set(registered)|set(refs)):
        if not db.execute("select 1 from node where kind='paper' and id=?",(p,)).fetchone():
            missing.append(p)
            continue
        _,card=content(db,p)
        cards.append(dict(id=p,stage=registered.get(p,'inferred'),access=card['access'],
                          locator=card['locator'],facts=refs.get(p,[]),gap=card['gap']))
    uncited=sorted(set(registered)-set(refs))
    unlogged=sorted(set(refs)-set(registered)) if ledger is not None else []
    return dict(survey=key,explicit=ledger is not None,ok=not(missing or uncited or unlogged),
                missing=missing,uncited=uncited,unlogged=unlogged,knowledge=len(facts),
                cards=cards,next=doc['next'])


def batch(db,queries,limit=5):
    """Match exact IDs and sheet aliases independently. No implied proof edges."""
    aliases=defaultdict(set)
    for k,b in db.execute("select id,body from node where kind='survey'"):
        for a in json.loads(b)['aliases']:
            aliases[name(a)].add(k)
    inputs=[]
    facts={}
    cards={}
    scopes={}
    # Include direct source metadata even if a partial-text search ranks other hits higher.
    def remember(fid):
        if fid in facts:
            return [fid]
        newer=[v for v, in db.execute(
            "select a from edge where b=? and rel='supersedes' order by a",(fid,))]
        if newer:
            return [k for n in newer for k in remember(n)]
        _,f=content(db,fid)
        facts[fid]={k:f[k] for k in ('relation','statement','scope','locator','map','sources','targets')
                    if k in f}
        for p in f['sources']:
            if p.startswith('paper:'):
                _,b=content(db,p)
                cards[p]={k:b[k] for k in ('access','url','locator','gap')}
        return [fid]
    for q in dict.fromkeys(queries):
        row=prior.lookup(db,q,limit)
        same=sorted(aliases.get(name(q),()))
        exact=row['hits'][0] if row['mode']=='id' else None
        direct=set()
        if exact:
            if exact.startswith('fact:'):
                direct.add(exact)
            direct.update(linked(db,exact,'compares'))
            direct.update(linked(db,exact,'records'))
            editions=[p for p, in db.execute(
                "select a from edge where b=? and rel='edition-of'",(exact,))]
            for p in [exact]+editions:
                direct.update(f for f, in db.execute(
                    "select a from edge where b=? and rel='documented-by'",(p,)))
        direct_ids=sorted({n for f in direct for n in remember(f)})
        # Broad and partial matches are only leads. Keep them out of the list of direct facts.
        related=set(same)
        related.update(s['id'] for s in row['surveys'] if row['mode']!='some-terms')
        for s in sorted(related):
            if s not in scopes:
                _,doc=content(db,s)
                scopes[s]=dict(scope=doc['scope'],next=doc['next'],records=linked(db,s,'records'))
        inputs.append(dict(query=q,mode=row['mode'],exact=exact,aliases=same,
                           direct=direct_ids,context=sorted(related),hits=row['hits']))
    return dict(queries=inputs,facts=facts,surveys=scopes,readings=cards)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('queries',nargs='*')
    parser.add_argument('--audit')
    parser.add_argument('-k',type=int,default=5)
    args=parser.parse_args()
    if bool(args.audit)==bool(args.queries):
        parser.error('specify search terms or --audit SURVEY')
    db=atlas.connect()
    try:
        result=audit(db,args.audit) if args.audit else batch(db,args.queries,args.k)
    finally:
        db.close()
    print(json.dumps(result,ensure_ascii=False,indent=2))
    if not result.get('ok',True):
        raise SystemExit(1)


if __name__=='__main__':
    main()
