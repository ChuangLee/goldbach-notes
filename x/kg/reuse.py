"""Batch prior lookup and reading ledger audit, on the ordinary atlas database.

Example: python3 x/kg/reuse.py C4 rev:SCrect 'gain graph' 1103.2879
         python3 x/kg/reuse.py --audit X25-rectangle
         python3 x/kg/reuse.py --audit-all [X25-]
"""
import argparse
from collections import Counter, defaultdict
import json
import unicodedata

import atlas
import prior
import conclusion
import novelty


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
    coverage = dict(graded=0,forms=0,maps=0,bound=0)
    rows=[]
    for f in facts:
        _,record=content(db,f)
        rows.append((f,record))
        coverage['graded'] += record['grade'] is not None
        coverage['forms'] += 'form' in record
        coverage['maps'] += 'map' in record
        coverage['bound'] += bool(record['basis'])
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
    result=dict(survey=key,explicit=ledger is not None,ok=not(missing or uncited or unlogged),
                missing=missing,uncited=uncited,unlogged=unlogged,knowledge=len(facts),coverage=coverage,
                cards=cards,next=doc['next'])
    result['comparison']=novelty.compare(db,result,rows)
    return result


def audit_all(db,prefix=''):
    """Reconcile each sheet independently, then deduplicate cards across sheets."""
    keys=[key for key, in db.execute("select id from node where kind='survey' order by id")
          if key.startswith('survey:'+prefix)]
    if not keys:
        raise ValueError('no surveys matching '+prefix)
    group=defaultdict(set)
    inferred=[]
    errors={}
    count=0
    coverage=Counter()
    for key in keys:
        try:
            row=audit(db,key)
        except ValueError as exc:
            errors[key]=str(exc)
            continue
        if not row['ok']:
            errors[key]={k:row[k] for k in ('missing','uncited','unlogged') if row[k]}
        if not row['explicit']:
            inferred.append(key)
        count+=row['knowledge']
        coverage.update(row['coverage'])
        for card in row['cards']:
            group[card['stage']].add(card['id'])
    # A paper listed as pending in one sheet may already have been read in another.
    seen=set()
    counts={}
    for stage in ('read','reused','pending','inferred'):
        counts[stage]=len(group[stage]-seen)
        seen.update(group[stage])
    result=dict(sheets=len(keys),knowledge=count,coverage=coverage,distinct_cards=len(seen),
                by_stage=counts,without_ledger=inferred,errors=errors)
    # Early notes can cite a paper directly from a route or a tool. Never turn
    # these into inferred readings of a survey that did not exist at the time.
    if not prefix:
        library={k for k, in db.execute("select id from node where kind='paper'")}
        outside={}
        for p in sorted(library-seen):
            use=db.execute("select a,rel from edge where b=? and rel like 'source:%' order by a,rel",(p,))
            outside[p]=[[a,rel[7:]] for a,rel in use]
            if not outside[p]:
                errors[p]='no survey or direct source link'
        result.update(library=len(library),outside_surveys=outside)
    return dict(ok=not errors,**result)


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
            return
        _,f=content(db,fid)
        facts[fid]=conclusion.view(f)
        for p in f['sources']:
            if p.startswith('paper:'):
                _,b=content(db,p)
                cards[p]={k:b[k] for k in ('access','url','locator','gap')}
    for q in dict.fromkeys(queries):
        row=prior.lookup(db,q,limit)
        same=sorted(aliases.get(name(q),()))
        exact=row['hits'][0] if row['mode']=='id' else None
        direct_ids=row['direct']
        for fid in direct_ids:
            remember(fid)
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
    parser.add_argument('--audit-all',nargs='?',const='',metavar='PREFIX')
    parser.add_argument('-k',type=int,default=5)
    args=parser.parse_args()
    if sum((bool(args.audit),bool(args.queries),args.audit_all is not None))!=1:
        parser.error('specify search terms, --audit SURVEY or --audit-all [PREFIX]')
    db=atlas.connect()
    try:
        if args.audit_all is not None:
            result=audit_all(db,args.audit_all)
        else:
            result=audit(db,args.audit) if args.audit else batch(db,args.queries,args.k)
    finally:
        db.close()
    print(json.dumps(result,ensure_ascii=False,indent=2))
    if not result.get('ok',True):
        raise SystemExit(1)


if __name__=='__main__':
    main()
