"""Surface the prior-art work still needed for a claim. Never infer priority."""
import json

TASK = '给出潜力判断前，联网查别名、同构与更强原定理，代入同一量词和资源。逐项写出已知推论、剩余问题和能推翻它的检验。'


def surveys(db, name):
    key = 'survey:' + name.removeprefix('survey:')
    return [k for k, in db.execute(
        "select id from node where kind='survey' and (id=? or substr(id,1,?)=?) order by id",
        (key, len(key)+1, key+'-'))]


def reports(db, name):
    import reuse
    sheets = surveys(db, name)
    return dict(task=TASK, work=name, sheets=[reuse.audit(db, k)['comparison'] for k in sheets],
                missing=[] if sheets else ['未登记命题对照'])


def related(db, fid):
    """A later map may address only one clause of an older statement."""
    for key, body in db.execute(
            "select a,body from edge join node on a=id where b=? and rel='documented-by' "
            "and kind='knowledge' order by a", (fid,)):
        row = json.loads(body)
        if row['relation'] in ('same', 'implied') or 'contrast' in row:
            yield key


def prompt(db, work, seeds):
    links = []
    for fid in dict.fromkeys(x for x in seeds if x.startswith('fact:')):
        for parent in related(db, fid):
            links.append([fid, parent])
            if len(links) == 2:
                break
        if len(links) == 2:
            break
    return dict(task=TASK, see=links, check='think novelty '+(work or 'ROUND'))


def compare(db, ledger, records):
    """Keep the old ledger's ok (bookkeeping) separate from every comparison."""
    cards = {c['id']: c for c in ledger['cards']}
    out = dict(survey=ledger['survey'], ledger_ok=ledger['ok'], mapped=[], residual=[],
               gaps=[], indirect=[], follow={}, pending=[], details=[], next=ledger['next'])
    for paper, card in cards.items():
        if card['stage'] == 'pending':
            out['pending'].append(paper)
    for fid, f in records:
        relation = f['relation']
        cross = f.get('contrast')
        mapped = relation in ('same', 'implied')
        if not (mapped or cross or relation == 'local'):
            continue
        links = list(related(db, fid))
        if links:
            out['follow'][fid] = links
        if not (mapped or cross):
            out['gaps'].append(fid)
            continue
        refs = f['basis'] if mapped else cross['from']
        entry = dict(id=fid, statement=f['statement'], relation=relation,
                     via=f['map'] if mapped else cross['via'], sources=refs)
        if cross:
            entry.update(delta=cross['delta'], test=cross['test'])
        origins = [cards[k] for k in refs if k in cards]
        entry['readings'] = [[c['id'], c['stage'], c['access'], c['locator']] for c in origins]
        if not origins or len(origins) != len(refs) or any(
                c['stage'] not in ('read', 'reused') or
                c['access'] not in ('preprint', 'text') or
                not c['locator'].strip() for c in origins):
            out['indirect'].append(fid)
        out['mapped' if mapped else 'residual'].append(fid)
        out['details'].append(entry)
    return out
