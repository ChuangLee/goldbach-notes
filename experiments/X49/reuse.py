"""Replay closed-family experiment design on X40 laws and X49 queries."""
from itertools import product
from pathlib import Path
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "x/kg"),str(HERE.parent/'X40')]
from panel import plan
import discover as d


def old():
    words = list(product(('or','and'),('outer','inner','dual.outer','dual.inner'),
            (src+'.'+a for src in ('outer','inner') for a in d.features((1,),3))))
    names = [' '.join(w) for w in words]
    cases = sorted(product(d.families(3),repeat=2),
                   key=lambda pair:(sum(x.bit_count() for f in pair for x in f),pair))
    tests = [[str(j),[d.predict(w,f,g,3) for w in words]] for j,(f,g) in enumerate(cases)]
    # The complete panel is fixed before asking which word wins.
    panel = plan(dict(worlds=names,tests=tests))
    print('X40', panel['classes'],panel['calls'],panel['states'],flush=True)
    ids = [int(a['name']) for a in panel['selected']]
    def select(values):
        return [i for i in range(len(words)) if all(tests[j][1][i]==v for j,v in values)]
    truth = {(f,g):a for f,g,a in d.oracle(3)}
    chosen = [(j,truth[cases[j]]) for j in ids]
    wins = select(chosen)
    assert len(wins) == 1
    w = wins[0]
    assert all(tests[j][1][w] == truth[pair] for j,pair in enumerate(cases))
    narrow = plan(dict(worlds=names,tests=tests,against=names[w]))
    # Covering every pair in the grammar leaves an outside rule free
    # to match the panel. Keep a concrete change, then open the input size.
    def impostor(f,g,n):
        return d.fold(g, min(3,d.features(f,n)['longest']))
    assert all(impostor(f,g,3)==a for (f,g),a in truth.items())
    err = None
    exact,miss = 0,0
    for f,g,a in d.oracle(4):
        exact += 1
        assert d.predict(words[w],f,g,4) == a
        if impostor(f,g,4)!=a:
            miss+=1
            if err is None:
                err=dict(f=f,g=g,true=a,capped=impostor(f,g,4))
    assert miss and err
    previous = json.loads((HERE.parent/'X40/discovery.json').read_text())['synthesis']
    assert previous['programs']==[list(words[w])]
    # Charge *all* requested prediction calls, and explicitly name the
    # full audit beyond the selected calls.
    earlier = 0
    fits = list(range(len(words)))
    skips = 0
    endpoint = None
    for j,pair in enumerate(cases):
        if len(fits)==1:
            break
        earlier += len(fits)
        if len(set(tests[j][1][i] for i in fits))==1:
            skips+=1
            continue
        fits = [i for i in fits if tests[j][1][i]==truth[pair]]
        endpoint=j
    assert fits==wins
    for panel_doc in (panel,narrow):
        for t in panel_doc['selected']:
            t['pair']=cases[int(t['name'])]
    return dict(space=len(words),menu=len(cases),menu_predictions=len(words)*len(cases),
                table_sha256=hashlib.sha256(json.dumps(tests,separators=(',',':')).encode()).hexdigest(),
                all=panel,replay=chosen,winner=names[w],known_winner=narrow,
                earlier=dict(calls=len(previous['questions']),last_index=endpoint,
                             predicted_before_one=earlier,skipped=skips),
                outside=dict(rule='cap outer width at 3',matches_three=len(cases),
                             checked_four=exact,wrong_four=miss,first=err))


def other():
    # These are *only* the exhibited menus. X49 separately proves lower
    # bounds over arbitrary queries. Single failures suffice for this audit.
    data = json.loads((HERE/'cases.json').read_text())
    singles = [v['missing'][0] for v in data['cases'] if len(v['missing'])==1]
    doc = dict(worlds=['good']+list(map(str,singles)),against='good',tests=[])
    for group in ('hamming','peak3'):
        for j,t in enumerate(data[group]):
            doc['tests'].append([group+str(j), [True]+[s not in t['bits'] for s in singles],t['r']])
    for s in singles:
        doc['tests'].append(['alone'+str(s),[True]+[s!=v for v in singles],(s.bit_count()-1)//2])
    priced = plan(dict(doc,peak=3))
    print('peak',priced['calls'],priced['states'],flush=True)
    free = plan(doc)
    assert (free['calls'],priced['calls']) == (15,64)
    for item in (free,priced):
        assert item['load']==192
    return dict(full=free,restricted=priced)


if __name__ == '__main__':
    answer = dict(X40=old(),X49=other())
    text=json.dumps(answer,separators=(',',':'),sort_keys=True)+'\n'
    path=HERE/'reuse.json'
    if '--check' in sys.argv:
        assert text==path.read_text()
    else:
        path.write_text(text)
