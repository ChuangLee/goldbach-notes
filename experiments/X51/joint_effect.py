"""Co-sensitivity mutation. Enumerate all equal-size switches at CAP first."""
from collections import Counter
from copy import deepcopy
from itertools import combinations,product
from pathlib import Path
import sys,json
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import copivot,visibility,logic,terms


def read(file):
    return json.loads((HERE/file).read_bytes())


def frame():
    d=read('visible-input.json')
    add=read('bridge-delta.json')['nodes']
    assert not (d[1].keys()&add.keys())
    d[1].update(add)
    return d


def incidence(tasks):
    return {k:[sorted(Counter(len(s) for s in group).items()),
               sorted(Counter((a,len(s)) for s in group for a in s).items())]
            for k,group in tasks.items()}


def profile(info):
    # Complementary checker below ignores co-sensitivity code entirely.
    out={}
    for a,entry in info['changes'].items():
        out[a]=[entry['groups'],sorted([list(pair) for pair in combinations(entry['groups'],2)
                        if any(set(pair)<=set(r['flip']) for r in entry['maximal'])])]
    return out


def direct(tasks):
    # Independent simultaneous test: choose one term per goal, then check
    # both answers of every goal, with no use of the basis or blocker.
    sets={k:[set(s) for s in v] for k,v in tasks.items()}
    out={}
    for a in sorted(set().union(*(s for table in sets.values() for s in table))):
        pos={k:[s for s in v if a in s] for k,v in sorted(sets.items()) if any(a in s for s in v)}
        faces=set()
        for n in range(len(pos)+1):
            for ask in combinations(pos,n):
                for row in product(*(pos[k] for k in ask)):
                    yes=set().union(*row)
                    if all(any(s<=yes for s in sets[k]) and
                           not any(s<=yes-{a} for s in sets[k]) for k in ask):
                        faces.add(ask)
                        break
        out[a]=[list(t) for t in sorted(faces) if all(tuple(sorted(t+(k,))) not in faces
                                                    for k in pos if k not in t)]
    return out


def facets(result):
    return {a:sorted(t['flip'] for t in item['maximal']) for a,item in result['changes'].items()}


def arrangements(rows):
    for s,t in combinations(rows,2):
        if len(s)!=len(t):
            continue
        for a,b in product(sorted(set(s)-set(t)),sorted(set(t)-set(s))):
            switch=[sorted(set(s)-{a}|{b}),sorted(set(t)-{b}|{a})]
            if sorted(switch)!=sorted([s,t]):
                yield [s,t],switch


def switch(tasks,where,edits):
    remove,insert=edits
    result=dict(tasks)
    for goal in where:
        edited=[r for r in tasks[goal] if r not in remove]+insert
        if len(edited)!=len(tasks[goal]) or len(visibility.group(edited))!=len(edited):
            return None
        result[goal]=sorted(edited,key=copivot.key)
    return result


def recover(tasks,wanted,a):
    # Every trial that flips the group must have all its positive witnesses.
    pool=[[set(r)-{a} for r in tasks[k] if a in r] for k in wanted]
    contexts={frozenset().union(*choice) for choice in product(*pool)}
    def accepts(c):
        return all(not any(set(r)<=c for r in tasks[k]) for k in wanted)
    return copivot.ordered(logic.minimal(c for c in contexts if accepts(c)))


def run(frame):
    ref=visibility.scan(frame)
    tasks=copivot.formulas(ref['tree'])
    verified=copivot.project(ref)
    assert direct(tasks)==facets(verified)
    compare=profile(verified)
    obs=incidence(tasks)
    cases=[]
    for edits in arrangements(tasks['rev:CAP']):
        rec=dict(switch=edits)
        for name,goals in [('cap',['rev:CAP']),('root',['rev:R0']),('both',['rev:CAP','rev:R0'])]:
            alt=switch(tasks,goals,edits)
            if alt is None:
                rec[name]=None
                continue
            assert incidence(alt)==obs
            seen=copivot.solve(dict(tasks=alt))
            still=compare==profile(seen)
            gain=[]
            for g in verified['exceptions']:
                on=recover(alt,g['group'],g['premise'])
                if on:
                    gain.append(dict(premise=g['premise'],group=g['group'],minimal=on))
            rec[name]=dict(same_single_pair=still,restored=gain,
                           holes=seen['summary']['minimal_impossible'])
        cases.append(rec)
    table={k:sum(bool(t[k] and t[k]['same_single_pair'] and t[k]['restored']) for t in cases)
           for k in ('cap','root','both')}
    chosen=next((t for t in cases if t['both'] and t['both']['same_single_pair']
                 and t['both']['restored']),None)
    if chosen:
        alt=switch(tasks,['rev:CAP','rev:R0'],chosen['switch'])
        assert direct(alt)==facets(copivot.solve(dict(tasks=alt)))
    return dict(summary=verified['summary'],holes=verified['exceptions'],
                observation=[terms.digest(obs),terms.digest(compare)],
                facets=terms.digest(facets(verified)),I7=verified['changes']['o:I7'],
                attempts=cases,success=table,chosen=chosen)


if __name__=='__main__':
    if '--live' in sys.argv:
        import atlas
        print(terms.code(copivot.project(visibility.scan(atlas.dataset()))['exceptions']))
    else:
        ans=run(frame())
        print(ans['summary'],ans['success'],(ans['chosen'] or {}).get('switch'))
        dst=HERE/'joint_effect.json'
        text=terms.code(ans)+'\n'
        if '--check' in sys.argv:
            assert dst.read_text()==text
        else:
            dst.write_text(text)
