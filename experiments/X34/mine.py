"""No parity test, sieve or arithmetic data enters the finite synthesis."""
from collections import Counter
from contextlib import closing
import json
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import dilate
import atlas
import terms as language


def mine(spec):
    result = []
    with closing(atlas.connect()) as db:
        full = language.evaluate(db,'term:mine')['value']
    assert len(full)==len(spec['widths'])
    assert all((r['sites'],r['total'],r['scale'])==(2**d,spec['total'],spec['scale'])
               for r,d in zip(full,spec['widths']))
    for width, model in zip(spec['widths'],full):
        terms = model['intervals']
        sizes = Counter((len(t['on']),len(t['off']),min(map(len,t['reads']))) for t in terms)
        bucket = {k:v for k,v in model.items() if k!='intervals'}
        bucket.update(width=width,terms=len(terms),profiles=[[list(k),v] for k,v in sorted(sizes.items())])
        if terms:
            if width<=3:
                assert all(dilate.check_interval(dilate.binary(width),model,t) for t in terms)
                bucket.update(intervals=terms)
            else:
                bucket['hardest'] = max(terms,key=lambda t:min(map(len,t['reads'])))
        result.append(bucket)
    return result


def write(name,obj):
    (HERE/(name+'.json')).write_text(json.dumps(obj,ensure_ascii=False,sort_keys=True,
                                            separators=(',',':'))+'\n',encoding='utf8')


if __name__=='__main__':
    out = mine(dict(total=2,scale=2,widths=[1,2,3,4]))
    write('motifs',out)
    print(json.dumps(out,ensure_ascii=False))
