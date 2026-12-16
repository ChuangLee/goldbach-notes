"""A single JSON object or a list on stdin. Use rational strings for fractions."""
import json
import sys
from fractions import Fraction as F

import design
import pool
import radii


def translate(q):
    tag = q['kind']
    if tag == "circles":
        c = radii.infer(q["degree"], q["samples"])
        assert radii.verify(q["degree"], q["samples"], c)
        if c['status']=='sharp':
            R = F(q.get('target_radius',0))
            if R < 0:
                raise ValueError('distance from centre must be nonnegative')
            c['target_bound']=str(radii.value(list(map(F,c['coeff'])),R))
        return c
    if tag == 'grid':
        _,_,rr,rrule=design.design(q['support'], q['q'])
        out=dict(radii=[[str(x) for x in row] for row in rr],relation=rrule)
        if 'caps' in q:
            out.update(design.infer(q['support'], q['q'], q['caps']))
        return out
    if tag == "affine":
        return pool.recover(q['r'],q['R'],q['caps'])
    if tag == 'plan':
        # Only the absolute constant is needed. A pool is admissible when
        # all grouped terms can really be sampled with a common multiplier.
        if q.get("raw"):
            return {"action":"evaluate", "reason":"same_coefficients"}
        if not q['free_columns']:
            return {"action":"check_relations","reason":"shared_phases"}
        if not q.get('can_pool'):
            return {"action":"separate", "reason":"no_common_multiplier"}
        s,r,R=q['columns'],F(q['r']),F(q['R'])
        if type(s) is not int or s<1 or not 0<r<R:
            raise ValueError("need positive column count and 0 < r < R")
        if R<=(2*s-1)*r:
            return {"action":"pool","reason":"invisible_box",
                    "ray":pool.recover(r,R,[0]*(s+1))['ray']}
        if q['phase_policy']=='adversarial':
            return {"action":"pool","reason":"worst_case","rows":2}
        if q['phase_policy']=='chosen':
            return {"action":"compare","reason":"favourable_can_reverse",
                    "test":pool.stress(1,5,[1,2,2],favourable=True)}
        raise ValueError('unknown phase policy')
    raise ValueError('unknown observation kind')


if __name__=='__main__':
    req=json.load(sys.stdin,parse_float=F)
    res=list(map(translate,req)) if isinstance(req,list) else translate(req)
    print(json.dumps(res,ensure_ascii=False,indent=2))
