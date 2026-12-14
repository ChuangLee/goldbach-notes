"""Single-vector attainments and rational lower envelopes for the AP argument."""
from fractions import Fraction as Q
from trial import HERE,vm,sys
import reflection
sys.path.insert(0,str(HERE.parent/'X28'))
from limits import Grid,decimal


def constants():
    g=Grid()
    out={}
    for k,t,delta in ((6,Q(1,2),0),(6,Q(422,1000),'77/1000'),
                      (8,Q(1,2),0),(8,Q(293,1000),'206/1000')):
        if delta:
            assert Q(delta)+t<Q(1,2)
        j=g.idx(k*t)
        a=Q(g.low[0][j],g.unit)/t
        b=Q(g.high[1][j],g.unit)/t
        r=g.mass(k)[0]-1
        assert a*r>b and a>2
        out[f'{k}/{delta}']={name:str(decimal(v,up)) for name,v,up in (
            ('mass_lower',r,False),('screen_lower',a,False),('screen_upper',b,True),
            ('spare_lower',a*r-b,False))}
    return out


def tests():
    rows=[]
    for n in (2**20+2,2**20+32,2**20+58):
        for k in (6,8):
            src=reflection.Source(n,k)
            for q in (210,2310,4096,32768):
                obj=src.lock(q)
                rec=obj.compare()
                # An endpoint formula for every occupied cell, with untouched complement.
                assert rec['worlds']['avoid']['pairs']<=rec['worlds']['real']['pairs']
                assert rec['worlds']['align']['pairs']>=rec['worlds']['real']['pairs']
                rows.append(rec)
    return rows


if __name__=='__main__':
    result=dict(constants=constants(),rows=tests())
    text=vm.encode(result)+'\n'
    f=HERE/'orbits.json'
    if '--write' in sys.argv:
        f.write_text(text)
    if f.read_text()!=text:
        raise ValueError('changed single-vector assignments')
    print(result['constants'])
    for r in result['rows'][:4]:
        print(r['n'],r['k'],r['q'],[z['pairs'] for z in r['worlds'].values()])
