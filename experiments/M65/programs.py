"""Replay bundles, mechanical compression, and analytic audit of the learned product."""
from fractions import Fraction as Q
from sample import HERE,write,m,json,sys,FIXED,RAW
from transfer import rules
from minimal import keep
import procedure as vm
import fold


def bundles(panels,octave):
    cases=panels['cases'][1:]
    five=[['report','total',5],['minor',FIXED]]
    four=[['report','mixed',4],['zero','min']]
    three=[['report','total',3],['zero','min']]
    for name,tail in [('three',three),('four',four),('five',five)]:
        yield name,[[['hitgrid',c['actual']],*tail] for c in cases]
    # One decisive failure for an all-N claim requires every frozen rule to fail on that N.
    yield 'first63',[[['hitgrid',octave[0]['actual']],['report','mixed',5],
                      ['retain',keep(63)],['minor2',r['weights']]] for r in rules()['63']]


def library(panels,octave):
    pilot=panels['cases'][0]
    g,s,h=pilot['actual'],pilot['shift210'],pilot['alternative']
    w=rules()['435'][0]['weights']
    idx=next(p for p in panels['cases'] if p['N']==33554508)
    scope='固定表，筛到 7，区间从 ceil(N/4) 到 N/2 之前。表内至多七次命中。'
    ops=[
      ('five','五阶多项式，33554434', [['hitgrid',g],['report','total',5],['minor',FIXED]]),
      ('raw','同表普通五阶容斥', [['hitgrid',g],['report','total',5],['minor',RAW]]),
      ('four','保留两端边际和四阶交叉项，整数重排至零',
       [['hitgrid',g],['report','mixed',5],['truncate',4],['challenge',h]]),
      ('fails','33554508 的四阶混合读数排除零表',
       [['hitgrid',idx['actual']],['report','mixed',4],['zero','min']]),
      ('shift','33554434 在各自模 210 类内循环右端', [['hitgrid',s],['report','total',5],['minor',FIXED]]),
      ('six','33554434 只保留六项与边际',
       [['hitgrid',g],['report','mixed',5],['retain',keep(435)],['minor2',w]]),
      ('one','33554434 两份边际和一个同址乘积和', [['hitgrid',g],['fold',w],['tighten']]),
      ('next','冻结一个乘积，移到 67108866', [['hitgrid',octave[0]['actual']],['fold',w],['tighten']]),
      ('live','重筛 33554434 并直接折为一个乘积和', [['middle',33554434,7,'actual'],['fold',w],['tighten']])]
    for suffix,title,body in ops:
        uses=['tool:X29-run','tool:M65-moments']
        if suffix in ('one','next','live'):
            uses.append('tool:M65-fold')
        yield dict(id='M65-'+suffix,title=title,scope=scope if suffix!='live' else scope+'实时重建需要 NumPy。',
                   targets=['M65'],uses=uses,body=body,sha256=vm.digest(body),signature=vm.signature(body))


def check_product(g,w):
    doc=fold.project(g,w)
    res=fold.tighten(doc)
    a,b=doc['kernel']['a'],doc['kernel']['b']
    assert a==[i*(i*i-8*i+19)//2 for i in range(8)]
    assert b==[j*(5-j)//2 for j in range(8)]
    assert doc['kernel']['scale']=='1/12' and doc['kernel']['bias']=='1'
    assert [12*Q(x) for x in res['left']]==[-2*t-max(t-6,0) for t in a]
    assert [12*Q(y) for y in res['right']]==[-6*t-(6*max(2-t,0) if j else 0) for j,t in enumerate(b)]
    direct=m.minor2(m.retain(m.report(g,'mixed',5),keep(435)),w)
    assert direct['value']==res['before'] and Q(res['value'])>=Q(res['before'])
    assert res['integer_lower']<=g[0][0]
    return res['integer_lower']


def run():
    p=json.loads((HERE/'panels.json').read_text())
    octaves=json.loads((HERE/'octave.json').read_text())
    records=list(library(p,octaves))
    if '--catalog' in sys.argv:
        print('\n'.join(map(vm.encode,records)))
        return
    for name,batch in bundles(p,octaves):
        bundle=vm.learn(batch)
        print(name,len(batch),vm.digest(batch),bundle['before'],bundle['after'])
        if '--write' in sys.argv:
            write(name+'.json',bundle)
        else:
            registered=json.loads((HERE/(name+'.json')).read_text())
            assert batch==[vm.expand(c,registered['defs']) for c in registered['programs']]
    if '--write' not in sys.argv:
        lib=vm.catalog()
        for item in records:
            assert lib[item['id']]==item
    w=rules()['435'][0]['weights']
    for data in (p['cases'][1:],octaves):
        for world in ('actual','shift210'):
            lows=[check_product(d[world],w) for d in data]
            assert min(lows)>0
            print(data[0]['N'],world,min(lows),max(lows))
    print('live control available with NumPy')
    if '--live' in sys.argv:
        assert vm.command('@M65-live')['report']==vm.command('@M65-one')['report']


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    run()
