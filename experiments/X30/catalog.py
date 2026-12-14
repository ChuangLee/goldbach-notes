"""Recreate the frozen library additions and the collision panel without a graph build."""
from trial import HERE,json,vm,code,sys,hashlib

KG=HERE.parents[1]/'x/kg'


def fiber():
    raw=(HERE/'orbits.json').read_bytes()
    rows=[]
    arms=[[],[]]
    for r in json.loads(raw)['rows']:
        prefix=[r[k] for k in ('n','k','q','addresses','occupied')]
        digests=[int(r[k],16) for k in ('capacities','left','right')]
        for i,w in enumerate(('real','avoid','align')):
            key='/'.join(map(str,prefix[:3]+[w]))
            rows.append([key,r['worlds'][w]['pairs'],prefix+digests])
            if i<2:
                arms[i].append(key)
    return dict(id='X30-orbits',title='保留下半区全部标签与上半区分段余类总量',
                target='截断半区的无序配对数',rows=rows,contrast=arms,
                reads='N k q addresses occupied capacity_sha256 left_sha256 right_sha256'.split(),
                scope='24 张单模表，三种标签赋值。末三列为直方图摘要，逐项等同由重放检查。',
                refs=['X30','il:55e7fb','tool:X30-reflect'],
                sources={'experiments/X30/orbits.json':hashlib.sha256(raw).hexdigest()})


def catalog():
    lib=vm.library()
    def item(name,title,program,scope,refs):
        body=vm.expand(program,lib)
        p=dict(id='X30-'+name,title=title,body=body,signature=vm.signature(body),
               sha256=vm.digest(body),scope=scope,uses=refs,targets=['X30'])
        if program!=body:
            p['recipe']=program
        return p
    refs=['tool:X30-levels','tool:X30-address']
    for name,title,t,w in [('primary','一条回路的全部整数解',128,'real'),
                           ('path','关掉回路再读两份边际',0,'real'),
                           ('avoid','格内保留标记并避开左端',128,'avoid')]:
        yield item(name,title,code(33554882,5,t,w),'五组，公开标记，原始容量至少八。',refs)
    yield item('shed','撤去公开标记后调用旧程序',
               code(33554882,5,128,'real')[:-1]+[['shed'],['call','cut8']],
               '与五组主例同一地址。',refs+['proc:cut8'])
    yield item('profile','用一般层级证书重读 X28',
               [['case','X28-next'],['filter',8],['profile']],
               '仅有普通边际。',['tool:X30-levels','case:X28-next'])
    for op,name,title in [('rankladder','rank','按预筛顺序恢复回路'),('opengrid','open','每格留八个双开放地址')]:
        p=code(33554978,7,128,'real')
        p[1][0]=op
        p[-1]=['levels'] if name=='open' else ['chord']
        yield item(name,title,p,'七组独立复测段首个偶数。',refs)
    for q in (210,2310):
        yield item('orbits' if q==210 else 'refine','固定同一向量的上下界 '+str(q),
                   [['reflect',1048578,6],['residues',q],['endpoints']],
                   '固定小端与共同粗核外全部位置。',['tool:X30-reflect'])
    yield item('collision','单模标签碰撞',[['fiber','X30-orbits'],['separate']],
               '摘要作相等键，另有直方图逐项校验。',['fiber:X30-orbits','tool:X30-reflect'])
    yield item('right','同址保留右侧标记的轮换',code(33554882,5,128,'right'),
               '五组，公开标记，原始容量至少八。',refs)
    for q in (312,468):
        yield item('single-'+str(q),'单独读模 '+str(q),
                   [['reflect',1048608,6],['residues',q],['endpoints']],
                   '固定 N=1048608 的完整小端、区间与共同粗核。',['tool:X30-reflect'])
    yield item('cuts','按行割重算首个新偶数的全部周期',
               [['reflect',1048636,6],['periodcuts',6,1146,6]],
               '先检查单模，再找单行缺口。仅判正。',['tool:X30-reflect','il:98f84c'])
    yield item('independent','检查分数运输表能否安全取整',
               [['reflect',1048636,6],['independent',120,180]],
               '只给足以判零的方向。失败时返回未知。',['tool:X30-reflect','il:dee1c0'])
    for n,g,name in [(1048608,156,'join'),(1048636,324,'joint-test')]:
        yield item(name,'同时保留模 '+str(2*g)+' 与 '+str(3*g)+' 的计数',
                   [['reflect',n,6],['cross',g]],'读取两份上端边际，逐位核对同一个达到下界的向量。',
                   ['tool:X30-reflect','il:3422df'])


if __name__=='__main__':
    path=KG/'fibers/X30-orbits.json'
    raw=vm.encode(fiber())+'\n'
    wanted=list(catalog())
    if '--write' in sys.argv:
        path.write_text(raw)
        current=vm.catalog()
        with (KG/'procedures.jsonl').open('a') as fp:
            for row in wanted:
                if row['id'] not in current:
                    fp.write(vm.encode(row)+'\n')
    assert path.read_text()==raw
    current=vm.catalog()
    for row in wanted:
        assert current[row['id']]==row
        receipt=vm.execute(row['body'])
        print(row['id'],receipt.get('value',receipt.get('verified',{}).get('joint','ok')))
