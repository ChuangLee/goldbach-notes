"""Stable addresses, old and new verifiers, and programs for transfer."""
from scan import HERE,vm,code,price,sha256,json,layers
from freeze import prog


def data():
    return json.loads((HERE/'primary.json').read_text())['data']


def case():
    p = data()['real'][0]['report']
    x = price.solve(p)
    l = layers.solve(p)
    assert int(price.verify(p,x)['value'])==layers.verify(p,l['certificate'])['value']
    return dict(problem=p,solution=x,depth=l)


def fiber():
    arms,rows = [],[]
    records = data()
    for world in ('real','avoid'):
        names = []
        for r in records[world]:
            name = str(r['n'])+'/'+world
            names.append(name)
            p = r['report']
            rows.append([name,r['truth'],[r['n'],*sum(p['m'],[]),*p['row'],*p['col']]])
        arms.append(names)
    return dict(id='M66-same',title='三行三列的同报告异配对',target='中心双素标签数',
                scope='实测与逐格避让。每行均保留原始两侧因子标记与全部边际，避让行只重排二值标签。',
                rows=rows,contrast=arms,refs=['M66','il:6e0593','tool:M66-bands'],
                sources={'experiments/M66/primary.json':sha256((HERE/'primary.json').read_bytes()).hexdigest()},
                reads=['N']+['m'+str(i)+str(j) for i in range(3) for j in range(3)]+['r0','r1','r2','c0','c1','c2'])


def programs():
    def row(name,title,program,scope,refs,recipe=None):
        d = dict(id='M66-'+name,title=title,body=program,scope=scope,signature=vm.signature(program),
                 sha256=vm.digest(program),uses=['tool:X29-run']+refs,targets=['M66'])
        if recipe:
            d['recipe'] = recipe
        return d
    n = 33554882
    p = code(n,3,8,'real')
    yield row('depth','三类实测的深度曲线',p,'33554882，保留全部中心，前 72 个按格循环。',
              ['tool:M66-bands','tool:M66-layers','case:M66-first'])
    yield row('cut8','旧短程序在三类新输入上重放',p[:-1]+[['couple'],['price']],
              '与深度曲线相同的输入。',['tool:M66-bands','tool:M66-layers'],p[:-2]+[['call','cut8']])
    yield row('signed','双证书复核三类报告',[['case','M66-first'],['filter',8],['layers']],
              '只读九个容量和六个边际。',['tool:M66-layers','case:M66-first'])
    yield row('collision','保留全部边际检查配对歧义',[['fiber','M66-same'],['separate']],
              '同一偶数和合成重排。',['fiber:M66-same'])
    for name,mask in [('fixed','0111'),('near','0?11'),('repair','0??1'),('auto','auto')]:
        yield row(name,'按掩码选择分组 '+mask,prog(134217600,'real',mask),
                  '134217600，阈值 59、89、127、211。问号读取本组缺口，随后独立核对全部报告。',
                  ['tool:M66-sector','il:5c19e2'])


if __name__=='__main__':
    import sys
    if sys.argv[1]=='programs':
        for row in programs():
            print(vm.encode(row))
    else:
        print(vm.encode({'fiber':fiber,'case':case}[sys.argv[1]]()))
