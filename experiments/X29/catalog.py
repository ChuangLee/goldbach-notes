"""Build graph records from the checked study without running code at graph load."""
from hashlib import sha256
import json
import sys
from search import HERE,vm,program,numbers

def fiber():
    raw = (HERE/'audit.json').read_bytes()
    rows = []
    real,avoid = [],[]
    for entry in json.loads(raw)['records']:
        d,n = entry['problem'],entry['N']
        for w,arm in [('real',real),('avoid',avoid)]:
            arm.append(str(n)+'/'+w)
            rows.append([arm[-1],entry['world'][w]['pairs'],[n,*sum(d['m'],[]),*d['row'],*d['col']]])
    return dict(id='X29-avoid',title='四格容量和两份报告均相同，配对数仍可变',
                scope='32 枚偶数，实测列与各格内避开左素的右位重排。重排只给二值赋值。',
                target='中心双素标签数',reads='N m00 m01 m10 m11 r0 r1 c0 c1'.split(),
                rows=rows,contrast=[real,avoid],refs=['il:5f95d5','X29','tool:X29-run'],
                sources={'experiments/X29/audit.json':sha256(raw).hexdigest()})


def catalog():
    training = json.loads((HERE/'train.json').read_text())
    learned = json.loads((HERE/'learn.json').read_text())
    lib = learned['defs']
    def record(name,title,code,scope,refs):
        recipe = any(x[0]=='call' for x in code)
        body = vm.expand(code,lib) if recipe else code
        d = dict(id=name,title=title,scope=scope,signature=vm.signature(body),
                 body=body,sha256=vm.digest(body),uses=['tool:X29-run',*refs],targets=['X29'])
        if recipe:
            d['recipe'] = code
        return d
    yield record('cut8','保留最小容量八，联立两份报告，求最小配对数',lib['cut8'],
                 '输入为同一批中心上的整数表。要求两个边际向量分别非负。',['il:f3be63'])
    for world in ('real','global','right','avoid'):
        p = program(numbers('test')[0],training['chosen'],world)
        yield record('X29-'+world,'首个留出偶数的筛选与对照 '+world,p[:-3]+[['call','cut8']],
                     '起点及地址固定。只有 real 的中心素位来自原始同一偶数。',['il:b97f94'])
    yield record('X29-transfer','对 X28 三行三列复用已抽取的短程序',
                 [['case','X28-next'],['call','cut8']],'固定报告的整数下界。',['case:X28-next'])
    yield record('X29-collision','用全部列检查同报告异配对',
                 [['fiber','X29-avoid'],['separate']],'重排是标签反例。',['fiber:X29-avoid'])
    yield record('X29-drop','撤去六格覆盖条件再验算',
                 [['table','X28-cover-bound'],['drop','coverage'],['solve']],
                 'X28 归一化表。保留其余筛界。',['case:X28-cover-bound'])
    from flip import NS,code
    yield record('X29-flip','失去右标记的合数保证后自动改走通式',
                 code(NS[0],7,'real')[:-3]+[['call','cut8']],
                 '33554818，右侧按地址翻转 7/8 类，坐标保持。',['il:06ce50','tool:X29-flip'])


if __name__=='__main__':
    if sys.argv[1]=='fiber':
        print(vm.encode(fiber()))
    else:
        for r in catalog():
            print(vm.encode(r))
