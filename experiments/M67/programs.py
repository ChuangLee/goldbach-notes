"""Recorded applications of typed operations to old fibers."""
import sys
from model import ROOT, dump, read
sys.path.insert(0,str(ROOT/'x/kg'))
import procedure as vm


def catalog():
    doc = read('profile')
    def example(t,k):
        return doc[t]['examples'][str(k)]['arms']
    zero = read('zero')['real']['positive']['arms']
    def strings(arms):
        return [list(map(str,a)) for a in arms]
    span = [['span',4,210]]
    real,rolled = 'M64-real','M64-rolled'
    for key,name,title,guard,body in [
        ('start',real,'原位起点各用一次','按起点计。',[['arms',strings(example('real',20))]]),
        ('overlap',real,'向同一证人追加地址检查','按底层整数计。',span+[['arms',strings(example('real',20))]]),
        ('sites',real,'原位窗口全异','按底层整数计。',span+[['arms',strings(read('packed')['arms'])]]),
        ('roll',rolled,'循环错位的最高均差','错位，按起点计。',[['arms',strings(example('rolled',18))]]),
        ('zero',real,'一侧全零，另一侧十中有九','按底层整数计。',span+[['arms',strings(zero)]]),
        ('decode',real,'从十个窗口的报告重建零配对组','只恢复字重数。',span+[['nohit',strings(zero)[0]]]),
        ('real-null',real,'原位整表的零配对反演','全部二进制字，忽略地址。',[['invert']]),
        ('roll-null',rolled,'错位整表的零配对反演','全部二进制字，忽略地址。',[['invert']]),
        ('transfer','X29-avoid','小表自动找最大的等报告反差','重排标签，组长一。',[['match',1]])]:
        code = [['fiber',name],['balance'],*body]
        yield dict(id='M67-'+key,title=title,scope=guard,uses=['tool:M67-trade','fiber:'+name],
                   targets=['M67'],signature=vm.signature(code),body=code,sha256=vm.digest(code))


def run():
    lib = vm.catalog()
    out = {}
    for item in catalog():
        name = item['id']
        assert lib[name]==item
        out[name] = vm.command('@'+name)
    def rec(name):
        return out['M67-'+name]['verified']
    assert not rec('overlap')['valid'] and rec('overlap')['reused']>0
    assert rec('start')['mean']=='5/4' and rec('sites')['mean']=='11/9'
    assert rec('roll')['mean']=='2/3' and rec('transfer')['gap']>0
    arm = read('zero')['real']['positive']['arms'][1]
    panel = vm.execute([['fiber','M64-real'],['balance'],['nohit',list(map(str,arm))]])
    assert rec('decode')==panel['verified'] and rec('decode')['nonnegative']
    for tag in ('real','roll'):
        doc = rec(tag+'-null')
        assert not doc['nonnegative']
        out['negative-'+tag] = sum(-n for x,y,n in doc['signed'] if n<0)
    return out


if __name__=='__main__':
    if '--catalog' in sys.argv:
        for item in catalog():
            print(dump(item))
    else:
        print(dump(run()))
