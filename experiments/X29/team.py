"""Fuse three checks at live frame ids. Each route computes its own evidence."""
from contextlib import closing
from search import HERE,vm
import atlas
import json
import memory
import price
import pulse


def forward():
    real,global_,right = [vm.command('@X29-'+w) for w in ['real','global','right']]
    assert real['input']==global_['input']==right['input']
    assert [real['value'],global_['value'],right['value']]==[4282,0,4307]
    return (['proc:X29-real','fact:X29-screen.global','fact:X29-screen.right'],'数值',
            '33554754 实测下界 4282，整列错位后 0，保留右标记错位后 4307。',
            '保留已知合数的位置，再改变允许配对的格子数。')


def reverse():
    records = json.loads((HERE/'audit.json').read_text())['records']
    total = 0
    for row in records:
        d = row['problem']
        a,b = d['row']
        c,e = d['col']
        x = d['m'][1][1]
        assert b-c-x==e-a-x
        cost = max(0,b-c-x)
        assert int(price.verify(d,price.solve(d))['value'])==cost
        total += cost
    assert len(records)==32 and total==107537
    return ([],'推过',
            '双标记格只能是双合，固定其和即固定对角格的和。32 张独立证书合计 107537。',
            '撤去一侧标记的合数保证，测量三项简式的误差。')


def opponent():
    v = vm.command('@X29-collision')['verified']
    assert v['contrast']['same_joint'] and v['minimum']['size'] is None
    assert v['conditional_bits']==1 and v['ambiguous']==64
    return (['fact:X29-screen.avoid'],'数值',
            '给定偶数、容量和两份边际，64 行二值赋值中每行都能找到同读数异配对数的证人。',
            '加一列能区分实测与同格重排、又不直接读取配对的量。')


def run():
    answers = []
    with closing(atlas.connect()) as db:
        for role,fn in [('forward',forward),('reverse',reverse),('opponent',opponent)]:
            ids,grade,say,move = fn()
            reads = ['fact:X29-screen.real','il:f335c3','tool:X29-run',*ids]
            v = pulse.frame_for_reads(db,'screen-control',role,reads)
            pulse.verify(v)
            assert v['header']['observations']['complete']
            if 'measurement_base' in v['header']:
                assert len(memory.readings(v))==4
            answers.append(dict(role=role,base=v['id'],limit=v['header']['limit'],
                                focus='screen-control',reads=reads,grade=grade,say=say,next=move))
        result = pulse.fuse(db,answers)
    for a in result['proposals'].values():
        del a['base']
    return result


if __name__=='__main__':
    print(pulse.encode(run()))
