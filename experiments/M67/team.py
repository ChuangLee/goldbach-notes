"""Reconstruct role evidence against the current graph before merging."""
from contextlib import closing
from programs import vm, dump, read
import atlas
import pulse
import memory
from verify import floors, zero


def routes():
    data = read('transfer')
    assert all(data[k]['positive']==0 for k in ('0','2'))
    assert floors('real')==[0,0,3,24] and floors('rolled')==[0,0,3,9]
    yield 'forward',['tool:M67-replay','fact:M67-transfer.fixed'], (
        '原位四阶 24，错位 9。冻结前者的多项式后，首批 128 个新偶数均未给出正下界。',
        '保留分开的选择子直方图，改查零配对反演。')
    a,b = [vm.command('@M67-'+k+'-null')['verified'] for k in ('real','roll')]
    assert [sum(-v for x,y,v in c['signed'] if v<0) for c in (a,b)]==[26,9]
    assert zero('real')['positive']['peak']=='9/10'
    yield 'reverse',['proc:M67-zero'], (
        '两份整表零配对反演的负质量为 26 和 9。抽组后仍可让一侧全零，另一侧十中有九。',
        '要求每项负贡献都由同一组实际地址支付。')
    assert sum(data[k]['ahead'] for k in ('block0','block2'))==55
    assert sum(data[k]['reverse'] for k in ('block0','block2'))==55
    yield 'opponent',['il:b86418','fact:M67-transfer.block'], (
        '保持模 210 的置换彻底打散固定和，原位 55 胜 55 负 18 平。',
        '冻结低阶读数后，只让高阶交互改变。')


def run():
    answers = []
    focus = 'site-trade'
    with closing(atlas.connect()) as db:
        for role,ids,(say,move) in routes():
            reads = ['proc:M67-real-null','proc:M67-roll-null','tool:M67-trade',
                     'fact:M67-zero.real','fact:M67-zero.rolled',*ids]
            view = pulse.frame_for_reads(db,focus,role,reads)
            pulse.verify(view)
            h = view['header']
            assert h['controls']['complete'] and h['observations']['complete']
            if 'measurement_base' in h:
                assert len(memory.readings(view))==h['observations']['count']
            answers.append(dict(focus=focus,role=role,limit=h['limit'],base=view['id'],
                                reads=reads,grade='数值',say=say,next=move))
        result = pulse.fuse(db,answers)
    for item in result['proposals'].values():
        item.pop('base')
    return result


if __name__=='__main__':
    print(dump(run()))
