"""Replay three views of the X27 task with independent X28 diagnostics."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from fractions import Fraction as Q
from cases import price,read
import atlas
import pulse


def forward():
    v=[price.command('@X28-'+k,'')['result']['value'] for k in ('uniform','minorant','noisy')]
    return (f"八行同一个联合格，一致误差 {v[0]}，下方误差 {v[1]}，加入收费观测后为 {v[2]}。",
            '用有独立误差上界的右端观测替换直接读取的对照。')


def reverse():
    k='@X28-cover-bound'
    result=price.command(k)
    x=Q(result['result']['value'])
    assert set(result['certificate']['uses'])=={'P6.lo','P8.lo','A8.hi','coverage.lo'}
    y=price.command(k,drop=['coverage'])['result']['value']
    return (f"同一六格上，13/20 与三行单端界给出 {x}，删去覆盖行后为 {y}。",
            '仅保留不重复计票的两个筛限，按右端最小因子拆分。')


def opponent():
    v=read('parity.json')
    upper=[v[t]['readings']['cover']['upper_ppm'] for t in ('1','4/5')]
    assert max(upper)<650000
    return (f"PP 为 0 和 1/5 时，形状表的覆盖率百万分数上界分别为 {upper[0]} 和 {upper[1]}。",
            '先验证新增读数是否排除同一形状反模型，再检查固定整数和。')


def work(role):
    reads=['il:287fa8',dict(forward='tool:X27-probe',reverse='rev:RXmotion',
                            opponent='fact:X22-mirror.parity')[role]]
    with closing(atlas.connect()) as db:
        v=pulse.frame_for_reads(db,'target-motion',role,reads)
    say,nxt=dict(forward=forward,reverse=reverse,opponent=opponent)[role]()
    h=v['header']
    return dict(base=v['id'],role=role,limit=h['limit'],focus=h['focus'],
                reads=reads,grade='数值',say=say,next=nxt)


if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        answers=list(pool.map(work,pulse.ROLES))
    with closing(atlas.connect()) as db:
        out=pulse.fuse(db,answers)
    for v in out['proposals'].values():
        del v['base']
    print(pulse.encode(out))
