"""Three local readings of the same X30 task, merged with the current role frames."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from learn import read, HERE, record
import pulse
import atlas


def work(role):
    ids = ['proc:X30-single-312','proc:X30-single-468','proc:X30-join',
           'fact:X30-orbit.test','fact:X30-orbit.converse','tool:X30-reflect','il:6d2372']
    with closing(atlas.connect()) as db:
        view = pulse.frame_for_reads(db,'joint-periods',role,ids)
    if role == 'forward':
        r = read(HERE/'holdout.json')['real']['each']
        say = f"同一批完整三态图，静态问 {r['static']['probes']} 次，动态问 {r['balance']['probes']} 次。"
        move = '在相同的直方图缓存上计入决策耗时。'
    elif role == 'reverse':
        r = read(HERE/'binary.json')['holdout_real']
        say = f"偏序模型中的单比特证书共需 {r['binary']} 次，三态证书需 {r['ternary']} 次。"
        move = '按实际地址共享一次读取，找不可再省的底表。'
    else:
        r = read(HERE/'holdout.json')['shift']
        say = f"未分右端资格时误移 {r['old_broken']} 位，修复后仍有 {r['each']['counts'][1]} 次合读独有。"
        move = '检查强制性是否来自保留的粗筛容量。'
    h = view['header']
    return dict(focus=h['focus'],role=role,limit=h['limit'],base=view['id'],reads=ids,
                grade='数值',say=say,next=move)


if __name__ == '__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        answers = list(pool.map(work,pulse.ROLES))
    with closing(atlas.connect()) as db:
        out = pulse.fuse(db,answers)
    for part in out['proposals'].values():
        part.pop('base')
    record('team',out)
    print(out)
