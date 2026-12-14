"""Three different evidence reads on the same cost question."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from mine import atlas,write
from verify import read
import pulse


def independent(role):
    if role=='forward':
        ids=['term:policies','fact:X34-action.fixed','fact:X34-action.map','fact:X34-action.cpu']
        r=read('ask')['real']['total']
        summary=f"返回编码，原位自适应 {r['map.physical']} 位，固定 {r['map.fixed']} 位，另付总数 {r['total_bits']} 位。"
        follow='把固定菜单的全部子划分编译一次，比较顺读和多轮回复。'
    elif role=='reverse':
        ids=['term:refine','tool:X34-future','fact:X34-scale.twins','il:e7fe7a']
        r=read('change')['actions']['real']
        summary=f"限于放大和复位有 {r['root_classes'][0]} 种，允许地址只用一次有 {r['root_classes'][1]} 种。最短区分需 {r['least']} 个动作。"
        follow='给两套划分都提供完整地址与同一标价，再查哪些类仍可合。'
    else:
        ids=['term:refine','il:2fd322','fact:X34-scale.empty','fact:X34-action.compare']
        r=read('twins-check')['prices']
        summary=f"一次性星形有 {r['real']['absent']} 个实测和 {r['rotation']['absent']} 个错位空报告。直接全读可与总数合为一次物理扫描。"
        follow='把完全不可实现的目标单列，成本同时包括上端扫描与通信。'
    with closing(atlas.connect()) as db:
        view=pulse.frame_for_reads(db,'action-equivalence',role,ids)
    h=view['header']
    return dict(focus=h['focus'],role=role,limit=h['limit'],base=view['id'],reads=ids,grade='数值',say=summary,next=follow)


if __name__=='__main__':
    with closing(atlas.connect()) as db:
        with ThreadPoolExecutor(max_workers=3) as pool:
            answers=list(pool.map(independent,pulse.ROLES))
        merged=pulse.fuse(db,answers)
    for v in merged['proposals'].values():
        v.pop('base')
    write('team',merged)
    print(merged)
