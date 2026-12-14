"""Replay three separate X26 contexts and fuse only references present in their frames."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import json
import sys

from design import visible
from panels import HERE, ROOT
from orient import four

sys.path.insert(0,str(ROOT/'x/kg'))
import atlas, fibers, pulse


def forward(db):
    a = json.loads((HERE/'shifts.json').read_text())['five']
    old = visible(a['masks'])
    r = fibers.query(db,'M64-five',mix=[1,-2,-1,1,1],mod=6)
    assert old==dict(cells=354,fixed=[8]) and not r['ambiguous']
    return 'il:71b591',f'{old["cells"]} 格只固定第九位，单读模六余数仍覆盖 {r["samples"]} 字。','按物理地址展开总权再决定能否聚合。'


def reverse(db):
    bins = four()
    d = fibers.query(db,'M64-32768',minimum=True)
    assert sum(bins.values())==34 and d['minimum']['size']==2
    return 'fact:M60-cube.same',f'四位 {sum(bins.values())} 个最优证书都可用定向。三位分开读至少损失 {d["contrast"]["additive_lower"]}，对齐地址后两列足够。','找出达最优所需的最小重复度。'


def opponent(db):
    joint = fibers.query(db,'M64-six',at='54',minimum=True)
    apart = fibers.query(db,'M64-six')['contrast']
    assert joint['minimum']['size']==6 and apart['same_sums'] and not apart['same_margins']
    return 'fiber:M64-six',f'54 需全部六列。合计完全相同仍见 {apart["targets"]}。','保留单列频数后再打乱地址。'


def worker(role):
    with closing(atlas.connect()) as db:
        ref,say,move = dict(forward=forward,reverse=reverse,opponent=opponent)[role](db)
        v = pulse.frame_for_reads(db,'cube-link',role,[ref],8192)
    return dict(base=v['id'],role=role,limit=v['header']['limit'],focus=v['header']['focus'],
                reads=[ref],grade='数值',say=say,next=move)


def main():
    with closing(atlas.connect()):
        pass  # Materialize any stale atlas before parallel reads.
    with ThreadPoolExecutor(max_workers=3) as pool:
        replies = list(pool.map(worker,pulse.ROLES))
    with closing(atlas.connect()) as db:
        summary = pulse.fuse(db,replies)
    for entry in summary['proposals'].values():
        del entry['base']
    return summary


if __name__=='__main__':
    print(pulse.encode(main()))
