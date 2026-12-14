"""Three local workers. With --out DIR, export separate frames and replies for CLI replay."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import atlas
import pulse
import weave


def forward(data):
    edges = weave.pairs(data['rows'],data['bound'],[3,11,33])
    counts = Counter(a for a,_,_,_ in edges)
    return (['tool:X26-weave'],f'各分拆的双端限高边数 {sorted(counts.items())}',
            '在不同整数表复用同一端点函数')


def reverse(data):
    cells = defaultdict(list)
    for a,i,d,e in weave.pairs(data['rows'],data['bound'],[3,11,33]):
        for t in (d,e):
            cells[a,t].append(i)
    graph = defaultdict(set)
    for u,v in cells.values():
        graph[u].add(v)
        graph[v].add(u)
    visited = {}
    components = 0
    for v in range(len(data['rows'])):
        if v in visited:
            continue
        components += 1
        visited[v] = 0
        stack = [v]
        while stack:
            x = stack.pop()
            for y in graph[x]:
                if y not in visited:
                    visited[y] = 1-visited[x]
                    stack.append(y)
                assert visited[x]!=visited[y]
    return (['rev:MXtrade'],f'端点等量条件保留 {components} 个自由行色位',
            '寻找不读取行色的独立方向锚')


def opponent(data):
    r = weave.synthesize(data,'3&11&33/%1..600/^7',True)
    assert weave.verify(r)
    first = {k:v['m'] for k,v in r['signatures'].items()}
    return (['fact:X26-weave.flip'],f'排除短奇环后各方向最早出现的模数 {first}',
            '整份留出后固定方向，交换两种候选编码')


def worker(role):
    # No worker sees another role's answer. No external models or shell commands.
    with closing(atlas.connect()) as db:
        view = pulse.frame(db,'orientation',role)
    fn = dict(forward=forward,reverse=reverse,opponent=opponent)[role]
    reads, say, next_move = fn(pulse.load(HERE/'rows.json'))
    h = view['header']
    assert set(reads)<=view['cards'].keys()
    reply = dict(base=view['id'],role=role,limit=h['limit'],focus=h['focus'],
                 reads=reads,grade='数值',say=say,next=next_move)
    return view,reply


def team(out=None):
    with closing(atlas.connect()) as db:
        with ThreadPoolExecutor(max_workers=3) as pool:
            pairs = list(pool.map(worker,pulse.ROLES))
        replies = [a for _,a in pairs]
        report = pulse.fuse(db,replies)
    if out:
        out.mkdir(parents=True,exist_ok=False)
        for v,a in pairs:
            for ext,x in (('view',v),('reply',a)):
                (out/(a['role']+'.'+ext+'.json')).write_text(pulse.encode(x)+'\n',encoding='utf-8')
    return report


if __name__=='__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--out',type=Path)
    print(pulse.encode(team(args.parse_args().out)))
