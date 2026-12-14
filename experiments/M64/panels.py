"""Normalize recorded examples for x/kg fibers. Default mode checks bytes without writing."""
from pathlib import Path
from hashlib import sha256
import argparse
import json

from support_price import flags, support, choose
from repeat import addresses

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PANELS = ROOT/'x/kg/fibers'


def read(name):
    return json.loads((ROOT/'experiments'/name).read_text())


def panel(name,title,target,scope,reads,refs,files,rows):
    sources = {'experiments/'+f:sha256((ROOT/'experiments'/f).read_bytes()).hexdigest() for f in files}
    return dict(id=name,title=title,target=target,scope=scope,reads=reads,refs=refs,sources=sources,rows=rows)


def cases():
    menu = read('M64/shifts.json')
    old = read('M60/words.json')
    for k,key in ((5,'five'),(6,'six')):
        e = menu[key]
        rows = [[str(i),1-(i>>8),[bin(m&(511-i)).count('1') for m in e['masks']]]
                for i in range(len(old['N']))]
        case = panel('M64-'+key,'M64 · '+str(k)+' 个平移读回 3 的配对位','1_P(N−3)',
                    'M60 全部 512 字，按字均匀计数，每字对应自己的 N。列名给 9 行上平移量。',
                    ['h'+str(h) for h in e['h']],['M60','M64','il:71b591','fact:M60-cube.same'],
                    ['M60/words.json','M60/verification.json','M64/shifts.json','M64/check.json'],rows)
        if k==6:
            case['contrast'] = [[str(v) for v in g] for g in read('M64/check.json')['six']['two_panel'][:2]]
        yield case
    for key,item in read('M64/orient.json')['three'].items():
        n = int(key)
        words,_ = support(flags(n),n,3,210)
        rows = [[str(start),bin(x&y).count('1'),[choose(x,y,i) for i in range(8)]]
                for (x,y),start in sorted(words.items())]
        case = panel('M64-'+key,'M64 · '+key+' 的八个单侧投影','三位置同址配对数',
                     '固定 N='+key+'，步长 210。各实际字只取最早起点。两组指定起点分别与联合读取对照。',
                     ['T'+str(i) for i in range(8)],['M64','fact:M62-weight.derivative'],
                     ['M64/orient.json'],rows)
        case['contrast'] = [[str(v) for v in g] for g in item['groups']]
        yield case
    for key,item in read('M64/repeat.json').items():
        records = addresses(item['N'],item['roll'])
        rows = [[str(a),bin(x&y).count('1'),[choose(x,y,i) for i in range(16)]]
                for (x,y),pairs in sorted(records.items()) for a,b in pairs]
        tag = '原位' if not item['roll'] else '右侧整体循环错开一个起点'
        case = panel('M64-'+key,'M64 · 65580 的十六个投影，'+tag,'四位置左右同为素数的次数',
                     '固定 65580，步长 210，全部 710 个奇起点，'+tag+'。两组按证书重复计起点。',
                     ['T'+str(i) for i in range(16)],['M64','il:1482a2'],
                     ['M64/repeat.json'],rows)
        case['contrast'] = [[str(a) for a,b in group] for group in item['addresses']]
        yield case
    d = read('M61/cube.json')
    counts = {bits:y for bits,y,_ in d['words']}
    rows = [[str(s['N'])+'/'+r['bits'],len(r['take']['pairs']),counts[r['bits']]]
            for s in d['data'] for r in s['rows']]
    yield panel('M61-corners','M61 · 四项计数与配对','七点窗口内的配对数',
                '16 个偶数各 16 角。按实际配对数选出的不交窗口。',list('ABCD'),
                ['M61','fact:M61-cube.real'],['M61/cube.json'],rows)
    x = read('X27/collision.json')
    rows = [[str(r['N']),int(r['both_orders']['retained']),
             [x['bound'],x['residue515'],*x['prime'],*(min(fs) if len(fs)>1 else 0 for fs in r['factors'])]]
            for r in x['data']]
    yield panel('X27-clash','X27 · 真实异号局部和','删后双向和 τ=3/2',
                '固定八行、截断、余数、逐行反射素性和合数最小素因子。两组实数值。',
                ['D','mod515']+[f'p{i}' for i in range(8)]+[f'min{i}' for i in range(8)],
                ['X27','fact:X27-target.clash'],['X27/collision.json'],rows)


def run(write=False):
    for p in cases():
        dest = PANELS/(p['id']+'.json')
        raw = json.dumps(p,ensure_ascii=False,separators=(',',':'))+'\n'
        if write:
            dest.write_text(raw,encoding='utf-8')
        if dest.read_bytes()!=raw.encode('utf-8'):
            raise ValueError('panel drift: '+p['id'])


if __name__=='__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--write',action='store_true')
    run(args.parse_args().write)
