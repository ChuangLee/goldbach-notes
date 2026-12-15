"""Fresh hidden experiments from the X51 menu, no Y calibration. Standard library."""
from pathlib import Path
from hashlib import sha256
import json,sys
import transfer

HERE=Path(__file__).resolve().parent
def canonical(v):
    return (json.dumps(v,sort_keys=True,separators=(',',':'),ensure_ascii=False)+'\n').encode()

def records(seed):
    def prf(*args):
        return sha256(bytes.fromhex(seed)+canonical(args)).digest()
    old=json.loads((HERE/'transfer-key.json').read_bytes())
    out={}
    for entry in old['cases']:
        case=entry['case']
        if not case.startswith('address'):
            continue
        worlds=[]
        for j,w in enumerate(entry['programs']):
            # Each ordinary coordinate is perturbed separately, including d=1.
            f={d:int(v)+int.from_bytes(prf('f',case,j,d),'big')-2**255 for d,v in w['f'].items()}
            worlds.append(dict(theta=w['theta'],f=f,fold=w['fold'],source_slot=j,kind=w['kind']))
        out[case]=sorted(worlds,key=lambda w:prf('order',case,w['source_slot']))
    return out

def public(seed):
    worlds=records(seed)
    return dict(scope='X51 零初值两组盲核。每组复用已揭晓的八个 θ，逐程序逐 d 独立加有号 256 位整数，含 d=1，再独立乱序。没有免费 Y。盲测只复核输出，最优性仍对全体有理 f,θ 证明。',
        interface='按 transfer.source(case)[0] 的 p 字符串问行，价格为 transfer.inspect 返回的格数，含空集。每个未知程序单独收费。提交每组同一套固定问单与决策函数。旧报告、公式和地址可在本地计算。判折回时给普通核，判独立时给两个旧报告逐 d 同而总响应不同的正整数袋。',
        cases={k:dict(programs=len(v),free=[],rows=len(transfer.source(k)[0]))for k,v in worlds.items()},
        canonical='UTF-8 sorted compact JSON and one trailing newline. Use canonical(records(seed)).',
        key_sha256=sha256(canonical(worlds)).hexdigest(),
        old_sha256=sha256((HERE/'transfer-key.json').read_bytes()).hexdigest(),
        aliases=['最小含集矩 低价支撑','trades t-design inclusion moments','low degree Boolean Fourier support'])

if __name__=='__main__':
    seed=sys.argv[1]
    dst=HERE/'zero-check-blind.json'
    if '--emit' in sys.argv:dst.write_bytes(canonical(public(seed)))
    assert dst.read_bytes()==canonical(public(seed))
    print(public(seed)['key_sha256'])

