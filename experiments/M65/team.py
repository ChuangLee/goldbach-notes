"""Three independent checks, merged against live role-specific frames."""
from contextlib import closing
from sample import HERE,check_windows,json
from minimal import verify,INDEX
import atlas
import pulse
import procedure as vm


def forward():
    p=vm.command('@M65-one')
    r=vm.command('@M65-next')
    assert p['reading']['integer_lower']==11774 and r['reading']['integer_lower']>0
    assert set(p['report'])=={'left','right','score','kernel'}
    return (['proc:M65-one','proc:M65-next'],'推过',
            '给定两个边际，保留一个乘积和，33554434 至少 11774 对，67108866 仍判正。',
            '展开乘积中的三个左因子和两个右因子，按模积切分。')


def reverse():
    doc=json.loads((HERE/'panels.json').read_text())
    cases={j:d['actual'] for j,d in zip(INDEX[1:],doc['cases'][1:])}
    proof=json.loads((HERE/'proofs.json').read_text())
    result=verify(cases,proof)
    assert result['minimum']==6 and result['sufficient']==42
    return (['fact:M65-moments.minimum'],'证过',
            '固定边际后，1024 个坐标子集只有 42 个通用，任选五项都有整数零表。',
            '用最大失败集给候选整数施加含零点的显式限制。')


def opponent():
    p=json.loads((HERE/'panels.json').read_text())
    assert check_windows(p['cases'][0]['N'],p['windows'])==[0,1]
    assert vm.command('@M65-shift')['reading']['integer_lower']==26413
    return (['proc:M65-shift','fact:M65-moments.frozen'],'数值',
            '同一偶数上两个实窗的二阶读数相同而零格不同。错位表也可以通过正下界。',
            '分离地址带来的增量，逐个模类与循环置换均值比较。')


def run():
    answers=[]
    with closing(atlas.connect()) as db:
        for fn in (forward,reverse,opponent):
            ids,grade,say,move=fn()
            role=fn.__name__
            reads=['fact:M65-moments.fold','tool:M65-moments',*ids]
            v=pulse.frame_for_reads(db,'hit-product',role,reads)
            pulse.verify(v)
            assert v['header']['observations']['complete']
            answers.append(dict(role=role,base=v['id'],limit=v['header']['limit'],
                                focus='hit-product',reads=reads,grade=grade,say=say,next=move))
        result=pulse.fuse(db,answers)
    for a in result['proposals'].values():
        del a['base']
    return result


if __name__=='__main__':
    print(pulse.encode(run()))
