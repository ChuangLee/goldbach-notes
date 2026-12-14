"""Independent addressing, direct dual evaluation and equal-report witnesses."""
from contextlib import closing
from scan import json,HERE,vm
import atlas
import pulse
import memory


def forward():
    p = vm.command('@M66-repair')
    assert p['queries']==[1,2] and p['loss']==0
    orig = json.loads((HERE/'repair.json').read_text())['data']['134217600-real']
    assert sum(actual==upper for _,_,actual,upper,*_ in orig['rows'])==32
    return ['proc:M66-repair','fact:M66-memory.after'],'数值', \
           '修复在 134217600 起的三十二枚全部达到分组上界，选择时读两位。', \
           '将第二位和第三位改成远端预报，单独记录按尺度预测的差额。'


def reverse():
    p = json.loads((HERE/'first.json').read_text())['problem']
    r,c,m = p['row'],p['col'],p['m']
    a = r[0]-c[0]-m[0][1]-m[0][2]
    b = c[2]-r[2]-m[0][2]-m[1][2]
    assert (a,b,a+b-m[2][0])==(1065,1153,2210)
    return ['case:M66-first','il:db5994'],'推过', \
           '两个嵌套切分给出 1065 和 1153，反向重叠容量 8，合价 2210。', \
           '把允许重新读原标记的基准单列，分开两种输入。'


def opponent():
    x = vm.command('@M66-collision')['verified']
    assert x['contrast']['same_joint'] and x['ambiguous']==64 and x['conditional_bits']==1
    return ['fiber:M66-same','fact:M66-memory.before'],'数值', \
           '64 行样本两两同报告异配对，原始三类边际无法区分逐格重排。', \
           '保持两端原始标记，检查新选择位能否排除同报告反例。'


def run():
    answers = []
    with closing(atlas.connect()) as db:
        for role,f in [('forward',forward),('reverse',reverse),('opponent',opponent)]:
            refs,grade,say,next_move = f()
            reads = ['il:86cfb2',*refs]
            v = pulse.frame_for_reads(db,'sector-shift',role,reads)
            answers.append(dict(focus='sector-shift',role=role,base=v['id'],limit=v['header']['limit'],
                                reads=reads,grade=grade,say=say,next=next_move))
        report = pulse.fuse(db,answers)
        state = memory.state(db,'sector-shift')
        assert state['header']['compare'][0][-1]==32
    for item in report['proposals'].values():
        del item['base']
    return report


if __name__=='__main__':
    print(pulse.encode(run()))
