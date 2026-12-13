"""R11 readback and a two-channel survival comparison. No prime generation."""
from math import log
from atlas import obj


def compare(path):
    """Each row gives [cutoff label, survivors, surviving mark mass] on nested sets."""
    if not path:
        raise ValueError('空路径')
    _,m0,d0 = path[0]
    if not m0>0 or not d0>0:
        raise ValueError('两路初始总量必须为正')
    result = []
    for i,(gate,m,d) in enumerate(path):
        if not (0<m<=m0 and 0<=d<=d0):
            raise ValueError('存活量非法或样本已空')
        v = dict(gate=gate,mean=d/m,ratio=(d/d0)/(m/m0),surplus=m-d,
                 no_pair_floor=m0/d0)
        if i:
            _,prev_m,prev_d = path[i-1]
            if m>prev_m or d>prev_d:
                raise ValueError('筛选路径需嵌套，票的定义与权重必须固定')
            # Both interventions affect the same input tokens. This is the
            # exact defect from predicting the joint action by independence.
            v.update(discard_share=1-m/prev_m,
                     mark_discard_share=1-d/prev_d if prev_d else None,
                     joint_residual=d-prev_d*m/prev_m,
                     log_gain=log((d/prev_d)/(m/prev_m)) if d>0 else None)
        result.append(v)
    return result


def archived():
    out = []
    for row in obj('x/rev/gen/R11/x01all.json'):
        trace = compare([['all',row['M_all'],row['D_all']],
                         ['rough',row['M_rough'],row['D_rough']]])
        out.append(dict(N=row['N'],world=row['world'],mean_all=trace[0]['mean'],
                        **{k:round(v,6) for k,v in trace[-1].items() if k!='gate'}))
    return dict(source='x/rev/gen/R11/x01all.json',beta='1/4',observations=out,
                scope='R11 的已舍入汇总。6/25 是另一组门槛，本文件没有那组数据。')
