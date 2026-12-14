"""Run from a checkout with python3 x/kg <command>. Emits JSON, never runs a math job."""
import argparse
import json
import sqlite3
import sys
import prior
import conclusion
import growth
import pulse
import relay
import weave
import fibers
import weigh
import price

from atlas import connect, dataset, obj, records, retrieve, source_map, stats
from logic import Context, EGraph
from observe import observe, brief
from boundary import archived, compare
from shift import blind, ladder, upper
from signals import compile_test, extract, shadow
from research import response, transfer, audit, band, bridges, panel, plan, portfolio, record


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    cmds = p.add_subparsers(dest='cmd', required=True)
    cmds.add_parser('think',help='以统一项读全库，找对手、同形操作和可执行输入。用 think --help 查看。')
    sub = cmds.add_parser('run',help='执行有类型的观测程序、重算结果或提取重复操作')
    sub.add_argument('source',help='JSON 程序、标准输入 - 或 @程序名')
    sub.add_argument('--index',type=int,help='重放已提取程序包中的一项，从零计数')
    mode = sub.add_mutually_exclusive_group()
    mode.add_argument('--check',help='重放并核对已有回执')
    mode.add_argument('--learn',action='store_true',help='从完整程序数组提取可重用的连续操作')
    sub = cmds.add_parser('frontier',help='按细化关系恢复回答，或返回下一个候选观测点')
    sub.add_argument('input',type=argparse.FileType('r',encoding='utf-8'),help='含有序轴、策略和已读答复的 JSON')
    sub.add_argument('--next',action='store_true',help='未完成时返回下一个查询点和各答复的编码')
    sub = cmds.add_parser('weigh',help='核对左权和二元读数相乘后的同址项，求可行权重与合计上界')
    sub.add_argument('input',type=argparse.FileType('r',encoding='utf-8'),help='JSON 规格，- 读标准输入')
    mode = sub.add_mutually_exclusive_group()
    mode.add_argument('--expand',action='store_true',help='列出指定权重乘积的各项和无配对约束下的展开')
    mode.add_argument('--margins',action='store_true',help='从两行两列的容量与两份边际和求最少配对')
    sub = cmds.add_parser('fibers',help='重放真实样本，找异目标同读数的证人和最少观测')
    sub.add_argument('panel',nargs='?')
    sub.add_argument('--at',help='只检查给定样本所在的格')
    sub.add_argument('--only',nargs='*',help='只读指定列，空列表表示不读')
    sub.add_argument('--mix',nargs='+',type=int,help='按列顺序取一个整数线性组合')
    sub.add_argument('--mod',type=int)
    sub.add_argument('--minimum',action='store_true',help='枚举所有最小列集和必要约束')
    sub = cmds.add_parser('price', help='精确求解小型观测表，或独立验算保存的证书')
    sub.add_argument('source', help='问题 JSON 路径、- 或 @案例名')
    sub.add_argument('--check', nargs='?', const='', help='证书文件，省略文件时验证入库案例')
    sub.add_argument('--drop',action='append',default=[],help='撤去指定表约束，可重复')
    sub = cmds.add_parser('weave',help='在无标签整数行上合成共同的二值余数读数')
    sub.add_argument('word')
    sub.add_argument('input',type=argparse.FileType('r',encoding='utf-8'))
    sub.add_argument('--trace',action='store_true')
    sub = cmds.add_parser('pulse',help='按角色生成有字节上限的工作上下文')
    sub.add_argument('focus',nargs='?')
    sub.add_argument('--role',choices=['lead',*pulse.ROLES],default='lead')
    sub.add_argument('--bytes',type=int,default=4096)
    sub.add_argument('--expand-to',type=int,help='数值或对照组不完整时自动扩容到指定字节上限，仍缺项则报错')
    sub.add_argument('--since',help='与旧帧的差分')
    sub = cmds.add_parser('state',help='按任务或事实读可核验的数值、条件、比较和后继操作')
    sub.add_argument('focus')
    mode = sub.add_mutually_exclusive_group()
    mode.add_argument('--since',help='相对已存状态的变化，可用 apply 重建')
    mode.add_argument('--check',help='核对已存状态与当前证据')
    sub = cmds.add_parser('apply',help='在旧帧上重放差分')
    sub.add_argument('base')
    sub.add_argument('delta')
    cmds.add_parser('fuse',help='重新核对并汇合三路交接').add_argument('answers',nargs=3)
    sub = cmds.add_parser('recall',help='从草案召回历史 IL')
    sub.add_argument('claim')
    sub.add_argument('--work')
    sub.add_argument('--reserve',type=int,default=5,help='额外候补只给编号，0 只返回正文列表')
    sub.add_argument('--peer',action='append',default=[])
    sub.add_argument('-k','--limit',type=int,default=5)
    for command in ('build','stats','audit','equiv','adversary'):
        cmds.add_parser(command)
    cmds.add_parser('sources').add_argument('key')
    sub = cmds.add_parser('prior',help='查前例、同构、结论边界与历史引用')
    key = sub.add_mutually_exclusive_group()
    key.add_argument('query',nargs='?')
    key.add_argument('--form',help='按前缀项 JSON 或 fact:编号找同形候选')
    key.add_argument('--export',action='store_true',help='导出来源、引用位置、知识、调研与关系')
    sub.add_argument('-k','--limit',type=int,default=5)
    sub = cmds.add_parser('grow',help='跨题待查来源，或从给定节点沿有条件的操作向前走')
    sub.add_argument('seed',nargs='?')
    sub.add_argument('--to',dest='goal')
    sub.add_argument('--depth',type=int,help='默认向前展开 16 步，指定 --to 则自动查到目标。仅给 --to 时回溯起点。')
    sub.add_argument('--compare',nargs=2,metavar=('LEFT','RIGHT'),help='核对两份实验数值、任务和搜索条件')
    sub.add_argument('--check-values',action='store_true',help='核对登记实验的 JSON、SHA-256 和实际取值')
    sub.add_argument('-k','--limit',type=int,default=6)
    for command in ('find','bridges','next','start'):
        sub = cmds.add_parser(command)
        sub.add_argument('-k','--limit',type=int,default=3 if command=='next' else 8)
        if command=='find':
            sub.add_argument('query')
            sub.add_argument('--hops',type=int,default=2,choices=range(4))
        if command=='bridges':
            sub.add_argument('key',nargs='?')
            sub.add_argument('--linked',action='store_true')
        if command=='next':
            sub.add_argument('--history',action='store_true')
            sub.add_argument('--without',action='append',default=[])
        if command=='start':
            sub.add_argument('task',nargs='?')
    sub = cmds.add_parser('observe')
    sub.add_argument('goal', nargs='?', default='rev:R0')
    sub.add_argument('--at', help='read only data from this commit')
    sub.add_argument('--seed', help='IL file stem')
    sub.add_argument('-k','--limit',type=int,default=3)
    for flag in ('without','assume','world'):
        sub.add_argument('--'+flag,action='append',default=[])
    sub = cmds.add_parser('drift')
    sub.add_argument('--path',help='JSON array of [gate, mass, mark_mass] on nested sets')
    sub = cmds.add_parser('shadow')
    for name in ('n','period','pairs','background'):
        sub.add_argument('--'+name,type=int,required=True)
    sub.add_argument('--offsets',type=int,nargs=4,default=[6,12,18,24])
    sub = cmds.add_parser('signal')
    sub.add_argument('--hist', help='JSON object mapping H to nonnegative counts')
    sub = cmds.add_parser('erase')
    sub.add_argument('file',type=argparse.FileType('r',encoding='utf-8'))
    sub.add_argument('--target',type=int)
    sub.add_argument('--upper',action='store_true')
    sub = cmds.add_parser('ladder')
    sub.add_argument('k',type=int)
    sub.add_argument('--gates',nargs='*',type=int,default=[])
    sub.add_argument('--brief',action='store_true')
    sub = cmds.add_parser('transfer')
    sub.add_argument('leaves',nargs='*',default=['OL4','WZ3','MLB'])
    sub = cmds.add_parser('response')
    for name in ('r','target'):
        sub.add_argument('--'+name,type=int,required=True)
    for name in ('rows','columns','q'):
        sub.add_argument('--'+name,nargs='+',type=int,required=True)
    sub = cmds.add_parser('band')
    for name in ('r','q','s','h','target'):
        sub.add_argument('--'+name, type=int,required=True)
    sub.add_argument('--rows',nargs='+',type=int,required=True)
    sub = cmds.add_parser('panel')
    sub.add_argument('degree',type=int,choices=(1,2,3))
    for command in ('why','impact','gap','world'):
        sub = cmds.add_parser(command)
        if command!='world':
            sub.add_argument('key')
        if command=='gap':
            sub.add_argument('right')
        sub.add_argument('--n',type=int)
        for flag in ('world','assume','drop'):
            sub.add_argument('--'+flag,action='append',default=[])
    sub = cmds.add_parser('record')
    sub.add_argument('id')
    sub.add_argument('event',choices=['claim','release','finish','park','reopen'])
    sub.add_argument('evidence')
    sub.add_argument('reason')
    args = p.parse_args()
    if getattr(args,'limit',1)<1:
        p.error('limit must be positive')
    return args


def run(a):
    if a.cmd=='run':
        import procedure
        return procedure.command(a.source,a.check,a.learn,a.index)
    if a.cmd=='frontier':
        import frontier
        with a.input as f:
            return frontier.replay(json.load(f),a.next)
    if a.cmd=='weigh':
        with a.input as f:
            d = json.load(f)
            return weigh.margins(d) if a.margins else weigh.solve(d,expand=a.expand)
    if a.cmd=='price':
        return price.command(a.source,a.check,a.drop)
    if a.cmd=='weave':
        with a.input as f:
            return weave.synthesize(json.load(f),a.word,a.trace)
    if a.cmd=='apply':
        return pulse.apply(pulse.load(a.base),pulse.load(a.delta))
    if a.cmd=='observe':
        return observe(a.goal, a.without, a.at, a.limit, a.seed, a.world, a.assume)
    if a.cmd=='drift':
        return compare(json.loads(a.path)) if a.path else archived()
    if a.cmd=='shadow':
        return shadow(a.n,a.period,a.pairs,a.background,a.offsets)
    if a.cmd=='signal':
        if a.hist is None:
            return compile_test()
        hist = json.loads(a.hist)
        if not isinstance(hist,dict) or any(not k.isdecimal() or str(int(k))!=k for k in hist):
            raise ValueError('直方图必须用非负整数的十进制表示作键')
        return extract({int(k):v for k,v in hist.items()})
    if a.cmd=='ladder':
        return ladder(a.k,a.gates,a.brief)
    if a.cmd=='erase':
        with a.file as f:
            data = json.load(f)
        if a.target is not None:
            data['target'] = a.target
        return upper(data) if a.upper else blind(data)
    if a.cmd=='transfer':
        return transfer(a.leaves)
    if a.cmd=='response':
        return response(a.rows,a.columns,a.r,a.q,a.target)
    if a.cmd=='band':
        return band(a.rows,a.r,a.q,a.s,a.h,a.target)
    if a.cmd=='audit':
        return audit()
    if a.cmd=='panel':
        return panel(obj('x/rev/kill.json'),a.degree)
    if a.cmd=='equiv':
        return [dict(scope=g['scope'],refs=g['refs'],classes=EGraph(g['eq']).classes())
                for g in obj('x/kg/equations.json')]
    if a.cmd=='next':
        return plan(a.limit,a.history,a.without)
    if a.cmd in ('why','gap','impact','world'):
        data = dataset()
        def context(drop):
            return Context(*data,worlds=a.world,assume=a.assume,drop=drop,n=a.n)
        ctx = context(a.drop)
        out = dict(N=a.n,worlds=a.world or ['project'],conflicts=ctx.conflicts)
        if ctx.conflicts:
            return dict(out,status='inconsistent')
        if a.cmd=='why':
            out.update(ctx.why(a.key))
        if a.cmd=='gap':
            out.update(ctx.compare(a.key,a.right))
        if a.cmd=='world':
            out.update(assumed=sorted(ctx.env),available=sorted(ctx.active()-ctx.env))
        if a.cmd=='impact':
            after = context(a.drop+[a.key])
            before, now = ctx.active(), after.active()
            out.update(drop=a.key,withdrawn=sorted(before-now),gained=sorted(now-before),
                       still_active=sorted((before & now)-after.env),
                       support_changed=sorted(x for x in ctx.labels if ctx.missing(x)!=after.missing(x)))
        return out
    db = connect(a.cmd=='build')
    try:
        if a.cmd=='fibers':
            if not a.panel and (a.only is not None or a.mix or a.mod is not None or a.at is not None or a.minimum):
                raise ValueError('supply a panel id')
            return fibers.query(db,a.panel,only=a.only,at=a.at,mix=a.mix,mod=a.mod,minimum=a.minimum)
        if a.cmd=='state':
            import memory
            result = memory.state(db,a.focus)
            if a.check:
                saved = pulse.load(a.check)
                pulse.verify(saved)
                if pulse.encode(saved)!=pulse.encode(result):
                    raise ValueError('state changed, use --since to inspect')
                return dict(verified=result['id'])
            return pulse.delta(pulse.load(a.since),result) if a.since else result
        if a.cmd=='adversary':
            return relay.status(db)
        if a.cmd=='pulse':
            result = (pulse.frame(db,a.focus,a.role,a.bytes) if a.expand_to is None else
                      pulse.complete_frame(db,a.focus,a.role,a.bytes,a.expand_to))
            return pulse.delta(pulse.load(a.since),result) if a.since else result
        if a.cmd=='fuse':
            return pulse.fuse(db,[pulse.load(p) for p in a.answers])
        if a.cmd in ('build','stats'):
            return stats(db)
        if a.cmd=='sources':
            return source_map(db,a.key)
        if a.cmd=='grow':
            if a.compare or a.check_values:
                import measure
                if (a.compare and a.check_values) or a.seed or a.goal or a.depth is not None:
                    raise ValueError('choose one of a route, --compare or --check-values')
                return measure.compare(db,*a.compare) if a.compare else measure.audit(db)
            if (a.depth is not None and a.depth<1) or a.limit<1:
                raise ValueError('depth and limit must be positive')
            if a.goal and not a.seed:return growth.origins(db,a.goal,a.depth,a.limit)
            return growth.explore(db,a.seed,a.goal,a.depth,a.limit)
        if a.cmd=='recall':
            if a.reserve<0:
                raise ValueError('reserve must be nonnegative')
            return pulse.recall(a.claim,a.work,a.limit,a.peer,a.reserve,db)
        if a.cmd=='prior':
            if a.form is not None:
                term = a.form if a.form.startswith('fact:') else json.loads(a.form)
                return conclusion.candidates(db,term,a.limit)
            if a.export:
                return prior.export(db)
            return prior.lookup(db,a.query,a.limit) if a.query else prior.counts(db)
        if a.cmd=='find':
            return retrieve(db,a.query,a.limit,a.hops)
        if a.cmd=='bridges':
            return bridges(db,a.key,a.linked)[:a.limit]
        if a.cmd=='record':
            return record(db,dict(id=a.id,event=a.event,evidence=a.evidence,reason=a.reason))
        if a.cmd=='start':
            board = plan(3)
            task = portfolio()[a.task] if a.task else next(iter(board['next']),None)
            if not task:
                return board
            seeds = task['uses']+[task['target']]
            paths = {k:db.execute('select path from node where id=?',(k,)).fetchone()[0]
                     for k in seeds}
            interfaces = [b for b in bridges(db) if b['dst']==task['target'] or
                          (b['src'] in seeds and b['dst'] in seeds)]
            cites = sorted({v[0] for k in seeds for v in db.execute(
                "select b from edge where a=? and rel='cites'",(k,))})
            return dict(task=task,prior=prior.brief(db,task,a.limit),attention=brief(db,task,a.limit),
                        growth=growth.entries(db,seeds),
                        parallel=[t['id'] for t in board['next'] if t['id']!=task['id']],
                        inputs=paths,
                        citations=cites,transfers=interfaces[:a.limit],
                        nearby=retrieve(db,task['target'],a.limit,2),
                        review=board['review'],recent_claims=board['recent_claims'])
    finally:
        db.close()


if __name__=='__main__':
    try:
        if sys.argv[1:2]==['think']:
            import think
            sys.exit(think.command(sys.argv[2:]))
        args = arguments()
        result = run(args)
        if args.cmd in ('pulse','apply','state'):
            print(pulse.encode(result))
        else:
            print(json.dumps(result,ensure_ascii=False,indent=2))
    except (ValueError,KeyError,TypeError,IndexError,sqlite3.Error,OSError) as error:
        sys.exit(str(error))
