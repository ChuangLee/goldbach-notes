"""Live capacity checks and a small JSON entry to the research language."""
from contextlib import closing
from collections import Counter
from pathlib import Path
import json,sys

import atlas
import horizon
import terms
import withdraw

PUBLIC={'reach','gap','examine','repair','respond','quotient','cheapest','guard',
        'support','withdraw','survival','joint','closure','retest','resolution','freedom','mixtures',
        'tilings','sensor','histogram','continuation','bounded','tailspace','intervene','routes','filters',
        'visibility','uncover','stimulus','identify','copivot','replica'}


def run(data):
    """Only data, no lookup, file loads, procedures or code from a request."""
    if not isinstance(data,dict):
        raise ValueError('expected an experiment object')
    if 'op' not in data:
        if 'system' in data:
            data=dict(op='repair',args=[data])
        elif set(data) in ({'old','new'},{'old','new','options'}):
            return run(dict(op='gap',args=[run(dict(op='reach',args=[data[s]]))
                           for s in ('old','new')],param=data.get('options')))
        else:
            data=dict(op='reach',args=[data])
    op=data['op']
    if (not isinstance(op,str) or op not in PUBLIC or set(data)-{'op','args','param'}
            or not isinstance(data.get('args'),list)):
        raise ValueError('expected supported op, args and optional param')
    inputs=['value'+str(i) for i in range(len(data['args']))]
    t=['term:blind',op,inputs,'local',data.get('param'),None,[]]
    terms.validate(t)
    return terms.run_op(t,data['args'],None)


def inputs(db,*,external=True):
    rows=list(db.execute("select id,kind,path from node where kind in ('term','procedure') order by id"))
    paths=dict(db.execute('select id,path from node'))
    entries={k:terms.load(db,k) for k,kind,path in rows}
    lineage=horizon.dependencies(entries,paths,external=external)
    programs={k for k,t in entries.items() if
              (k.startswith('term:') and t[1] not in horizon.DATA) or
              (k.startswith('proc:') and t[3][0]==['start','reading'])}
    return paths,entries,lineage,programs


def origins(db,ids=()):
    paths,entries,lineage,programs=inputs(db)
    if ids and not all(k in entries for k in ids):
        raise ValueError('expected term: or proc: IDs')
    owners={k:horizon.owner(k,paths[k]) for k in entries}
    def compare(k,t):
        share=sorted(set(lineage[k])&set(lineage[t]))
        return [[src,lineage[k][src],lineage[t][src]] for src in share]
    if ids:
        from itertools import combinations
        return dict(inputs={k:lineage[k] for k in ids},
                    overlap=[[k,t,compare(k,t)] for k,t in combinations(ids,2)])
    shared=[]
    for k in sorted(programs):
        for t in sorted(programs):
            if k<t and owners[k] and owners[t] and owners[k]!=owners[t]:
                chains=compare(k,t)
                if chains:
                    shared.append([k,t,chains[0]])
    return dict(programs=len(programs),cross_owner_pairs=len(shared),
                example=next((r for r in shared if 'term:probe49' in r[:2]),shared[:1] or None))


def desk(db):
    # Count the inventory separately from executions. A citation, an input,
    # a mathematical proof and a test on a finite model have different force.
    inv=dict(db.execute('select kind,count(*) from node group by kind'))
    actual=withdraw.solve(terms.evaluate(db,'term:branches')['value'])
    hit=withdraw.audit(actual)
    out=dict(proof=dict(summary=actual['summary'],stress=hit,
                        run=['term:withdraw51','term:joint51']),
             intuition=origins(db),language={},tool={},validation={})
    out['intuition']['replay']='experiments/X51/intuition.py --check'
    if db.execute("select 1 from node where id='term:census51'").fetchone():
        report=terms.evaluate(db,'term:census51')['value']
        out['proof']['visibility']=dict(report['summary'],run='think blind visible',
             direct_unseen=report['frontier'])
        if report['summary']['full_unrestricted']:
            out['proof']['together']=dict(compact_joint(report),run='think blind together')
        if db.execute("select 1 from node where id='term:expose51'").fetchone():
            plan=terms.evaluate(db,'term:expose51')['value']
            out['proof']['parallel']=dict(plan['summary'],run='think blind force',
                 scope='每次同时读全部合取，目标是所有原子')
    if db.execute("select 1 from node where id='term:intervene51'").fetchone():
        design=terms.evaluate(db,'term:intervene51')['value']
        before=design['root_rival']
        out['proof']['simultaneous']=dict(design['summary'],run='term:intervene51',
            changed=sorted(set(before['active'][0])^set(before['active'][1])) if before else [])
        import filters
        compact=filters.solve(terms.evaluate(db,'term:branches')['value'],design['summary']['minimum'])
        out['proof']['filters']=dict(compact['summary'],run='think blind filters')
    if db.execute("select 1 from node where id='term:gap51'").fetchone():
        gap=terms.evaluate(db,'term:gap51')['value']
        out['language']=dict(old=gap['old'],new=gap['new'],gain=gap['gain'],lost=gap['lost'],
            ask=gap['test']['labels'],run=['term:gap51','term:judge51'])
        tool=terms.evaluate(db,'term:cheapest51')['value']
        out['tool']=dict(questions=tool['query'],cost=tool['cost'],rank=tool['rank'],
                         run=['term:cheapest51','term:guard51','term:repair51','term:respond51'])
        audit=terms.evaluate(db,'term:guard51')['value']
        out['validation']=dict(existing=len(audit['checks']),predictable=audit['available'],
            run=['term:guard51','term:metagap51','term:pair51'])
    if db.execute("select 1 from node where id='term:retest51'").fetchone():
        retest=terms.evaluate(db,'term:retest51')['value']
        out['validation']['recombination']=dict(seed=retest['seed']['query'],
            admissible=len(retest['task']),graph_tie=retest['same_graph'],
            external=retest['alone'].get('query'),run=['term:closure51','term:retest51'])
        report=terms.evaluate(db,'term:resolution51')['value']
        out['language']['moments']=dict(order=report['order'],diameter=report['diameter'],
            error=report['radius'],run='term:resolution51')
        if db.execute("select 1 from node where id='term:freedom51'").fetchone():
            joint=terms.evaluate(db,'term:freedom51')['value']
            true=terms.evaluate(db,'term:slabs51')['value']
            out['validation']['competition']=dict(lower=joint['lower']['diameter'],
                upper=joint['upper']['diameter'],joint=true['diameter'],
                run=['term:freedom51','term:slabs51'])
    if db.execute("select 1 from node where id='term:mixtures51'").fetchone():
        read=terms.evaluate(db,'term:readings51')['value']
        formula=terms.evaluate(db,'term:mixtures51')['value']
        out['tool']['all_mixtures']=dict(rows=len(read['rows']),known=len(read['known']),
                joint=formula['query'],terms=len(formula['formula']),run='term:mixtures51')
    if db.execute("select 1 from node where id='term:sensor51'").fetchone():
        probe=terms.evaluate(db,'term:sensor51')['value']
        area=terms.evaluate(db,'term:histogram51')['value']
        hit=next(x for x in probe['periods'] if x['outside']['total'])
        larger=terms.evaluate(db,'term:reopen51')['value']
        out['language']['invent']=dict(zero=probe['zero'],nonzero=probe['nonzero'],
            rule=[hit['mod'],hit['outside']['selected']],run='term:sensor51')
        out['validation']['after_growth']=dict(answers=larger['bits']['total'],
            outside=[x['bits']['outside']['total'] for x in (probe,larger)],
            new_equations=[eq for eq in larger['zero'] if eq not in probe['zero']],
            run='term:reopen51')
        out['validation']['larger_domain']=dict(m=area['m'],missing=area['dimension'],
            generator=area['generator'],run=['term:tilings51','term:histogram51'])
    if db.execute("select 1 from node where id='term:allwalks51'").fetchone():
        period=terms.evaluate(db,'term:eventual51')['value']
        plus=terms.evaluate(db,'term:offset51')['value']
        rival=terms.evaluate(db,'term:allwalks51')['value']
        out['language']['all_words']=dict(rank=period['rank'],
            first=period['first_failure'],new_formula=plus['decision']['formula'],
            run=['term:eventual51','term:offset51'])
        out['validation']['all_depths']=dict(N=212,rank=rival['rank'],
            rivals=rival['decision']['cuts'][-1],run='term:allwalks51')
    if db.execute("select 1 from node where id='term:uniques51'").fetchone():
        single=terms.evaluate(db,'term:uniques51')['value']
        out['validation']['no_repetition']=dict(N=212,diameter=single['diameter'],
            exit_histograms=single['worlds'],run='term:uniques51',
            next='experiments/X51/branches.py --check')
    if db.execute("select 1 from node where id='term:density51'").fetchone():
        menus=terms.evaluate(db,'term:density51')['value']
        out['language']['density']=dict(primes=menus['primes'],comparison=menus['density'],
            run='term:density51',scope='P2, 0/1, even N in the limit')
        if db.execute("select 1 from node where id='term:crossover51'").fetchone():
            result=terms.evaluate(db,'term:crossover51')['value']
            out['tool']['joint_gate']=dict(run='term:crossover51',
                formula=result['decision']['formula'],rank=result['rank'])
    out['inventory_only']={k:inv.get(k,0) for k in (
        'knowledge','rule','reverse','term','procedure','instrument','il','world','certificate')}
    out['scope']='按声明的接口和世界检验。库存计数不计入已测能力。'
    out['entry']=['think blind visible','think blind together','think blind filters','think blind tree',
                  'think blind term:probe49 term:meet-seven','think blind -',
                  'think run term:joint51','think run term:pair51']
    return out


def compact_joint(report):
    import copivot
    result=copivot.project(report)
    return dict(result['summary'],examples=result['exceptions'][:3])


def main(args):
    if args and args[0]=='together':
        import copivot,visibility
        report=visibility.scan(atlas.dataset())
        if len(args)>2:
            raise ValueError('expected at most one premise')
        return copivot.project(report,args[1]) if len(args)==2 else compact_joint(report)
    if args==['force']:
        import stimulus,visibility
        return stimulus.solve(visibility.scan(atlas.dataset())['tree'])
    if args and args[0]=='visible':
        import visibility
        return visibility.detail(visibility.scan(atlas.dataset()),args[1:])
    if len(args)==1 and args[0] not in ('tree','filters') and not args[0].startswith(('term:','proc:')):
        value=json.load(sys.stdin) if args[0]=='-' else json.loads(Path(args[0]).read_text())
        return run(value)
    with closing(atlas.connect()) as db:
        if args==['tree']:
            return withdraw.solve(terms.evaluate(db,'term:branches')['value'])
        if args==['filters']:
            import filters
            plan=terms.evaluate(db,'term:intervene51')['value']
            return filters.solve(terms.evaluate(db,'term:branches')['value'],plan['summary']['minimum'])
        return origins(db,args) if args else desk(db)
