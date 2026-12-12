"""Serial export, independent adversarial LPs and replay checks."""
import json
import hashlib
import math
from fractions import Fraction as Q
import numpy as np
from pred import (HERE, LO, HI, TH, TW, US, TS, WORLDS, DENSE_EXTREMA, Data, lib, density_unit, exact_sum,
                  evaluate, compare_group, conditions, level, iroot)
from model import coefficient_map
from dual import unrestricted_upper, exact_transport
from limit import buchstab, fixed_limit, optimized_limit


def save(name,obj):
    with (HERE/name).open('w') as f:
        json.dump(obj,f,separators=(',',':'),ensure_ascii=False,allow_nan=False); f.write('\n')


def cfg(row):
    cl,a,b,u,t=row[:5]
    return cl,round(a*10),round(b*10) if b is not None else None,u or 0,t or ()


def split(front,rec,data):
    groups={}; seen=set(); seq=0
    for row in sorted(front,key=lambda r:(-round(r[6],8),len(r[0]),-r[1],r[7]['id'])):
        name=row[7]['id']; r=rec[name]; cl,a,b,u,t=cfg(row)
        n=r['witness_N']; i=data.ns.index(n); at=[tuple(k) for k,v in r['robust']]; coeff=[Q(v) for k,v in r['robust']]
        cmap=coefficient_map(at,coeff,n,u); raw=sorted(k for k in cmap if k[0]!='I')
        signature=(u,tuple(raw))
        if signature in seen: continue
        K=sum(c*exact_sum(data,i,k) for k,c in cmap.items() if k[0]=='I')
        gs=[cmap[k]*exact_sum(data,i,k) for k in raw]; rad=(K+sum(gs))/sum(map(abs,gs))
        assert abs(float(rad)-row[6])<1e-7 and K>0
        opens=[dict(key=k,a=str(cmap[k]),gain0=str(gain),side='ge' if gain>0 else 'le') for k,gain in zip(raw,gs)]
        # Put the known Type I discrepancy in the highest Omega layer. Signed
        # moments then retain a direct, single-feature density estimate.
        pivot=next((j for j,k in enumerate(raw) if k[0]=='C'),0)
        quantum=Q(1,math.lcm(*(v.denominator for v in cmap.values())))
        ids=[f'G1_{j:02}' for j in range(seq+1,seq+3+len(raw))]; seq+=len(ids)
        g=dict(row=name,levels=[a,b,u],program=r['robust'],reference_N=n,reference_I=str(K),
               radius=str(rad),quantum=str(quantum),open=opens,pivot=pivot,nodes=ids,limit=fixed_limit(r['robust'],u))
        groups[ids[0]]=g; seen.add(signature)
        if len(groups)==3: break
    save('conditions.json',groups); conditions.cache_clear(); compare_group.cache_clear()
    return groups


def nodes(groups,worlds):
    out=[]
    for name,g in groups.items():
        ids=g['nodes']; u=g['levels'][2]; w=worlds[name]; a=g['levels'][0]/10
        def put(j,kind,par,st,grade,stmt,results):
            flags=[int(r[1]==0 and r[0]>0) for r in results]
            out.append(dict(id=ids[j],kind=kind,parents=par,stmt=stmt,pred='x/rev/gen/V1/pred.py:'+ids[j],src='gen:1/V1',st=st,worlds=flags,g=grade))
        put(0,'A',['GEN'],'c','p',f'AND({",".join(ids[1:])}) => SUM(phi[{g["row"]}])>=({g["quantum"]})*W>0', [v['and'] for v in w])
        put(1,'L',[ids[0]],'k','p',f'finite_cells(phi[{g["row"]}])<=1_P; B=prefix_lower(u={u},theta={a}); I_d=SUM([d|m]); W=I_1/count_left>0; sum(parts)=SUM(phi)-({g["quantum"]})*W [Buchstab,GRH/BV]',[v['k'] for v in w])
        for j,o in enumerate(g['open']):
            s=1 if o['side']=='ge' else -1; op='>=' if s>0 else '<='; sign='-' if s>0 else '+'
            coef=s*Q(o['a']); f=f'({coef})*{o["key"][0]}({",".join(map(str,o["key"][1:]))})'
            if j==g['pivot']:
                # Per-summand drift: Kweight(m) is the I part of phi. H0 is evaluated only at the reference N.
                f+=f'+({s})*(Ipart[{g["row"]}](m)-(({g["reference_I"]})*h+({g["quantum"]})/count_left))'
            stmt=f'forall even N>>1: SUM_p({f}) {op} (1{sign}({g["radius"]}))*({abs(Q(o["gain0"]))})*SUM_p(h); h=H(N)/(H({g["reference_N"]})*count_left); H=singular_series(N)*N/log(N)^2'
            put(2+j,'L',[ids[0]],'o','n',stmt,[v['open'][j] for v in w])
    with (HERE/'leaves.jsonl').open('w') as f:
        for node in out: f.write(json.dumps(node,ensure_ascii=False,separators=(',',':'))+'\n')
    return out


def outer(front,rec):
    witnesses={}; cache={}; bounds={}; strict={}
    previous=(HERE/'probes.json')
    replay=json.loads(previous.read_text()) if previous.is_file() else {}
    signature=hashlib.sha256(json.dumps([r[:5] for r in front],separators=(',',':')).encode()).hexdigest()
    probes=replay.get('probes',{}) if replay.get('grid_sha256')==signature else {}
    panel=set(json.loads((HERE/'certificates.json').read_text())['Ns'])
    maxcls=('I','T','D','rawD','C2','C3','C4','tau')
    def run(n,cl,a,b,u,t):
        key=(n,tuple(cl),a,b,u,tuple(t))
        if key not in cache:
            w=unrestricted_upper(n,cl,a,b,u,t)
            cache[key]=None if w is None else float(w['delta'])
        return cache[key]
    for u in US:
        full=next(r for r in front if tuple(r[0])==maxcls and r[1:4]==[.5,.3,u]); code=full[7]['id']
        choices=[]
        dense_at={3:80348,4:81106,5:153376}
        for n in dict.fromkeys((rec[code]['witness_N'],dense_at.get(u,154936),154936,111466)):
            w=unrestricted_upper(n,maxcls,5,3,u,TS)
            if w: choices.append(w)
        w=min(choices,key=lambda w:w['delta']); n=w['N']
        ex=exact_transport(n,maxcls,5,3,u,TS,w)
        witnesses[f'full_{u}']=ex; strict[u]=float(Q(ex['delta']))
        print('outer full',u,strict[u],flush=True)
    w=unrestricted_upper(111466,('I','T'),5,3,0,())
    witnesses['twist']=exact_transport(111466,('I','T'),5,3,0,(),w)
    assert Q(witnesses['twist']['delta'])==0
    selected={}
    by_id={row[7]['id']:row for row in front}
    for group in conditions().values():
        rid=group['row']; n=group['reference_N']; cl,a,b,u,t=cfg(by_id[rid])
        w=unrestricted_upper(n,cl,a,b,u,t)
        if w is not None:
            w=exact_transport(n,cl,a,b,u,t,w); witnesses[rid]=w
            selected[rid]=(float(Q(w['delta'])),n,rid)
    for row in front:
        cl,a,b,u,t=cfg(row); rid=row[7]['id']; n0=rec[rid]['witness_N']; lo=row[6]
        if cl==['I','T']:
            bounds[rid]=[0.,111466,'twist']; continue
        options=[selected[rid]] if rid in selected else []
        if u: options.append((strict[u],witnesses[f'full_{u}']['N'],f'full_{u}'))
        if rid in probes and probes[rid][0] in panel:
            coord,cached=probes[rid]
            options.append((cached,coord,'probe'))
        # A previously measured radius at an N still in the refined panel is
        # still an upper bound. Reprice new bottlenecks and uncovered banks.
        targets=(n0,111466,154936) if not probes or not options else ((n0,) if n0 in DENSE_EXTREMA else ())
        for n in dict.fromkeys(targets):
            if options and min(x[0] for x in options)<=lo+3e-7: break
            up=run(n,cl,a,b,u,t)
            if up is not None: options.append((up,n,'composite-LP'))
        if options:
            up,n,src=min(options,key=lambda e:e[0]); assert lo<up+3e-6,(rid,lo,up)
            bounds[rid]=[max(lo,up),n,src]
        else: bounds[rid]=[None,None,None]
    save('dual-witnesses.json',witnesses)
    return bounds,strict


def verify_probes():
    front=json.loads((HERE/'frontier.json').read_text())
    probes=json.loads((HERE/'probes.json').read_text())['probes']
    lib.sieve(HI)
    for row in front:
        rid=row[7]['id']
        if rid not in probes: continue
        n,stored=probes[rid]
        result=unrestricted_upper(n,*cfg(row))
        assert result is not None and abs(result['delta']-stored)<1e-6,(rid,n)
    print('remeasured',len(probes),'independent composite LPs',flush=True)


def cardinality_front(witnesses,groups,whole_window):
    """At the same N cover each possible single primitive by a tested sub-bank.
    A composite measure may depend on the sub-bank. Only one measured
    coordinate is available to the competing minorant at this N."""
    one=next(g for g in groups.values() if len(g['open'])==1)
    n=one['reference_N']; radius=Q(one['radius'])
    subbanks=[('twist',('I','T'),0,()),('global',('I','rawD','tau'),0,TS)]
    for u in US:
        layers=tuple(['I']+[f'C{k}' for k in (2,3,4) if k<u])
        subbanks.extend([(f'damp_{u}',('I','D'),u,TS),(f'layers_{u}',layers,u,())])
    cover={}
    for label,classes,u,ts in subbanks:
        key='one_'+label
        args=(n,classes,5,3,u,ts)
        candidate=unrestricted_upper(*args)
        if candidate is None: raise ArithmeticError(('missing one-coordinate upper',label))
        proof=exact_transport(*args,candidate)
        assert Q(proof['delta'])<=radius,(label,proof['delta'],radius)
        witnesses[key]=proof
        cover[key]=proof['delta']
    assert max(map(Q,cover.values()))==radius
    return {'at_most_0':'0','at_most_1':str(radius),'at_most_2':whole_window[0],
            'any_number':whole_window[1],'one_upper_N':n,'cover':cover,
            'metric':'original coordinates, independent signed relative errors, theta<=.5, theta2<=.3, a single rough exponent at a time'}


def legacy(data):
    M,L,C2,C3,S=data.central.T
    C=data.layers[4]; L4=C@(-1.)**np.arange(4); M4=C.sum(axis=1)
    def entry(g,load,m,l1):
        live=load>0; delta=np.where(live,g/np.where(live,load,1),np.inf)
        j=int(np.argmin(delta)); return {'delta':float(delta[j]),'N':data.ns[j],'support_margin':float(min(g/m)),
                                       'additive_per_rough_mass':float(min(g/m))/l1}
    return {'OL':entry(-L4,abs(L4),M4,1),'RLd':entry(.18*M-L,abs(L),M,1),
            'LAY':entry(.25*C2-.125*C3-S,abs(S)+.25*C2+.125*C3,M,1.375)}


def pointwise_replay(groups,data):
    total=0; max_excess=0.; primes=lib._S['isp']; sf=lib._S['mf']; om=lib._S['Om']
    for g in groups.values():
        at=[tuple(a) for a,v in g['program']]; vals=[Q(v) for a,v in g['program']]; u=g['levels'][2]
        for n in data.ns:
            cm=coefficient_map(at,vals,n,u); m=np.arange(3,n-1,2)
            rough=sf[m]>iroot(n,u); phi=np.zeros(len(m))
            for k,c in cm.items():
                c=float(c)
                if k[0]=='I':
                    d=k[1]; phi[((d-3)*pow(2,-1,d))%d::d]+=c
                elif k[0]=='C': phi+=c*(rough & (om[m]==k[2]))
                elif k[0]=='D': phi+=c*rough*(-float(Q(k[2])))**om[m].astype(float)
                else: raise KeyError(k)
            max_excess=max(max_excess,float(max(phi-primes[m]))); total+=len(m)
    if max_excess>1e-10: raise AssertionError(max_excess)
    return [total,max_excess]


def complete(front,rec,data):
    from dense import all_even
    groups=split(front,rec,data); worlds={n:[] for n in groups}
    for world in WORLDS:
        d=data if world=='real' else Data(LO,HI,world)
        for name,g in groups.items():
            r=evaluate(g,d); worlds[name].append(r)
            assert r['and'][1]==(0 if world=='real' else d.n) and r['positive'][1]==r['and'][1],(world,name,r)
            if world=='real': assert all(x[1]==0 for x in r['open'])
    out=nodes(groups,worlds)
    outer_bounds,strict=outer(front,rec)
    old=legacy(data); profiles={}
    for u in US:
        profiles[u]={}
        for a in TH:
            profiles[u][a]={}
            for b in TW:
                profiles[u][a][b]=optimized_limit(a,b,u,TS,('I','T','D','C2','C3','C4'))
    cells=pointwise_replay(groups,data)
    dense=all_even(groups)
    for g in groups.values():
        a,b,u=g['levels']; check=dense['certificates'][f'{u}/{a}']
        assert Q(g['radius'])==Q(check['delta']) and check['violations']==0
        assert all(r[1]==0 for r in check['open_checks'])
    full_witnesses=json.loads((HERE/'dual-witnesses.json').read_text())
    global_window=[max(Q(v['delta']) for v in dense['certificates'].values()),
                   max(Q(full_witnesses[f'full_{u}']['delta']) for u in US)]
    assert global_window[0]<=global_window[1]
    cardinality=cardinality_front(full_witnesses,groups,list(map(str,global_window)))
    save('dual-witnesses.json',full_witnesses)
    for row in front:
        rid=row[7]['id']
        row[7].update(full_span_upper=outer_bounds[rid][0],upper_at=outer_bounds[rid][1])
    with (HERE/'frontier.json').open('w') as f:
        f.write('[\n'+',\n'.join(json.dumps(row,separators=(',',':'),allow_nan=False) for row in front)+'\n]\n')
    audit={'grades':{'window':'n','Buchstab':'d'},'window':[LO,HI],'Ns':data.ns,'distinct_mod_30030':len(set(n%30030 for n in data.ns)),
           'world_order':WORLDS,'world_checks':worlds,'pointwise_replay':["odd m from 3 to N-3 (all m, including unreflected), per selected certificate",*cells],
           'normalization':{'support':'p prime, 2<p<N-1; zero outside; denominator pi(N) includes 2 and possibly N-1',
               'nominal':'max_c min_N sum(phi)/pi(N); certificates.nominal',
               'delta':'sup{r:min_N (sum(phi)-r*sum_nonI |a_j S_j|)/pi(N)>0}; shared robust witness; zero centre has zero relative error',
               'centre':'window sensitivity uses the true signed sum of each original feature; leaves use independent H-scaled reference at one bottleneck and a known Type I correction',
               'zero':'[0,0] convention if positive margin impossible; no feasibility at r=0 in this case',
               'sieve_policy':'global coefficients on lower/-upper odd Rosser and locally pruned Buchstab packets, exact wheels, each raw moment/layer/tau. All primitive divisors independently charged after expansion. Pruning depends only on floor(N^theta), floor(N^(1/u)), gcd(N,30030).',
               'outer':'raw, unrestricted shared or local coefficients: per-N composite measures match every eligible Type I divisor and bound every raw feature discrepancy. outer[ID]=[upper,N,witness]; compare frontier delta for gaps.',
               'tail':'unrestricted D: both parities, k<=12 exact; for k>12 interval hull between 0 and (-t)^first for each t<1; t=1 exact. tau tail includes all nonsquarefree residues.'},
           'outer':outer_bounds,'full_bank_exact_outer':strict,'legacy':old,'buchstab':{u:c.tolist() for u,c in buchstab().items()},
           'infinite_rough_LP':profiles,'limit_policy':'H-scale rough moments and C2/3/4, linear sieve f,F and parity packets (twisted absolute divisor sums o(H)); no tau/global damped main in this reoptimization',
           'split_policy':'rank distinct (u, active non-I primitive set) by radius; ties prefer sparsity then larger theta. Reference H=S(N)N/log^2(N), each component fitted at the indicated common bottleneck. Quantum gives a closed estimate at the open radius.',
           'DENSE_EXTREMA':DENSE_EXTREMA,'dense_real':dense,'whole_window_peak':[str(v) for v in global_window],
           'cardinality':cardinality,
           'dictionary':{'one':'support constant','D(u,t)':'rough signed moment, u=0 means global','C(u,k)':'rough Omega=k indicator',
               'tau(0)':'squarefree','tau(j),1<=j<=4':'tau(m) mod 4 == j-1','BL/BU':'prefix-pruned lower / negative upper',
               'L/U':'Rosser lower / negative upper','P*':'multiply by (1 + parity*lambda)/2','wheel':'exact initial odd primorial coprimality'},
           'nodes':len(out),'next':'fix T,D(1/2), theta2=.3; close remaining raw-divisor LP gaps with divisor-dependent prefix coefficients'}
    save('audit.json',audit)
    receipt(front,groups,audit)


def receipt(front,groups,audit):
    def pick(cl,a,b,u,t):
        return next(r for r in front if r[:5]==[cl,a,b,u,t])
    def fmt(xs): return ' / '.join(f'{v:.4f}' for v in xs)
    full=['I','T','D','rawD','C2','C3','C4','tau']; old=audit['legacy']
    rows=[pick(full,.5,.3,u,list(TS)) for u in US]; match=sum(v[0] is not None and abs(v[0]-r[6])<1e-6 for r in front for v in [audit['outer'][r[7]['id']]])
    top=list(groups.values())[0]; ref=top['reference_N']; u=top['levels'][2]; b=top['reference_I']; g=top['open']
    lines=['# [B] V1 · minorant LP','',
           '[i] 认领 [B] 接总线 29 的点态 minorant 前沿。',
           f'[n] [{LO},{HI}] 的 {len(audit["Ns"])} 个偶数含分层样本、端点、30030 倍数与密扫极值，模 30030 有 {audit["distinct_mod_30030"]} 个余类。{len(front)} 个 LP。',
           '[p] 域取 lib.ctx 的 2<p<N−1，其余 m 的函数值补零。分母为 π(N)。I 型单独的奇偶障碍引 Selberg。',
           '[n] margin 是零误差的最优值。δ* 是独立单侧半径的上确界，正性取 δ<δ*。两个最优程序均存于 certificates.json。',
           '[n] 逐项成本 E=Σⱼ|aⱼ Sⱼ|，先合并同一原始坐标，再取绝对值。δ*=sup_c min_N Σφ/E。负中心也用 |Sⱼ|。',
           '[p] B 是 R=[P⁻>z] 的 I 型下筛。Buchstab 前缀 Rᵢ=1−Σⱼ<ᵢ xⱼRⱼ，缺下界分枝取 0，减去上界得下界。局部乘积密度只选择剪枝。',
           '[p] 两个筛包的因子均限于 d≤D。奇偶包乘 (1±λ)/2 后展开。R⇒Ω≤u−1。轮筛掩码嵌套。无粗筛阻尼在 Ω>12 逐奇偶取区间盒，τ 由指数分拆及 bus 26 给出。',
           '[p] 系数有理化后从截距减去有限取值表上的最大超额。每个证书跨 N 共用，局部掩码仅依赖筛限及 gcd(N,30030)。',
           f'[n] θ=.5, θ₂=.3，u=3/4/5/6/8，混合全库 δ* 下沿 {fmt(r[6] for r in rows)}。',
           '[n] 固定粗 λ 与 C₃，θ=.2/.3/.4/.5。四次根半径 '+fmt(pick(['I','D','C3'],a/10,None,4,['1'])[6] for a in TH)+'，五次根半径 '+fmt(pick(['I','D','C3'],a/10,None,5,['1'])[6] for a in TH)+'。',
           f'[n] 同序全库上沿 {fmt(audit["full_bank_exact_outer"][u] for u in US)}。dual-witnesses.json 的合数有理测度匹配每个 d≤D 的 I 型和。',
           '[p] 对偶测度各非 I 坐标偏移 ≤δ|Sⱼ|，且只支撑于 m=N−p 为合数的点。误差盒包含该测度时，一切点态 minorant 的最坏和 ≤0。每个 u 的全库上证书均作有理数复核。',
           f'[n] {match}/{len(front)} 个格子的独立上沿与可达值相差 <10⁻⁶。其余格的两端在 frontier.json、audit.json.outer 中按 id 关联。',
           f'[n] 峰值 u={u}, θ=.5，φ=(B−λR−2C₃)/2，δ*={top["radius"]}。N={ref} 时 I 部分={b}，两笔有符号贡献 '+', '.join(o['gain0'] for o in g)+'。',
           '[p] u=3,4,5 的这条分枝统一满足 δ*=min_N (ΣB−L−2C₃)/(|L|+2C₃)，L=ΣλR，u=3 取 C₃=0。',
           f'[p] 全窗允许 0/1/≥2 笔原始非 I 型估计，最优半径依次为 0、{audit["cardinality"]["at_most_1"]}、{audit["cardinality"]["any_number"]}。N={audit["cardinality"]["one_upper_N"]} 的十二个有理对偶覆盖所有单坐标，含该 N 自选坐标的情况。',
           '[n] 最小非 I 型项数为 1，三次根支撑的 −(−t)^Ω/t 在 Ω=1,2 上取 1,−t。加入 .5 水平的 B 后，t=1 的单项前沿为 '+f'{pick(["I","D"],.5,None,3,["1"])[6]:.6f}。',
           f'[n] 五次根、θ=.5，C₂/C₃/C₄ 三笔分别收费的层指标程序达 {pick(["I","C2","C3","C4"],.5,None,5,None)[6]:.4f}。τ 单类（平方自由与四个余类分别收费）半径 {pick(["tau"],0.,None,None,None)[6]:.4f}。',
           '[n] θ₂=0/.1/.2/.3，单独 λ-扭 I 型均由 N=111466 的全水平匹配挡住。本组筛权在 θ=.5、t=.5 时的 I+T+D 在 u=4/5/6 的 θ₂=.3 才打开，依次 '+fmt(pick(['I','T','D'],.5,.3,j,['1/2'])[6] for j in (4,5,6))+'。',
           '[n] 同面板、同一逐坐标相对口径。OL、RLd、LAY 的 δ* 依次 '+fmt(old[k]['delta'] for k in ('OL','RLd','LAY'))+'。原 RHS 的 M 定值，LAY 的 C₂、C₃ 各自收费。',
           f'[n] 原 scan-real.json 的 M 归一化裕度为 OL .0055–.0231、RLd .0276–.0860、LAY .1629–.1685。峰值 {float(Q(top["radius"])):.4f} 为严格较大的相对半径。',
           f'[n] 改为各笔同受加性误差 εM，四次根新证书全窗 ε*={audit["dense_real"]["certificates"]["4/5"]["additive_per_rough_mass"]:.4f}。OL/RLd/LAY 在面板上的 ε* 分别为 '+fmt(old[k]['additive_per_rough_mass'] for k in ('OL','RLd','LAY'))+'。',
           '[d] 四次根 λ 开叶把 OL 的零上界放宽到正的 H 倍数，另收 C₃。RLd 和 LAY 取中央五次根支撑，跨支撑比较取同口径数值。',
           '[d] H=𝔖(N)N/log²N。b₁=1，bₖ′(u)=bₖ₋₁(u−1)/(u−1)，bₖ(k)=0 (k≥2)。B/H 取 u·exp(−γ)f(θu)，上筛用 F。扭和的绝对值总成本在该模型取 o(H)。',
           '[d] 本网格 s=θu≤4，下筛密度在 s≤2 取 0，在 2<s≤4 取 (2/θ)log(s−1)。奇偶筛包使用 s=min(θ,θ₂)u。',
           '[d] 选中窗口系数固定，(u,δ∞,净量/H,成本/H) 为 '+', '.join('(%s,%.5f,%.5f,%.5f)'%(q['levels'][2],q['limit']['delta'],q['limit']['gain_per_H'],q['limit']['load_per_H']) for q in groups.values())+'。',
           '[d] 同一粗筛矩库在密度上重解，θ=.5、θ₂=.3、上述五个 u 的 δ∞ 为 '+fmt(audit['infinite_rough_LP'][u][5][3] for u in US)+'。四次根的有限峰与大 N 取不同系数。',
           '[p] 每组以同一个瓶颈 N₀ 的各原始和定标 H(N)/H(N₀)。一片吸收已知 I 型漂移与一个格距，闭端点的逐片估计合计推出 Σφ≥一个格距。',
           '[n] 选择三个不同的 (u,活动非 I 坐标集) 半径峰。leaves.jsonl 的每个 A 节点在四个假世界逐行失败。各子叶分别实测。',
           f'[n] 三个证书另扫全窗 {audit["dense_real"]["rows"]} 个偶数，δ* 与面板一致，各开叶真实反例均为 0。三份程序在面板的全部 {audit["pointwise_replay"][1]} 个奇 m 上最大超额为 0。',
           f'[p] 全窗逐一固定 u，原库峰值的可达端与对偶端为 {audit["whole_window_peak"]}。层计数用模 998244353 的 NTT，整数界与全窗交叉相乘检查在 dense.py。',
           '[n] 复现 `tools/run-limited.sh -m 2 python3 -B x/rev/gen/V1/run.py`。追加 `--check` 复核有理证书及五世界入口，`--probes` 重算初始面板的独立合数 LP。区间保存在 frontier.json 第八列。',
           '[i] 下一次变异固定 t=.5、θ₂=.3，按最小素因子分裂扭筛权，输入 audit.json.outer 的未闭合格。']
    (HERE/'logs'/'V1-minorant-lp.md').write_text('\n'.join(lines)+'\n')


def verify():
    """Verify the published rationals, panel scores, exact adversaries and entry points."""
    import importlib.util
    from dual import rational_rows
    from model import Program
    front=json.loads((HERE/'frontier.json').read_text()); bank=json.loads((HERE/'certificates.json').read_text())
    data=Data(LO,HI,'real'); assert data.ns==bank['Ns'] and len(data.ns)>=200
    for row in front:
        classes,a,b,u,t=cfg(row); p=Program((classes,a,b,u,t),data); r=bank['records'][row[7]['id']]
        for name in ('nominal','robust'):
            pairs={tuple(k):Q(v) for k,v in r[name]}; x=[pairs.get(atom,Q(0)) for atom in p.at]
            assert all(c>=0 for c,bd in zip(x,p.bounds) if bd[0]==0)
            if any(x):
                live=[(j,c) for j,c in enumerate(x) if c]
                assert all(sum(c*cell[j] for j,c in live)<=cell[-1] for cell in p.rational)
            gain,cost,rr=p.scores(x)
            actual=min(gain) if name=='nominal' else max(0.,min(rr))
            assert abs(actual-row[5 if name=='nominal' else 6])<1e-8
        assert row[6]<=r['radius_upper']+1e-7
    for w in json.loads((HERE/'dual-witnesses.json').read_text()).values():
        n=w['N']; ms=[m for m,x in w['composite_weights']]; weights=[Q(x) for m,x in w['composite_weights']]
        assert min(weights)>=0 and all(lib._S['isp'][n-m] and not lib._S['isp'][m] for m in ms)
        peak=Q(0)
        for key,v,target in rational_rows(n,w['classes'],*w['tenths'],w['u'],w['t'],ms):
            error=abs(sum(weights[j]*c for j,c in v.items())-target)
            if key[0]=='I' or not target: assert error==0
            else: peak=max(peak,error/abs(target))
        assert peak==Q(w['delta'])
    modspec=importlib.util.spec_from_file_location('external_v1_frontier',HERE/'pred.py')
    mod=importlib.util.module_from_spec(modspec); modspec.loader.exec_module(mod)
    leaves=[json.loads(line) for line in (HERE/'leaves.jsonl').read_text().splitlines()]
    names={n['id'] for n in leaves}; assert len(names)==len(leaves)
    for i,world in enumerate(WORLDS):
        for node in leaves:
            assert set(node['parents'])<=names|{'GEN'} and len(node['worlds'])==len(WORLDS)
            path,name=node['pred'].split(':'); assert path=='x/rev/gen/V1/pred.py'
            rows,v,margin=getattr(mod,name)(LO,HI,world)
            assert rows==data.n and (v==0)==bool(node['worlds'][i]) and math.isfinite(margin)
    print('verified',len(front),'LP rows,',len(leaves),'nodes,',len(WORLDS),'worlds, rational transports',flush=True)
