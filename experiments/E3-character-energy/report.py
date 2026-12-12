"""Render RESULTS.md from the completed CSVs and draw the paired concentration curves."""
import csv
import math
import os
import tempfile

from scipy.optimize import brentq

from energy import CW, CYCLIC, MANY, ROOT


def read(name):
    with (ROOT/f'{name}.csv').open() as f:
        return [{k: (v if k in ('weight','parity','sample') else
                      int(v) if k in ('N','k','d','phi','count','lag','zeros','T','even_count','odd_count')
                      else float(v)) for k,v in row.items()} for row in csv.DictReader(f)]


def select(rows, **kwargs):
    return [r for r in rows if all(r[k]==v for k,v in kwargs.items())]


def one(rows, **kwargs):
    row, = select(rows, **kwargs)
    return row


def pct(x):
    return f'{100*x:.5g}'


def short(x):
    return f'{x:.5g}'


def model_cutoffs(r):
    # For U~Exp(mean a), V~Exp(mean b), the two tails of U-V have
    # masses a/(a+b)*exp(-t/a) and b/(a+b)*exp(-t/b).
    a, b = 1+r, 1-r
    def terms(t):
        plus = a/(a+b)*math.exp(-t/a)
        minus = b/(a+b)*math.exp(-t/b)
        return plus+minus, (plus*(t+a)-minus*(t+b))/(a-b)
    return [terms(brentq(lambda t: terms(t)[1]-q, 0, 100))[0] for q in (.5,.9)]


def draw(curves):
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        os.environ['MPLCONFIGDIR'] = temp
        import matplotlib
        matplotlib.use('Agg')
        from matplotlib import pyplot as plt
        from matplotlib.ticker import PercentFormatter
        matplotlib.rcParams['svg.hashsalt'] = 'E3'
        fig, axes = plt.subplots(1,2,figsize=(10,3.8),sharey=True,layout='constrained')
        for ax, metric, title in zip(axes, ['net_share','abs_share'],
                                     ['Share of net parity gap','Share of absolute differences']):
            for weight, color in [('sharp','#035c8d'),('bump','#a13f16')]:
                for sample, style in [('data','-'),('null','--')]:
                    rows = select(curves, N=CYCLIC[-1],weight=weight,sample=sample)
                    ax.plot([r['fraction'] for r in rows],[r[metric] for r in rows],style,
                            color=color,marker='.',ms=4,label=f'{weight}, {sample}')
            ax.set(xscale='log',xlabel='Fraction of pairs (largest |difference| first)',title=title)
            ax.yaxis.set_major_formatter(PercentFormatter(1))
            ax.grid(True,alpha=.22)
        axes[1].legend(frameon=False,fontsize=9)
        fig.savefig(ROOT/'lorenz.svg',metadata={'Date':None})
        plt.close(fig)


S, F, C, P, L, R, Z = map(read, ['summary','distribution','conductors','pairs','lorenz',
                                  'correlation','zero_check'])
draw(L)
W = {'sharp':'锐','bump':'滑'}
PARITY = {'even':'偶','odd':'奇'}
chunks = []
def paragraph(s):
    chunks.append(s.strip())


def table(headers, rows):
    lines = ['| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']
    lines.extend('| '+' | '.join(map(str,row))+' |' for row in rows)
    chunks.append('\n'.join(lines))


paragraph('# E3　素数特征能量的奇偶分裂')
paragraph('''**[数值证据] 主特征贡献了显著的净差额，去掉它以后仍能看到奇偶偏差。** 在最大的 $2p$ 样本 $N=10\\,007\\,902$，锐截断下，含主特征的一对就占净差额的 **50.49%**，光滑权下占 **37.49%**。剩下的差额分布在许多正负相抵的配对中。达到全体净差额的 90%，两权各要取按绝对贡献排序的前 **23.21%** 和 **25.74%** 的配对。''')
paragraph('''在 $N=210\\times47\\,501$，锐截断下导子 $d\\le 1000$ 贡献 **34.47%**，光滑权下贡献 **25.62%**，几乎全部来自 $d=1$。其余净差额主要出现在含大素因子 47,501 的导子组。把奇异级数中 $p\\mid N$ 的增益归给小导子非主特征，在这组数据上缺乏支持。这里的贡献均针对给定 $N$ 的能量分解；改变 $N$ 同时改变了群、权值和导子，无法据此把某个欧拉因子唯一分配给某些特征。''')

paragraph('## 1　总体量与数值自检')
paragraph('''采用题给闭区间、自然对数、有序和 $n+m=N$，$\\Lambda(p^j)=\\log p$ 包括所有素数幂。下表的“锐 / 滑”分别指指示函数与题给 bump。$\\mathfrak S(N)=2C_2\\prod_{q\\mid N,\\,q>2}(q-1)/(q-2)$，沿用 E1 的 $C_2=0.66016181584686957393$；$c_w=\\int w^2$ 分别为 $1/3$ 和 '''+f'{CW["bump"]:.12g}。奇/偶是两族总能量之比。')
paragraph('''共 17 个模数、34 组权。前 7 个模数取 $2p$，接着 6 个取 $210p$，末 4 个依次为 $2^{14},2^{24},2^{10}\\cdot3\\cdot211,2^{11}\\cdot3\\cdot1579$。样本按模数族和规模选取，未按 $G$ 或能量筛选。''')
table(['N','权','φ(N)','D','G','G/D','𝔖(N)','G/(c_w 𝔖)','奇/偶'],[
    [r['N'],W[r['weight']],r['phi'],*[short(r[k]) for k in ('D','G','G_over_D','singular','HL_ratio','odd_over_even')]] for r in S])
paragraph('''[本工程已证，见 P2] 两个族的目标总能量为 $\\varphi(N)(D+G)/2$ 和 $\\varphi(N)(D-G)/2$。逐行用 FFT 的平方和与原整数窗口上独立计算的 $D,G$ 对照，以各自右侧为分母。'''+f'最大相对误差为偶族 **{max(r["err_even"] for r in S):.2e}**、奇族 **{max(r["err_odd"] for r in S):.2e}**。两列逐次误差保存在 [summary.csv](summary.csv)。')
paragraph('''两组规模相近的大模数展示了奇异级数的作用。锐截断下，$N=10\\,007\\,902$ 的 $G/D=0.08569$，$N=9\\,975\\,210$ 的 $G/D=0.27463$；此时 $G/(c_w\\mathfrak S)$ 分别为 0.9993 和 1.0007。这里的 $G$ 含素数幂，只检验给定窗口的加权相关。''')

paragraph('## 2　差额按导子分到哪里')
paragraph('''定义 $S_d=\\sum_{\\mathrm{cond}(\\chi)=d}\\chi(-1)|A_\\chi|^2$。下表以 $\\varphi(N)G$ 为分母，列出不同界限内的**累计净百分比**；负贡献也按原符号相加。主特征单独列出，便于看出小导子非主特征的增量。表中所有占比均以百分数表示。''')
rows=[]
for r in S:
    if r['N'] in CYCLIC: continue
    ds=select(C,N=r['N'],weight=r['weight'])
    vals=[sum(s['net_share'] for s in ds if s['d']<=b)*100 for b in (1,100,1000,10000)]
    rows.append([r['N'],W[r['weight']],*[f'{v:.5f}' for v in vals]])
table(['N','权','d=1 (%)','d≤100 (%)','d≤1000 (%)','d≤10000 (%)'],rows)
paragraph('''以 $N=9\\,975\\,210$ 展开全部出现的导子。最大导子 $4\\,987\\,605=N/2$ 单组贡献锐权的 44.12%、滑权的 46.22%。导子 $47\\,501$ 本身给出微小负值，加入小素因子的若干大导子组给出正值。''')
rows=[]
for a in select(C,N=MANY[-1],weight='sharp'):
    b=one(C,N=MANY[-1],weight='bump',d=a['d'])
    rows.append([a['d'],a['even_count'],a['odd_count'],f'{100*a["net_share"]:.7f}',f'{100*b["net_share"]:.7f}'])
table(['d','偶数目','奇数目','锐净占比 (%)','滑净占比 (%)'],rows)
paragraph('''[conductors.csv](conductors.csv) 逐 $N,w,d$ 保存两族的数目、原始能量、$S_d$ 与 $S_d/(\\varphi G)$。未出现的约数贡献为零。对 $N=2p$，主特征导子为 1，其他特征全部由导子 $p$ 的本原特征诱导；按模 $2p$ 的严格定义它们都是非本原的。''')

paragraph(r'''导子分组还有一项独立核对。对每个 $d\mid N$，直接在整数侧按模 $d$ 分桶，记 $B_r=\sum_{n\equiv r\pmod d}a(n)$。由模 $d$ 全体特征正交性，$\sum_{f\mid d}S_f=\varphi(d)\sum_{r\bmod d}B_rB_{-r}$。两种算法在全部模数、权和约数上相比较，以 $\varphi(N)G$ 统一归一化的最大绝对偏差为 '''+f'{max(r["conductor_check"] for r in S):.2e}。')

paragraph('## 3　相邻偶奇配对与独立指数基线')
paragraph('''每个 $2p$ 固定模 $p$ 的最小正原根 $g$，$\\chi_k(g)=e^{2\\pi i k/(p-1)}$。取 $\\delta_j=x_{2j}-x_{2j+1}$，每个特征恰入一对。每对的平均差由恒等式固定为 $2G/D$。按 $|\\delta_j|$ 降序，以原符号累加，记录**首次达到**总净差额 50%、90% 时所用的配对比例。另算以 $\\sum|\\delta_j|$ 为分母的绝对贡献集中度。取前若干对时，覆盖特征的比例等于覆盖配对的比例。净曲线可以回落。''')
paragraph('''每个 $(N,w)$ 的零假设使用同样多的偶奇配对，分别从均值 $1+G/D$ 与 $1-G/D$ 的指数分布独立抽样。下表每格为“实测 / 零假设”，单位为百分比。模拟每格一次，固定种子；模拟的净比例使用该次抽样的实际净差额。''')
rows=[]
for r in select(P,sample='data'):
    t=one(P,N=r['N'],weight=r['weight'],sample='null')
    rows.append([r['N'],W[r['weight']],*[f'{pct(r[k])} / {pct(t[k])}' for k in ('net50','net90','abs50','abs90')]])
table(['N','权','净50 所用 (%)','净90 所用 (%)','绝对50 所用 (%)','绝对90 所用 (%)'],rows)
paragraph('''下图取最大的 $2p$。横坐标用对数刻度，以便看到最左端的一对。折线连接已保存的排序前缀；上表的门槛按全部配对求得。[曲线采样点](lorenz.csv)''')
paragraph('![最大 2p 样本上两种权的净差额、绝对差额及独立指数对照](lorenz.svg)')
paragraph('''同一模数的逐对差额如下。“去首对”剔除 $(k=0,1)$；相应对照改用余下两族各自的实测均值。这项补充比较考察剔除主特征后的分布形状。''')
rows=[]
for r in select(P,N=CYCLIC[-1]):
    rows.append([W[r['weight']],{'data':'全体','null':'独立指数','bulk':'去首对','bulk_null':'去首对均值的独立指数'}[r['sample']],
                 *[short(r[k]) for k in ('mean','sd','q10','q50','q90')],pct(r['positive']),pct(r['net50']),pct(r['net90'])])
table(['权','样本','均值','标准差','P10','中位数','P90','正差 (%)','净50 所用 (%)','净90 所用 (%)'],rows)
cut_sh,cut_bu=[model_cutoffs(one(S,N=CYCLIC[-1],weight=w)['G_over_D']) for w in W]
paragraph(f'零假设也有无需抽样的总体基准。在阈值 $t$ 处，正负两尾的概率分别为 $P_+=a e^{{-t/a}}/(a+b)$、$P_-=b e^{{-t/b}}/(a+b)$，其中 $a,b=1\\pm G/D$。净占比为 $[P_+(t+a)-P_-(t+b)]/(a-b)$，取到这部分差额需覆盖的比例为 $P_++P_-$。最大 $2p$ 的总体净 50 / 90 门槛，锐权为 {pct(cut_sh[0])}% / {pct(cut_sh[1])}%，滑权为 {pct(cut_bu[0])}% / {pct(cut_bu[1])}%。')
paragraph('''锐权全体有 52.36% 的配对为正，滑权有 52.79%；第 10 与第 90 百分位分居零两侧，量级均为 1。锐权首对虽然给出一半净差额，却只给出约 8.37% 的绝对差额。这解释了为何按两种分母会得到很不同的集中度。去首对后，要收集剩余净差额的 90%，锐权、滑权分别需要 35.27%、33.93% 的配对，与按剩余两族均值抽样的 33.76%、33.66% 接近。配对结果取决于原根和相邻指标的约定。[全部配对统计](pairs.csv)''')

paragraph('## 4　复振幅的自相关')
paragraph('''计算循环相关 $R(\\ell)=\\sum_k A_{k+\\ell}\\overline{A_k}/(\\varphi D)$，下标模 $p-1$。$R(0)=1$，且本窗口 $a(1)=0$ 使 $A$ 在指标上的均值为零。另以 $\\sum_n a(n)^2e^{2\\pi i\\ell\\log_g(n)/(p-1)}/D$ 核对每个结果。''')
rows=[]
for n in CYCLIC:
    row=[n]
    for w in W:
        rr=select(R,N=n,weight=w)
        row.extend([short(one(rr,lag=1)['magnitude']),short(max(t['magnitude'] for t in rr))])
    rows.append(row)
table(['N','锐 abs R(1)','锐所测最大值','滑 abs R(1)','滑所测最大值'],rows)
paragraph('''最大 $2p$ 下，相邻线性相关的模为 0.000621、0.001259，分别对应锐权、滑权。表中最大值取自 $\\ell=1,2,3,4,8,16,32,64$。小的复线性相关与配对分布的差异可以并存。实权还强制 $A_{-k}=\\overline{A_k}$，共轭特征的能量完全相同。[各滞后的实部、虚部与模](correlation.csv)''')

paragraph('## 5　按奇偶分族的能量分布和极值')
paragraph('''$x=|A|^2/D$，族均值应为 $1\\pm G/D$。列出总体方差（除以族大小）、线性插值分位数、最大值、相对原始 $\\mathrm{Exp}(1)$ 的双侧经验 KS 距离。末两列用自然对数 $\\log\\varphi(N)$ 缩放最大值，最后一列先剔除主特征。奇族的两列自然相同。''')
paragraph('''在 $N=10\\,007\\,902$，锐权偶族的 KS 距离仅 0.00677，中位数为 0.706；最大值却达 $14\\,033\\log\\varphi$，方差达 18,730。主特征对非负权同相求和，能量最大；剔除后，锐权两族最大值都约为 $0.77\\log\\varphi$，滑权约为 $0.90$–$0.93\\log\\varphi$。因此普通特征的极值在这个样本上与对数尺度相容，全体偶特征的极值远超独立指数模型。每族大小实际为 $\\varphi/2$，共轭配对还会减少独立抽样的有效数目；这些比值没有检验极值的极限分布。''')
table(['N','权','族','均值','方差','P10','P50','P90','P99','最大','KS','最大/logφ','去主后/logφ'],[
    [r['N'],W[r['weight']],PARITY[r['parity']],*[short(r[k]) for k in ('mean','var','q10','q50','q90','q99','maximum','KS','max_over_logphi','max_excl_principal_over_logphi')]] for r in F])
paragraph('全精度统计及族大小见 [distribution.csv](distribution.csv)。')

paragraph('## 6　光滑权的有限零点和')
paragraph('''取 $p=10\\,009$，$N=20\\,018$，$g=11$，选奇特征 $k=1,17$ 与偶特征 $k=2$。用 PARI/GP 的本原模 $p$ 特征、22 位十进制工作精度及双侧区间做临界线搜索。复特征分别处理正、负纵坐标。使用 $W(\\gamma)=\\int w(u)u^{-1/2+i\\gamma}du$，下表“原式”指 $B_T=-\\sum_{|\\gamma|\\le T}N^{i\\gamma}W(\\gamma)$，误差为复差的模。''')
paragraph('''校正值为 $B_T+T_{\\rm triv}-E_2$。设 $b=k\\bmod 2$，平凡零点 $-b-2j$ 合计 $T_{\\rm triv}=-N^{-1/2}\\int (w(u)/u)(Nu)^{-b}/(1-(Nu)^{-2})\\,du$。本原模 $p$ 的和还含 $2$ 的幂，在本窗口只有 $8192$；$E_2$ 是该项的本原特征加权值。三个特征均非主特征，不涉及极点项。''')
rows=[]
for r in Z:
    rows.append([r['k'],r['T'],r['zeros'],f'{r["A_real"]:.6f}{r["A_imag"]:+.6f}i',
                 short(r['raw_error']),pct(r['raw_relative']),short(r['corrected_error']),pct(r['corrected_relative'])])
table(['k','T','零点数','FFT 得 A','原式绝对误差','原式相对 (%)','校正绝对误差','校正相对 (%)'],rows)
paragraph('在 $T=360$，三个特征的原式相对误差为 0.192%–1.313%；计入两项修正后，范围降为 0.000830%–0.00903%。高度 180 的独立搜索（网格参数 16）和高度 360 的搜索（网格参数 24）在重叠区对每个特征都找到相同的 663 个纵坐标，双精度差小于 $10^{-12}$。')
paragraph(f'256 和 384 点 Gauss–Legendre 求积所得截断和的最大差为 {max(r["quadrature_diff"] for r in Z):.2e}。截断高度、搜索网格和有限精度都会影响核对；GP 的临界线搜索可能漏掉零点，表中没有尾项或零点完备性的认证。[带符号纵坐标](zeros.csv) · [截断和与各校正项](zero_check.csv)')
paragraph('## 7　算法与复现')
paragraph('''对 $2p$ 枚举原根幂以建立离散对数表，一次长度 $p-1$ 的正号、无归一化 FFT 得全部 $A_k$。一般模数按互素素数幂做 CRT；奇素数幂取循环群原根，$2^e$（$e\\ge3$）取 $(-1)^s5^j$，长度为 $2$ 和 $2^{e-2}$ 的两维。$U(2)$ 无需 FFT，$U(4)$ 取生成元 3。每个有权剩余类只放入一个群坐标。''')
paragraph('''奇素数幂 $q^e$ 上非零指标 $k$ 的局部导子为 $q^{e-v_q(k)}$，零指标为 1，奇偶取 $k\\bmod2$。在 $2^e$ 的分解中，$5$ 的指标 $j\\ne0$ 时导子为 $2^{e-v_2(j)}$；$j=0$ 时按符号指标取 1 或 4。局部导子相乘，局部奇偶相加模 2。小模数上用显式特征矩阵检验复 FFT、$\\chi(-1)$ 与各降模映射核上的平凡性；每个正式模数再检验导子整除 $d$ 的特征总数恰为 $\\varphi(d)$，各组差额之和回到 $\\varphi G$。''')
paragraph('''从仓库根目录执行以下命令。本次使用 Python 3.13.12、NumPy 2.4.4、SciPy 1.18.1、Matplotlib 3.10.8 和 PARI/GP 2.15.4。运行时无需下载数据。''')
paragraph('''```bash
cd experiments/E3-character-energy
export OPENBLAS_NUM_THREADS=1
python -B energy.py
gp -fq -s 256M zeros.gp > zeros.csv
python -B zeros_check.py
python -B report.py
```''')
paragraph('''[FFT 与导子统计](energy.py) · [GP 零点搜索](zeros.gp) · [Mellin 求积与修正](zeros_check.py) · [表格与曲线生成](report.py)。以上判断限于列出的模数、窗口、原根与配对；数值证据不能证明逐模数的哥德巴赫估计或零点对相关命题。''')
(ROOT/'RESULTS.md').write_text('\n\n'.join(chunks)+'\n')
