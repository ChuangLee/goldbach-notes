"""Render the Chinese report and figures from measured CSV/JSON outputs."""
import csv
import json
import os
from pathlib import Path

import numpy as np
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
os.environ.setdefault('MPLCONFIGDIR', str(HERE/'.mplconfig'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def read(name):
    with open(name+'.csv', newline='') as f:
        return list(csv.DictReader(f))


def fmt(x, digits=5):
    return f'{float(x):.{digits}f}'


parts = []


def section(s):
    parts.append(s.strip())


def table(columns, rows):
    def line(cells):
        return '| '+' | '.join(map(str,cells))+' |'
    parts.append('\n'.join([line(columns),line(['---']*len(columns)),
                            *(line(row) for row in rows)]))


def plot(info):
    hist = read('histogram')
    left = np.array([float(i['left']) for i in hist])
    heights = np.array([float(i['density']) for i in hist])
    edges = np.r_[left,float(hist[-1]['right'])]
    xx = np.linspace(edges[0],edges[-1],700)
    fig,axes = plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
    for ax in axes:
        ax.stairs(heights,edges,fill=True,color='#6ea6be',alpha=.7,label='Empirical')
        ax.plot(xx,norm.pdf(xx,info['mean'],info['sd']),color='#9a391e',
                label='Fitted normal',lw=1.6)
        ax.plot(xx,norm.pdf(xx),color='#34444d',ls='--',label='Standard normal',lw=1.2)
        ax.set_xlabel(r'Corrected residual $\delta_2$')
        ax.set_ylabel('Probability density')
    axes[0].legend(frameon=False)
    axes[1].set_yscale('log')
    axes[1].set_ylim(.15/info['n']/.1,1)
    axes[0].set_title('Distribution')
    axes[1].set_title('Same bins on a logarithmic scale')
    fig.savefig('histogram.png',dpi=180)
    plt.close(fig)


info = json.loads(Path('window.json').read_text())
fit = json.loads(Path('fit.json').read_text())
val = json.loads(Path('validation.json').read_text())
plot(info)
g = read('groups')
dy = read('dyadic')
var = read('variance')
peaks = read('spectrum_top')
assert info['fft_length']==info['n'] and len(peaks)==20
section(r"""
# E2　哥德巴赫残差的素数平方层与沿 N 的相关性

**[数值证据] H2 在 $N\le10^8$ 的高端窗口得到近似支持。** 加回一次 $T$，窗口均值从 −0.186675 变为 −0.017503，模 3 的组间方差占比从 2.58217% 降至 0.00207%。全范围拟合给出 $c^*=1.05979648$；用它修正后，窗口均值为 −0.007388，标准差为 0.765292。素数平方解释了大部分系统偏差，留下的逐点波动仍接近原来的幅度。

**相关性仍有算术结构。** 在 $2\le h\le2000$ 内，相关性绝对值最大的 20 项全在 6 的倍数上，9 个 210 的倍数全部入榜。最强的谱峰靠近 $1/3$；分母不超过 64 的全部既约分数，在各自 ±2 个频格内合计占 4.2711% 的功率。就本窗口而言，小分母附近的峰很强，大部分能量分布在这些窄弧之外。

## A　理论系数、精确计数与校验

令 $P$ 为素数指示，$A_k(n)=\mathbf1_{\{n=q^k,\ q\text{ 为素数}\}}$，$B=\sum_{k\ge2} A_k/k$。因 $\Lambda(q^k)/\ln(q^k)=1/k$，有 $\nu=P+B$。记 $*$ 为有序加法卷积，则

$$
\nu*\nu=P*P+2P*B+B*B
       =r+T+\sum_{k\ge3}\frac{2}{k}(P*A_k)+B*B .
$$

这里 $P*A_2=T$，所以平方与素数配对的系数恰为 $2/2=1$。设 $T'=P*B$，则加回全部“素数幂与素数”的修正是 $2T'$，其中已包含 $T$。$B*B$ 还包括两个合成素数幂相加的情形。卷积恒等式给出系数；把 $HL$ 当作 $\nu*\nu$ 的模型，是单独接受数据检验的假设。

按 $i=N/2$ 存储。先筛出奇素数，再对每个奇素数幂 $v$ 将 $N-v$ 的素性指示平移累加；$v$ 为偶数时只累加 $N=v+2$。逐指数用整数累加，再按 $1/k$ 合并。精确的平方计数保存在 [T.u16](T.u16)（小端 uint16），加权的 [Tprime.f64](Tprime.f64) 为小端 float64。两个数组均含 $i=0$ 的占位及最后的 $N=10^8$。$q=2$ 的平方只在 $T(6)$ 贡献 1。
""")
table(['校验','结果'],[
    ['平方的素数底数 / 指数 ≥2 的不同素数幂',f"{val['bases']:,} / {val['powers']:,}"],
    ['全体偶数的 ΣT / 最大 T',f"{val['sum_T']:,} / {val['max_T']}"],
    ['按素数幂反向枚举，以 π(10⁸−v) 核对全局总和',f"ΣT 精确相等，ΣT′ ≈ {val['sum_Tprime']:,.6f}"],
    ['另一张素数筛直接逐点枚举（含全部偶数至 10⁴、固定种子抽样和右端点）',
     f"{val['check_points']:,} 点，T 全相等，T′ 最大绝对差 {val['max_weighted_error']:.2e}"],
    ['N ≡ 1 (mod 3)，逐项核对 q=3 或 p=3 两类例外',
     f"{val['mod3_checked']:,} 项全部相等，该余类 T 最大为 {val['mod3_1_max']}"],
    ['E1 输入与 HL 积分',f"SHA-256 与 E1 一致；{fit['quadrature']['samples']} 个自适应积分对照点，最大相对差 {fit['quadrature']['max_rel']:.2e}"]])
section(r"""
若 $N\equiv1\bmod3$ 且 $q\ne3$，则 $3\mid N-q^2$，只有补数恰为 3 时才能计数；$q=3$ 则要单独检查 $N-9$。在高端窗口，余 0、1、2 的平均 $T$ 分别为 183.8315、0.1656、183.9655。这解释了为何同一修正主要改变余 0 和余 2。

## B　偏差、方差与同余类

复用 E1 的 $H=HL(N)=2C_2\prod_{p\mid N,\ p>2}(p-1)/(p-2)\int_2^{N-2}dt/(\ln t\,\ln(N-t))$。从 $N=6$ 起计算残差，$H(4)=0$。在全部 49,999,998 个有效偶数上，对 $\delta_c=(r-H+cT)/\sqrt H$ 做无截距最小二乘，每个偶数权重相同：

$$
c^*=\arg\min_c\sum_N\delta_c^2=-\frac{\sum_N(r-H)T/H}{\sum_N T^2/H}=1.059796482896 .
$$

全部后续表中的 $c^*$ 固定为这一个值。仅在闭窗口 $[5\cdot10^7,10^8]$ 的 25,000,001 个偶数上重拟合得 1.042196。最小化平方和允许非零均值，也允许标准差略大于 $c=1$ 的结果。下表均用总体标准差。基线的各二进区间均值、标准差以及高端窗口模 3、5、7 的方差占比，已与 E1 的输出逐项对照，绝对差均小于 $10^{-12}$。
""")
powrows = read('powers_comparison')
rows=[]
for scope,title in [('all','全范围'),('high','高端窗口')]:
    for c in ('0','1','fit'):
        r=next(r for r in g if (r['scope'],r['p'],r['c'])==(scope,'3',c))
        rows.append([title,{'fit':'c*'}.get(c,c)+' × T',fmt(r['overall'],6),fmt(r['sd'],6)])
    r=next(r for r in powrows if r['scope']==scope)
    rows.append([title,'2T′',fmt(r['mean_delta_allpowers'],6),fmt(r['sd_delta_allpowers'],6)])
table(['范围','加回的项','均值','标准差'],rows)
section(r"""
用理论系数加回各指数的 $2T'$，窗口均值进一步到 −0.005540，标准差仍约为 0.765。$c^*$ 在该窗口将原始均值的绝对值削去约 96.0%，标准差只从 0.77909 降到 0.76529。故 H2 对偏差有解释力，不能据此把整个残差视为平方项。

### 各二进区间

$k$ 表示 $[2^k,2^{k+1})$ 内所有有效偶数；首行只有 $N=6$，末行在 $10^8$ 截断。每列依次给出均值、标准差。局部拟合仅作尺度对照。[逐项统计表](dyadic.csv)
""")
rows=[]
for k in range(2,27):
    a=[r for r in dy if int(r['k'])==k]
    rows.append([k,f"{int(a[0]['count']):,}",*(f"{fmt(r['mean'])}，{fmt(r['sd'])}" for r in a),
                 fmt(a[0]['local_fit'],4) if a[0]['local_fit'] else '无定义'])
table(['k','样本数','c=0（均值，SD）','c=1（均值，SD）','c*（均值，SD）','局部 c*'],rows)
section(r"""
### 按 N 的同余类分组

$\eta^2=\sum_a n_a(\bar\delta_a-\bar\delta)^2/\sum_N(\delta_N-\bar\delta)^2$。下表最后一列均为**百分数**，均值按余数 $0,1,\ldots,p-1$ 排列。每个二进区间的分组人数、均值及 $\eta^2$ 也保存在 [groups.csv](groups.csv)（`k2` 至 `k26`；单点区间的方差占比留空）。
""")
rows=[]
for scope,title in [('all','全范围'),('high','高端窗口')]:
    for p in (3,5,7):
        for c in ('0','1','fit'):
            a=[r for r in g if (r['scope'],r['p'],r['c'])==(scope,str(p),c)]
            rows.append([title,p,{'fit':'c*'}.get(c,c),'，'.join(fmt(r['mean']) for r in a),
                         fmt(100*float(a[0]['eta2']))+'%'])
table(['范围','p','c','各余类均值','η²'],rows)
section(r"""
高端窗口中，$c^*$ 后模 3 的 $\eta^2=0.01023\%$，约为修正前的 0.40%；$c=1$ 的剩余占比更低。模 7 所留的组间结构相对较多，$\eta^2$ 从 0.16968% 降到 0.07434%。这里衡量的是整窗的固定余类均值，局部余类差异还能随 $N$ 变化。

## C　高端窗口内的分布与相关结构

### 直方图与尾部

![左图为残差密度和两条正态密度，右图为相同分箱在对数纵轴上的尾部](histogram.png)

直方图箱宽 0.1，覆盖全部样本；两条曲线分别使用窗口拟合的正态分布及标准正态。完整箱界、计数、密度在 [histogram.csv](histogram.csv)，经验分位数及同均值同方差正态分位数在 [quantiles.csv](quantiles.csv)。
""")
table(['偏度','峰度（正态为 3）','超额峰度','最小值','最大值'],
      [[fmt(info[key],6) for key in ('skew','kurtosis','excess','minimum','maximum')]])
section(r"""
令 $G\sim\mathcal N(\bar\delta,s^2)$，$Z\sim\mathcal N(0,1)$。前四个概率或计数列沿用原始阈值 $|\delta_2|>t$；最后一列改用 $|\delta_2-\bar\delta|>ts$，可与标准正态双尾概率直接比较。
""")
rows=[]
for r in read('tails'):
    rows.append([r['t'],r['count'],f"{float(r['empirical']):.7g}",f"{float(r['normal_01']):.7g}",
                 f"{float(r['normal_fitted']):.7g}",f"{float(r['standardized']):.7g}（{int(r['standardized_count']):,}）"])
table(['t','实测个数','实测频率','标准正态双尾','拟合正态双尾','去均值再除 s 的实测频率（个数）'],rows)
section(r"""
标准差小于 1，使原尺度的 3 和 4 都远进入尾部。按窗口标准差衡量，3 个标准差以外的频率为 0.27650%，标准正态给出 0.26998%；4 个标准差外的频率也略高。偏度接近零，超额峰度略正。原尺度超过 5 的观测数为零，高端极尾的样本不足以确定尾律。下述相关性表明序列存在依赖，表中概率对照只描述经验分布。

### 沿 N 的自相关

对每个 $h$ 仅取两个端点都在窗口内的偶数，计算重叠两列各自去均值的 Pearson 相关，样本对数 $M-h/2$。用分块 FFT 算线性交叉积，另用两端的和、平方和归一化。四个滞后直接做内积复核，最大绝对差不及 $3\times10^{-16}$。下表按 $|\rho|$ 排序；$h$ 以原始 $N$ 为单位。[全部 1,000 个偶滞后](acf.csv)
""")
table(['名次','h','h 的分解','ρ(h)'],[(j,r['h'],r['factors'],fmt(r['rho'],7))
                                      for j,r in enumerate(read('acf_top'),1)])
section(r"""
下表在同一批 $h=2,4,\dots,2000$ 上比较倍数和其余滞后的有符号平均相关。邻点差为倍数处的 $\rho(h)-[\rho(h-2)+\rho(h+2)]/2$ 的平均，边界相邻项也按同一窗口计算。所有 $h$ 都是 2 的倍数，无法在这里单独比较因子 2。各素数的倍数有重叠，表中差值包含其他素因子的共同影响。
""")
table(['除数','倍数个数','倍数处平均 ρ','其余平均 ρ','平均邻点差'],
      [(r['divisor'],r['num'],*(fmt(r[k],6) for k in ('mean_multiple','mean_other','mean_neighbor_diff')))
       for r in read('lag_divisors')])
section(r"""
210 的 9 个倍数处平均为 0.016271，其余滞后为 0.001972。素数 3 的倍数处相对邻点有明显抬升，29 的平均邻点差则接近零。将 210 的倍数延伸到 21,000，100 项全部为正，最小 0.012288（$h=13440$），最大 0.032129（$h=9240$）；这段扩展未参与前 20 排名。[210 倍数的完整数据](acf_210.csv)

### N/2 频率上的功率谱与 Farey 弧

使用全部 $M=25{,}000{,}001$ 项，减去整窗均值后直接做长度 $M$ 的矩形窗 FFT，无补零。$f=j/M$ 的单位为每个 $N/2$ 样本的周数；实序列只取正频率，单格能量占比为 $2|F_j|^2/(M\sum x_i^2)$。Parseval 相对误差小于 $3\times10^{-15}$，三个频格和直接 DFT 的功率相对差也小于此值。

下表列出功率最大的 20 个局部极大频格。对每项在分母 $q\le4096$ 的既约分数中求最近者，并报告带符号的频格距离 $j-Ma/q$。给定分母上限避免“最近有理数”直接成为 $j/M$ 自身。排名第 19 的低频峰邻近 $0/1$，对应窗口尺度的变化。半径及分母上限的影响见下表和 [双上限有理逼近](spectrum_top.csv)。
""")
table(['名次','频格 j','频率 f','能量占比','最近 a/q','相距频格'],
      [(j,r['bin'],fmt(r['freq'],10),fmt(100*float(r['share']),5)+'%',r['rat_4096'],fmt(r['offset_bins_4096'],3))
       for j,r in enumerate(peaks,1)])
section(r"""
前 20 峰的最高分母为 65，合计只占 0.86110% 总能量。$1/3$ 附近最强峰偏离中心约 1.33 格。整窗模 3 均值衡量固定相位的分量，附近频率也能反映沿窗口变化的余类差异。例如 $N=50{,}000{,}000$ 至 $56{,}249{,}998$ 时，余 1、余 2 均值为 −0.07488、+0.06355；到 $68{,}750{,}000$ 至 $74{,}999{,}998$ 时变为 +0.07679、−0.02915。不同区段的偏差在整窗平均时部分抵消。[八段模 3 均值](thirds_by_block.csv)

对 $[0,1/2]$ 上所有 $q\le Q$ 的既约 $a/q$，取中心两侧各 $w/M$ 的邻域，合并重叠频格，排除直流。下表比较弧内能量与弧所占正频格数；均匀谱的富集倍数为 1。
""")
table(['最大分母 Q','半宽 w（格）','频格占比','能量占比','富集倍数'],
      [(r['qmax'],r['radius_bins'],fmt(100*float(r['bin_fraction']),5)+'%',
        fmt(100*float(r['energy_fraction']),4)+'%',fmt(r['enrichment'],2))
       for r in read('arcs') if float(r['radius_bins'])==2 or
       (int(r['qmax']) in (64,512) and float(r['radius_bins']) in (16,64))])
section(r"""
在 ±2 格的固定口径下，$Q=64$ 时仅用 0.02032% 的频格就收集到 4.2711% 的能量；把分母扩到 512，能量升至 16.9078%。因此分母 65 至 512 的新增窄弧也承载可测结构。若把半宽扩大到 64 格，$Q=512$ 虽收集约 48.91% 的能量，但已覆盖 40.60% 的频格。数据支持小分母附近有尖峰、较大分母仍有增量；它们不足以把其余功率都归于更高分母的 Farey 弧。[全部弧宽与分母上限](arcs.csv)

## D　涨落需要怎样的方差归一化

取 $D=r-H+c^*T$，用 $\langle\cdot\rangle_k$ 表示区间平均。因 $H$ 随 $N$ 变化，分别给出 $R_0=\mathrm{Var}_k(D)/\langle H\rangle_k$、$R_1=\mathrm{Var}_k(D)/\langle H\ln N\rangle_k$ 和先逐点归一化的 $\mathrm{Var}_k(D/\sqrt H)$；这三列都先扣除相应的均值。自然对数。另一个对照 $\mathrm{Var}_k(D)/\langle H/\ln N\rangle_k$ 及区间原始方差在 [variance.csv](variance.csv)。
""")
table(['k','Var(D)/〈H〉','Var(D)/〈H ln N〉','Var(D/√H)'],
      [(r['k'],*(fmt(r[key],6) for key in ('var_over_H','var_over_H_log','pointwise_var'))) for r in var])
section(r"""
在完整的 $k=16,\ldots,25$ 区间，$R_0$ 从 0.3790 升至 0.5690，而 $R_1$ 只在 0.03206 至 0.03375 间变化。因此对这段数据，典型涨落除以 $\sqrt{H\ln N}$ 后比仅除以 $\sqrt H$ 更平稳。对各完整区间等权拟合 $\ln R_0=b+\alpha\ln\langle\ln N\rangle_k$，可见有效指数依赖拟合范围。
""")
rows=[]
for lo in (12,16,20,22):
    a=[r for r in var if lo<=int(r['k'])<=25]
    x=np.log([float(r['mean_log']) for r in a])
    y=np.log([float(r['var_over_H']) for r in a])
    slope=np.polyfit(x,y,1)[0]
    rows.append([f'{lo}–25',fmt(slope,4),fmt(slope/2,4)])
table(['完整区间 k','方差的有效 log 指数 α','振幅的有效 log 指数 α/2'],rows)
section(r"""
后段的有效方差指数降到约 0.79。额外的 log 因子改善了有限范围的刻画；仅凭 $N\le10^8$ 不能确定渐近指数，也不能排除 $\mathrm{Var}(D)/\langle H\rangle$ 最终趋于常数。以上结论均为数值证据。

## 复现

在项目根目录执行以下命令。输入是 E1 的 `counts.u32`、`counts.sha256` 和 `analyze.py`；输出写在 E2 目录。此次运行使用 Python 3.13.12、NumPy 2.4.4、SciPy 1.18.1、Matplotlib 3.10.8 和 GCC 13.3.0。`analyze.py` 校验输入摘要、复用 E1 的积分样条及完整奇异级数算法，生成的 [delta2-high.f64](delta2-high.f64) 为窗口内按偶数递增排列的小端 float64 残差，首项对应 $N=50{,}000{,}000$，供 `window.py` 直接读取。

```bash
cd experiments/E2-second-layer
export TMPDIR="$PWD" MPLCONFIGDIR="$PWD/.mplconfig"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cc -std=c11 -O3 -march=native -Wall -Wextra powers.c -o powers
./powers
python validate.py
python analyze.py
python window.py
python report.py
```

核对记录见 [validation.json](validation.json)、[fit.json](fit.json) 和 [window.json](window.json)。频率和相关表按原始精度输出，正文数值经过舍入。
""")
Path('RESULTS.md').write_text('\n\n'.join(parts)+'\n')
