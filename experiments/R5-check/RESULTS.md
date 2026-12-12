# R5 独立复算

在工程根目录运行以下四条命令。Python 3 需要 NumPy、SciPy，所有输入均来自本机。程序逐项断言后在本目录写入同名 JSON。整数证书使用整数或有理数，数值积分及最小二乘使用浮点数。[审稿报告](../../codex-tasks/R5-report.md)

~~~sh
PYTHONDONTWRITEBYTECODE=1 python3 experiments/R5-check/identities.py
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 experiments/R5-check/energy.py
PYTHONDONTWRITEBYTECODE=1 python3 experiments/R5-check/certificates.py
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 experiments/R5-check/interpolation.py
~~~

## 闭式、有限域、网格与模数

从 $h(de)$ 的因子贡献正向算卷积，由 $D\log\Delta=E_2$ 递推 $\tau_\Delta$。权不超过 12 的零常数项拟模空间选 22 列，前 22 项有理消元满秩。独立得到报告中 $\sigma_1,\sigma_3,\sigma_5,7\sigma_7,-\tau_\Delta$ 的全部系数，再验正序号 1–512。$N=8$ 的 $840[q^N]F^2=272160$。[系数与秩](identities.json)

穷举首一多项式，用所有可能的首一乘积筛出可约式。对目标 $t^p-t,t^p-t+1$，$p=3$ 得 $3,0$，$p=5$ 得 $85,15$。以非匹配格的评价矩阵精确求秩，五个 D2 样例的最低次数依次为 $0,2,5,6$ 及无解。另有 762 项直接染色同余核验。[程序](identities.py)

在整数模 $998244353$ 上重做奇素数指示的 NTT，自卷积任何一项均小于模数，补上 $2+2$ 及无序化所需的对角。比较全部 499,999 个有序、无序计数，逐项相同。$g$ 的偶值和奇值各为 250,274 与 249,725。对每个 $2\le m\le64$，所有模 $m$ 的余类均出现，$g\equiv0\bmod m$ 覆盖全部 60 个偶 $N\bmod120$ 类。[原逐目标表](../T14-exact/targets.npz)

## 正能层与有理构造

独立用最小素因子递推 $\sigma$，$N\le4096$ 直接枚举端点，较大 $N$ 对每个 $k\le64$ 只列 $f(n)=k,\ n\le k^2$ 的合数及其补数。原档的 $64\times499999$ 个正层计数逐一相等，共 $16\,795\,672$ 个有序正层项。最小正层中位数为 8，最大 60 仅在 $N=854818$。在 $4,6,98,1000,20000,10^6$ 的两个有序窗分别以反射直接和验证精确卷积、一二阶矩。[程序](energy.py) · [原低层表](../T14-exact/lower-tail.npz)

百万目标扣除全部奇能量后，实际全窗偶层 $90918,999984,1333210$ 与奇数端点窗偶层 $10628,333334,599946$ 各给三个正有理重数。质量、一二阶矩用有理数精确匹配。$N=20000$ 时分别对 $f,h$ 混合无双零对合，两组权与真实相关精确相合。另对 $N<32$ 直接比较 $M_j,L_j$，及对全部 $N\le10^6$ 用 $f$ 的前缀和比较 $M_1,md$。失败目标分别为 $4,6$（两条平方根门槛）与 $6,8,10$（实际 $d$ 的门槛）。报告 §3.3 封闭了两个截点以外的情形。[层、分数权、耦合代价与例外表](energy.json)

## 有限证书及真假差异

| 目标、窗 | 独立检验 | 结果 |
|---|---|---|
| 98，奇数非对角全窗 | 排序单端正值，另算真实反射平方差的一半 | $z=23,\ D=11667<T_z=13491$，禁双零不可行。 |
| 98，奇数非对角中心 | 单端数素数及查双合边，核对 T7 证书分子 | $7-8+2=1$。真权保留 7 个素端点，T7 保留 6 个。 |
| 1000，奇数非对角中心半窗 | 预留 63 个正偶能级各一份。按最大剩余值降序枚举多重集，以两条矩不等式剪枝 | 额外 16 槽，半能量一次和 648、平方和 79124。零数 $0,1,2$ 均不可达，3 可达，实际为 9。 |
| $10^6$，奇数非对角全半窗 | 步长 12，1540 条换项 | $5402\to0$，三阶矩增加 $71606225380345344$。$H_{60}$ 从 5 变为 98。单端候选总数仅 6。 |
| $10^6$，奇数非对角中心半窗 | 步长 12，1433 条换项 | $1693\to0$，三阶矩增加 $25730232907332096$。$H_{1164}$ 从 2 变为 22。单端候选总数仅 7。 |

独立生成各初始直方图，读取归档的整数三元组 $(x,y,\text{倍数})$。每条核对被扣数量、预留要求、两矩、正支撑、模步长的剩余类总重数，复算交易 SHA-256。共 22 组参数，21 组消尽。百万两份步长 12 见证还逐项保留所有非 12 倍数的层。完整输出列有候选合数、其补数为素的子集、每个窗的真／假三阶矩，以及从单端加双合边独立推回的零数。[重放程序](certificates.py) · [重放结果](certificates.json) · [原交易档](../T14-exact/integer-trades.json.gz) · [原 T7 权表](../T7-duality/certificate-98-C8.json)

60、1164 是各自见证中最小的发生变化的正层。若只核这两个真值，可在本目录运行下列代码，输入仅为 $N$、窗与层号。

~~~sh
PYTHONDONTWRITEBYTECODE=1 python3 - <<'PY'
from certificates import proper_divisor_sums, positive_layer
n = 10**6
f = proper_divisor_sums(n)
for window, level in (("full", 60), ("central", 1164)):
    composite_ends, prime_complements_for = positive_layer(f, n, window, level)
    print(window, level, composite_ends, prime_complements_for)
PY
~~~

## T15 插值与恢复

在 $N=32$ 逐格解 CRT，与 $UJU^t$ 及双 Möbius 逆相符，共 961 格。独立用素数幂求 $R_\Lambda=39.6731565325134$。两轴取实部 $0.25,0.6$，用有限 Dirichlet 多项式。sinc 在 $T=2\pi j/\delta$ 作硬截断，$j=8,64$ 的误差各为 $1.0086580063,0.1258085058$。对角、相邻和远离的三个频差另以时间积分核验频率响应。在 $N=1000$ 又以所有频差计算 $H=8M$ 的 Gaussian 响应，并对 sinc 核单算 $T=16\pi/\delta,1024\pi/\delta$ 两档，两次 sinc 误差为 $47.28338455,0.74389859$。全频差 Gaussian 在本次浮点计算中差 $9.09\cdot10^{-13}$。[程序](interpolation.py) · [数据](interpolation.json)

有理数直接求逆所得 $\kappa_\infty(A)$ 在 $M=1,3,5,8$ 为 $1,117/2,226525/63,1527054880/567$，各与阶乘乘积式相等。用带列主元的 QR 重算原窗的一端最小二乘，$N=1000,10000$，$K=\lceil L^2\rceil=48,85$，所得 $E_K=0.7940655433,1.1889370926$，与充分门槛之比分别 $20.49,53.98$。这些浮点样例用于核对实现，次数下界与 $E_K\asymp_\phi L$ 的依据是报告中的根数论证。[原数值表](../T15-interp/RESULTS.md) · [R5 复算值](interpolation.json)
