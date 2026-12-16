# 圆周上倒数分数两两相加的局部方差

[B] [证过] 条件定理、同一批随机素数符号的方差界。[灵感] 固定 Möbius 权的方差猜想。用 [LINES](LINES.md) §2 的真子列消元与 [RECIPROCAL](RECIPROCAL.md) 的 Poisson 算法。以下假设中没有加法中心、直线、真素数或某个指定的非零 Fourier 系数。

## 1　输入只看圆周上的点

取 $X$ 充分大，正实参数和平方自由整数 h 满足
$$
 X^{.49}\le M,R\le2X,\quad MR\ge X^{1.0258},\quad
 K=MR/X,\quad 1\le J\le X^2,\quad 1\le h\le X^{.001}.
$$
在 $[M,2M),[R,2R),[J,2J)$ 中各取任意子区间。枚举其中的整数三元组 $i=(m,r,k)$，只取 $(m,r)=1$。在 $\mathbb T=\mathbb R/\mathbb Z$ 上记录
$$
             \alpha_i=\frac{k\bar m}r\bmod1,\qquad w_i=\mu(hmr),
$$
$\bar m$ 为 m 模 r 之逆。允许同一点多次出现。记 $\|t\|$ 为到最近整数的距离，$\delta=1/(8X)$，
$$
 V=\int_{\mathbb T}\left|
   \sum_{i,j} w_iw_j\left(\frac{1_{\|\alpha_i+\alpha_j-t\|<\delta/2}}{\delta}-1\right)
                         \right|^2dt .                              \tag{1}
$$
用有序对，包括 $i=j$。等价地，若 $\xi=\alpha_i+\alpha_j-\alpha_k-\alpha_\ell$，则 (1) 为全部四元组以 $w_iw_jw_kw_\ell$ 加权的
$$
                    \frac1\delta \left(1-\frac{\|\xi\|}{\delta}\right)_+-1 .
$$
所以 (1) 可用有理算术和排序核对。这里的均值是这一批点的实际总权平方，不能换成猜测的零。

**方差假设。** 存在固定 $\sigma>0$，对上述参数和三个子区间一致有
$$
           V\ll X^{2-\sigma}(JMR)^2(1+J/K)^2.                       \tag{2}
$$

**条件定理。** (2) 推出 [LINES](LINES.md) (4) 的逐大偶数 Hardy–Littlewood 渐近式，兼得 [SLOPE](SLOPE.md) 的 $F(T)=0$ 到 $17/33$ 以内，以及全部严格短于半长的光滑非空扭曲核乘积的普通值。用同一批独立素数随机号替代 $\mu$ 时，(1) 的期望甚至满足
$$
         \mathbb E V\ll_\epsilon X^{1+\epsilon}(JMR)^2(1+J/K)^2.   \tag{3}
$$
随机模型中的最大子区间也可置于期望内。固定 $\mu$ 时还缺 (2) 这个算术输入。

## 2　从方差到所有中心的同一个上界

记 $e(z)=\exp(2\pi i z)$，$\operatorname{sinc}v=(\sin v)/v$，则 Parseval 精确给出
$$
 V=\sum_{n\in\mathbb Z\setminus\{0\}}\operatorname{sinc}^2(\pi n\delta)
          \left|\sum_i w_i e(n\alpha_i)\right|^4 .                  \tag{4}
$$
因 $|n|\le2X$ 时系数至少为 $8/\pi^2$，由 (2) 对每个 $0<|n|\le2X$ 都有
$$
       \left|\sum_i w_i e(n\alpha_i)\right|
             \ll X^{1/2-\sigma/4}(JMR)^{1/2}(1+J/K)^{1/2}.           \tag{5}
$$
半径 $\delta/2$ 的局部化同时给完整低频段的四次幂之和。此处用其中单个非负项即可。

## 3　去掉与中心有关的单位掩码

证明 [LINES](LINES.md) §2 的目标引理。只需取内窗为固定光滑函数 $W(x/N)$，最后按 [RECIPROCAL](RECIPROCAL.md) §3 的小窗上界恢复硬窗。对所有整数展开 $D b_1(x)D b_2(y)$，写
$$
          x=a m_0,\qquad y=b r_0,\qquad m_0\sim M_0,\quad r_0\sim R_0 .
$$
从头保留所有行，包括 $(xy,N)>1$ 的行。不作小素数筛，亦不按平方自由拆原始 x,y。只对两个 Möbius 除数取 $h=(m_0,r_0)$。于是 $h\mid N$，非零项上 h 平方自由，写
$$
  m_0=hm,\quad r_0=hr,\quad n=N/h,\quad (m,r)=1,\qquad
  \mu(m_0)\mu(r_0)=\mu(h)\mu(hmr).
$$
先删除 $h>Y=\exp((\log\log N)^3)$。因 $h\mid x$，这些行数至多 $N\sum_{h\mid N,h>Y}1/h\ll_A N(\log N)^{-A}$，见 LINES §3 取小素数集合为空，只留 $p\mid N$。每行绝对分解数 $\le\tau(x)\tau(y)$，故固定次除数矩和 Cauchy 足够。

两模盒若 $M_0R_0\le N^{1.026}$，按 LINES (6) 的严格余量及 [X75 GATE](../X75/GATE.md) §2 用 CRT 密度替换。为明确起见，可在所有 h 上直接用 GATE，再由同一调和尾从主项中删除 $h>Y$。对每个 h 主项绝对值至多 $O(N/h)$，因为余两模各有一个倍程的倒数和。剩余 $h\le Y$ 上，固定 m 后，r 长度至少 $N^{.49}$，求和 $\mu(r)/r$ 的单位条件只有 $(r,hm)=1$，乘固定光滑核仍由 LINES §3 的卷积任意省对数。故低盒总贡献为 $o(1)$，已按原式归一。

在其余盒写 $X=n,\ M=M_0/h,\ R=R_0/h$。由 $h=N^{o(1)}$ 及 LINES §4 的下界，M、R 都满足 §1 的参数条件。若其中一个大于 $2X$ 则整盒为空。此时 $am+br=n$，没有 $(mr,n)=1$ 或 $(a,b)=1$ 的条件，只用 $(m,r)=1$ 使 m 在模 r 下可逆。令
$$
 \gamma_{m,r}(s)=W(s)\,
     b_1\!\left(\frac{\log(hm)}{\log(Ns)}\right)
     b_2\!\left(\frac{\log(hr)}{\log(N(1-s))}\right) .
$$
原始 $a=1$ 或 $b=1$ 时一份核在 1 处精确为零。内窗保证 $a,b>0$。求 $a\equiv n\bar m\bmod r$ 上的加权和，Poisson 正好给
$$
         \frac n{mr}\sum_{k\in\mathbb Z}e(kn\bar m/r)
                    \widehat\gamma_{m,r}(kn/(mr)).                  \tag{6}
$$
零频同低盒主项处理。非零频在 $k\sim J$ 上的平滑系数，视为 $m/M,r/R,k/J$ 的函数，各变量至多一次的混合导数皆为 $O_A(K^{-1}(1+J/K)^{-A})$。这包括求 $s$ 方向导数时 $W$ 的固定常数。$J>X^2$ 时由位置总数和任意幂衰减直接吸收。其余频率用 (5) 作三次分部求和，正负频率相同，得单个 h 和单个盒的未归一上界
$$
 \ll X^{1/2-\sigma/4}\frac{\sqrt{MR}}K
       \sum_{J=2^j,\ j\ge0}\sqrt J(1+J/K)^{-3}
         \ll X^{1-\sigma/4}.
$$
所有 $h\mid N$ 及倍程盒的数量为 $N^{o(1)}$，故连同 $\log^2N/N$ 的归一化也趋零。这证明目标引理，结论照 LINES §2。
## 4　随机积性符号的检验

给每个素数 p 独立取一次均匀正负号，令 $\mathcal R(v)$ 为平方自由数上这些符号的乘积，其余为零。将 $w_i$ 换为 $\mathcal R(hmr)$。先固定三个子区间和 $1\le|n|\le X^{20}$。

对 $(m,r)$ 固定，内层 k 求和绝对值至多
$$
                    \min(2J,\|n\bar m/r\|^{-1})
$$
其中距离为零时以 $+\infty$ 解释倒数。若 $r\mid n$ 或 $m\mid n$，这样的对至多 $(M+R)X^{o(1)}$，对系数平方和的贡献至多
$$
        O(J^2(M+R)X^{o(1)})\ll JMR(1+J/K)X^{o(1)},
$$
末步用 $M+R\le4X$。余下对，若 $\|n\bar m/r\|\le t\le1/2$，则存在
$$
        0<|z|\le2Rt,\qquad r\mid mz-n,\qquad mz-n\ne0 .
$$
枚举 m 和非零 z，后取 $mz-n$ 的正除数，得对数 $\ll MRt X^{o(1)}$。按 $t=2^j/J$ 求和，所有对的系数平方和
$$
                   \ll JMR(1+J/K)X^{o(1)} .                         \tag{7}
$$
合并同一平方自由乘积 $hmr$ 的全部项，再用 Cauchy，只多出最大除数数目 $X^{o(1)}$。由 [LINES](LINES.md) (8) 的符号矩不等式，(4) 内每个非零频率对应的第四矩期望 $\ll (JMR)^2(1+J/K)^2 X^{o(1)}$。对三个区间取最大值时，可能的离散端点组合 $\ll X^{O(1)}$，用任意高的固定偶阶矩再取幂根只损 $O_\epsilon(X^\epsilon)$，详见 RECIPROCAL §4。由 $\sum_n\operatorname{sinc}^2(\pi n\delta)\ll X$ 得 (3)。其中 $|n|>X^{20}$ 的尾直接用
$$
            \sum_{n>X^{20}} \frac{X^2}{n^2}(JMR)^4
                      \ll X^{-18}(JMR)^4
$$
即可，因 $JMR\le4X^4$。

**缺口的等价写法。** 将 (1) 用四元组形式展开。所有
$$
                \prod_{\nu=1}^4 m_\nu r_\nu\quad\text{为平方数}
$$
的项的**有号总和**恰为 (3) 算到的期望，因每项平方自由性由四个 $\mu^2(hm_\nu r_\nu)$ 保留，$h^4$ 恒为平方。对固定 $\mu$，只要其余四元组的有号和有 (2) 的上界便可。此处允许一大批平方型和非平方型的乘法重叠，未假设不同分解独立。也可以直接对 (1) 的每个区间表计算实际权、随机号和全正平方自由权。

## 5　强度

在 $J\asymp K$，(2) 允许比 (3) 大 $X^{1-\sigma-\epsilon}$ 倍的方差。若用 (3) 的尺度作二次而非四次 Fourier 矩，(5) 相应位置上最差单系数的 $X^{1/2}$ 正好吃完 §3 的幂余量。若能分别保留频率号，则 (4) 允许先把落在整除极端的项另估。即使 $K\sim X$，这里也无需在 n 上删出例外集。

本稿用的外部定理只有 LINES §6 已记录的 Bettin–Chandee 定理及项目 GATE、DIRECT 所引用的估计。式 (2) 属新输入。GRH、经典单模平方根估计和 (3) 在本文都未被当成 (2) 的证明。
## 6　只要逐偶数结论时的直接证明

若只求 LINES (4)，可略去整个形状极限及折线换序。取一个固定光滑开关 $\chi$，在 $s\le.49990$ 为零，$s\ge.49995$ 为一，置
$$
       b(s)=(1-s)\chi(s),\qquad a(s)=1-s-b(s).
$$
在整个整数表上，$P_0(x)=\Lambda(x)/\log x=D a(x)+D b(x)$。用固定非负光滑内窗 W，配对按 $L^2/(NS(N))$ 归一，$L=\log N$。则
$$
     [P_0,D a]_W=[D a,P_0]_W=[D a,D a]_W
                           =\int W+o(1).                            \tag{8}
$$
第一和第二项只需严格短于半长的普通 Bombieri–Vinogradov。第三项两模乘积 $\le N^{.9999}$，逐对计数误差本身就够。为核对主项，把 x 和 y 的对数在 $L^{-C}$ 相对宽度子窗内冻结，C 可任意大，光滑性和固定除数矩支付误差。素数幂处以外若一个模 d 与 N 不互素，则素数端整除 N，此类行及素数幂一共 $O(N^{1/2+o(1)})$。冻结后的两个主项系数列为
$$
   \frac{\mu(d)1_{(d,N)=1}}{\varphi(d)},\qquad
   \frac{\mu(d)\mu(e)1_{(d,e)\mid N}}{[d,e]_{\rm lcm}} .
$$
其 Dirichlet 级数除去 $\zeta(1+s)^{-1}$ 以及双端另一个 $\zeta(1+t)^{-1}$ 后，剩余 Euler 乘积分别为
$$
   \prod_p\frac{1-1_{p\nmid N}p^{-s}/(p-1)}{1-p^{-1-s}},
   \qquad
   \prod_p\frac{1-p^{-1-s}-p^{-1-t}
              +1_{p\mid N}p^{-1-s-t}}{(1-p^{-1-s})(1-p^{-1-t})}.
$$
在零点二者都等于 $S(N)$。取 $\tau=1/(10\log L)$，在 $s=t=-\tau$ 上对剩余系数取绝对值后至多 $L^{O(1)}$，因为 $p\nmid N$ 的局部系数和为 $1+O(p^{-2+2\tau})$，$p\mid N$ 的为 $1+O(p^{-1+2\tau})$，在 $p=L^2$ 处分开即可。故卷积中任一额外因子超过 $N^{.1}$ 的尾任意省对数。其余在固定额外因子 $u\le N^{.1}$ 后，
$$
 \sum_j\frac{\mu(j)}j\,a\left(\frac{\log(uj)}{\log x}\right)
                   =\frac1{\log x}+O_A(L^{-A}).
$$
确实 $j\le N^{.2}$ 时 a 精确为 $1-s$，应用 $\sum\mu(j)/j=0$、$\sum\mu(j)\log j/j=-1$ 及经典素数定理的尾界，较长部分按有界变差求和。双端分别执行一次。乘回素数端的 $1/\log y$ 或第二份短核的 $1/\log y$，再按原归一化，得到 (8)。

由 (8)，
$$
             [P_0,P_0]_W=\int W+[D b,D b]_W+o(1).
$$
两侧 b 都支撑在 $[.4999,1]$ 且 $b(1)=0$，§3 全部适用。特别在低盒 $u+v\le1.026$ 且 $u,v\ge.4999-o(1)$ 时，$\max(u,v)\le.5261+o(1)$，故 LINES (6) 仍有严格余量。高盒只用 (5) 处理。删去素数幂后，按非负光滑窗在固定内窗的内外夹逼就得逐偶数结论。这条证明不需要单独处理粗数、平方自由整数、临界折线或 PAIRED 的极限。

## 7　有限核对

运行 `python3 -B circle.py --verify`。脚本和 [nonempty.py](nonempty.py) 放在同一目录，结果见 [circle.json](circle.json)。

* 以 $D$ 为所有分母 r 的最小公倍数，给 $D(\alpha_i+\alpha_j)$ 落点按整数合并。式 (1) 乘 D 即可全用整数，三角核的排序算法在小盒另用直接二重求和核对。随机期望用 $v_i=hm_ir_i$，按 $v_iv_j/(v_i,v_j)^2$ 归类，每类独立算方差再相加，恰为所有共用素数符号的期望。七个小盒的实际 Möbius 方差与精确随机期望之比落在 $.67146$ 至 $1.42255$，另保留所有非零权改为正号的对照。最后两盒的 $h=2,3$ 专测共同素因子，小 X 时超出 $h\le X^{.001}$ 的渐近取值范围。低频和只用于检查 (4) 的归一，不将有限盒比值作渐近证据。
* 另取 $N=120$ 和非对称帐篷窗 $W(s)=(1-|s-.43|/.26)_+$。计算原始同余和、提出 h 后的同余和及 (6) 的双向截断，两份同余和均为 $5.647435897\ldots$，Poisson 和为 $5.647435959\ldots$。取 $|k|\le32768$。若 $K_0=mr/n$，其余每对的绝对误差上界 $2K_0/(.26\pi^2\cdot32768)$ 来自帐篷的显式 Fourier 变换，27 个非空模数组合逐项核对，界之和小于 $.000985$。
