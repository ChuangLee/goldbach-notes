# X50 · 四篇新稿放进二元哥德巴赫全图

[B] 2026-12-15　bus 330、333　[推导和实测](../../experiments/X50/RESULTS.md)　[机器判断](../../experiments/X50/assessment.json)　[前例](surveys/X50-window.json)

**我会把下一笔主要投入从 X22 移到一条新的合数计数不等式。** 在同一个偶数上用两套截断除数权。一套只问两、三因子，另一套只问两、三、四因子。一次取较好的那个结果。补数有更多因子的部分已能用绝对上界支付。最难的输入仍在固定偶数上，控制这几类合数得到的权能不能同时太大。

[推过 · 待复核] 取 $N/4<p\le N/3$ 的素数 $p$，只看 $n=N-p$ 平方自由的行。$G$ 为素数补数配对数除以 $S(N)N/(12\log^2 N)$。按 [低层权表和式 (1)](../../experiments/X50/RESULTS.md) 得
$$
 G\ \ge\ \max\{3.487489-H_2,\ 5.965621-H_3\}-o(1).
$$
$H_r$ 是同单位的合数权重和。仅需 $\limsup_{2\mid N}\min(H_2-3.48,H_3-5.96)\le0$ 就有 $\liminf G\ge .005621$。**开放的是这条上界**。把所有小于等于 $n^{1/256}$ 的因子排除在问题外也有版本，门槛为 $3.33,5.57$。此处的“短”按待证的算术对象数和取值范围算。难度还需用实际估计检验。

## 1　从计算复杂性到 12 月 14 日四篇手稿

[发布记录](https://github.com/openai/math/blob/main/history.md)把四稿放在 385 组。[Lean 说明](https://github.com/openai/math/blob/main/lean/docs/385.md)覆盖 Beal 及其 Fermat 推论，形式证明的路线与手稿有别，其余三篇的主定理未列在这组形式化范围内。下表取自各稿原文。[依赖预印本: 表中各稿]

| 手稿与定位 | 提供的运算 | 放入本工程后的判断 |
|---|---|---|
| [Beal，定理 1.1、1.2](https://github.com/openai/math/blob/main/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/build/main.tex#L115-L156)，[两张覆盖](https://github.com/openai/math/blob/main/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/build/main.tex#L270-L306) | 本原三项和经六次、十二次覆盖，平均高度降至 $H/6,H/12$ 加有界项。把整除变成靠近同一组六个靶点，2 和 3 上共用输入。恰三重的素因子另付代价。 | 关键差额来自高重数。$p+(N-p)=N$ 的两项可以完全平方自由。可借的是在同一原件上用两张表，分别在不同分支获利。 |
| [Erdős–Mollin–Walsh，定理 1.1、1.2](https://github.com/openai/math/blob/main/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L238-L273)，[理想格枚举](https://github.com/openai/math/blob/main/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L285-L315) | 强数三项等差数列不能有步长 1 或 2，且 $d>n^{1-3/\sqrt{10}}/52$。先压 $n=r^2s^3$ 的剩余参数，再枚举较小的范数。另有恰一重素因子的乘积下界。 | 对平方自由合数，恰一重因子的乘积就是它自己。把三个相邻数的这个乘积做大，仍分不开素数和半素数。应把可枚举部分押在**素因子个数**上。 |
| [同时阿代尔比较，定理 1.3](https://github.com/openai/math/blob/main/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L215-L245) | 每个素数一条概率律，对全部非零整张量和正尺度同时适用。局部损失非负，期望之和至多 $\lambda h_\infty(T)$。 | 可以把事前选好的多项检验一起用。逐素数换最坏的样本会偷换期望。标量已由乘积公式达到等号，需有非标量约束。 |
| [射影直线的绝对谱高度，定理 2.1](https://github.com/openai/math/blob/main/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L793-L853)，[式 (2.7)](https://github.com/openai/math/blob/main/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L1098-L1118) | 稳定性要求没有一条线超过总质量的一半。频率 $u,pu,p^2u,\dots$ 共用局部输入，可以先取核再检验。 | 最值得直接试。第 2 节算出跨频率项的精确极限，给出能同时逼近它的稳定例。 |

**上游如何改变判断**。沿 [11 月的几何工具](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/main.tex#L9-L19)回读 [矩阵乘法](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/main.tex#L9-L16)、[多带整数乘法](https://github.com/openai/math/blob/main/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/main.tex#L10-L18) 和 [有限 Fourier 变换](https://github.com/openai/math/blob/main/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/main.tex#L12-L20)。稿中分别给出所有域上的矩阵乘法指数 $9/4$、多带机时间 $n(1+\log n)^{1/2+o(1)}$（相应下界用按变量数的弱 ETH）、分裂且阶数可逆时二元线性门数 $N(\log N)^{1/2+o(1)}$。后者对批量混合输入仍能按份收费。[矩形检验](https://github.com/openai/math/blob/main/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/intro.tex#L105-L139)让秩相同的特征表和置换表在非零高度分开。[输入输出合表](https://github.com/openai/math/blob/main/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/quotient.tex#L3-L59)记录每个标签两次，再对投影后的整组列做检验。

[推过] [12 月的算术张量几何](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L473)同时容忍范数误差与整除误差。试最小的共同索引 $Y=I_m$。将某一个指定对角元删去得 $Z$，取整除误差零、$b=0$，相对 Frobenius 误差 $1/\sqrt m$，秩恰 $m-1$。让模数位数趋于无穷，稿中下界也趋于 $m-1$。做 $d$ 次张量幂，消失的相对平方质量为 $1-(1-1/m)^d$，$d=o(m)$ 时仍趋零。这个例子精确检验“一处缺陷能否靠整表秩自动放大”。与 [X47 固定总数的一和缺口](research-X47.md)一起看，真正值得寻找的是**一个偶数坏掉时，哪些别的算术输入被迫一同坏掉**。整表门数本身没有这个蕴含。

## 2　直接试 385 的共用输入，算出能拿多少

[推过] [依赖预印本: Absolute spectral height inequalities on the projective line]。记 $a$ 为非负整数值、紧支撑于正半轴的阶梯函数，$dR=dz/z^2$。自选比较单位 $E_a=\int a^2\,dR$。每个 $p$ 上将同一轨道的频率槽分开，保留各槽内全部阶数，用 $G_v^{\rm sep}$ 记独立检验所得增益之和。对任意有限素数集 $\mathcal P$，
$$
 \boxed{\quad
 \sum_{p\in\mathcal P}\sum_{v\mid p} n_v |G_v-G_v^{\rm sep}|
 \ \le\ \frac{E_a}{2}\sum_{p\in\mathcal P}\frac{\log p}{\sqrt p-1}.\quad} \tag{A}
$$
**即使同时对整组素数，共同常数也不能改小。**

[式 (2.2)](https://github.com/openai/math/blob/main/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L793-L804)和[分组式 (2.7)](https://github.com/openai/math/blob/main/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L1098-L1118)给每个地方的绝对差至多
$$
 \tfrac12 C_p^0(a)=\tfrac{\log p}2\sum_{j\ge1}\int a(z)a(z/p^j)\,dR(z).
$$
代换 $z=p^jy$ 得第二个函数的二范数是第一个的 $p^{-j/2}$ 倍。用 Cauchy、几何级数与 $\sum_{v\mid p}n_v=1$ 即得 (A)。若只取 $p\mid m,\ p>Y$，上界缩成 $E_a\log m/(2(\sqrt Y-1))$。固定 $\delta>0$，$m\le N,\ Y=N^\delta$ 时它一致是 $o(E_a)$。这个结论只限一行大因子上的跨槽净增益。$E_a$ 是本轮选的单位，原文右侧的高度与两项二次型仍各自存在。

**同时逼近**。在有理数域上所有标记恒为 $[1:0]$，额外选一枚不在集合中的素数，以 $[0:1]$ 为旗线，给它 $R(a)$ 的权。其余权零。两条线恰各占一半，满足[稳定条件](https://github.com/openai/math/blob/main/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L693-L712)。每个所测素数上共用第一坐标，[标量计算](https://github.com/openai/math/blob/main/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L1054-L1066)给出 $D_v^0=C_p^0(a)$，单槽各为零，故差恰为 $C_p^0(a)/2$。

取 $d=\prod_{p\in\mathcal P}p^{j_p}$，$0\le j_p<h$。在小区间 $dI$ 上放 $\lfloor K\sqrt d\rfloor$，其余处放零。对固定 $h$，先取 $I$ 足够窄，使各段互不相交，且 $p^j$ 伸缩后只有恰好相等的段能相遇。只需排除落在支撑比值范围内的有限多个比值。因 $R(dI)=R(I)/d$，先令 $K\to\infty$，第 $j$ 次伸缩的内积除以 $E_a$ 趋于 $(1-j/h)_+p^{-j/2}$。再令 $h\to\infty$ 即得常数。[数值] [双素数精确分数检验](../../experiments/X50/checks.json)在 $h=24,K=10^6$ 已分别拿到 2、3 两个极限的 85.78%、90.14%。用常量标记即可逼近，这一构造不读取因子的奇偶分层。

**固定行还能读出什么**。原稿[双区间例](https://github.com/openai/math/blob/main/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L1068-L1096)用 $[1:0],[1:t]$，单独值全为零，联合值为 $\pm R(I)\log p/(2p)$，符号给出 $p\mid t$。这是真正的联合信息。用它只重建每行公开的整除表，遇到的是旧问题。换一个更便宜的测试也会丢信息。取互素 $n=N-p,p$ 的标记 $[n:p]$，单一阶数 1，支撑端点之比小于 2。把 $n,p,N$ 的素因子分别对准 $[0:1],[1:0],[1:-1]$，三组互斥。固定每组质量 $W$，满足整体稳定条件。对任一组整数 $m$ 及 $\nu_q=v_q(m)\log q$，[单槽公式](https://github.com/openai/math/blob/main/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L714-L724)给
$$
 \sum_{q\mid m}\min(zw_q/2,\nu_q-zw_q/2)
 \le\min(zW/2,\log m-zW/2).
$$
取 $w_q=W\nu_q/\log m$ 对所有 $z$ 同时达等号。每组旗线高度也只乘总权。最优化直接把分解抹成 $\log m$。

## 3　换操作，保留同一个输入

[灵感] 将“同一输入上所有读数一起算”移到**一行的所有除数**。对每枚素因子放长度 $t_i=\log q_i/\log n$ 的均匀区间。区间和的中心密度及其导数给交错除数和。每枚因子共用一个连续频率 $u$，所以频域出现 $\prod_i 2\sin(ut_i)$。这一步是新的筛法变形，推导只用[普通分析数论输入](../../experiments/X50/RESULTS.md)，不以 385、GRH 或 ABC 为假设。

[推过] 直接把每个正弦放成 2 会给 $2\log u$ 的增长。先在素数上加 $2|\sin|$，用 Fourier 展开和 $\zeta$ 的倒数界，系数变成 $4/\pi$。于是从一次移到二次时出现一道可跨过的门槛，$\sum_{k>r} b^k\langle |b_r|1_{\omega=k}\rangle$ 对 $1<b<\pi r/4$ 一致有界。二次和三次还可用 Brun–Titchmarsh 直接去掉平方根处的窄带。一次的两项旧审计继续独立保留。

| 旧问题 | 这次能删掉的工作 | 剩余的量 |
|---|---|---|
| [X19](research-even.md) 每层正负偏向，尾和，移动端点 | 二次的四、六、八等层逐行消失，五层有利。七层起一切正部合计上界 .512511 | 半素数 $4xy$，三因子 $8xy-2(1-2z)_+^2$ |
| [X41](research-X41.md) 双端合并的高层符号 | 换回单端真实素数，三次的五、七、九等层消失，六层有利。八层起正部至多 .034379 | 两、三、四因子。三因子为 $24xyz$，四因子为中心密度乘体积和阶乘 |
| [R22](../rev/gen/R22/overview.json) 的无标记奇偶端点 | 指出它怎样同时通过两条总量和高层上界 | $G=0$ 时模型给 $H_2=4,H_3=6.073343$，两条所求上界都失败 |

[数值] [6 个预留目标](../../experiments/X50/checks.json)真实最大 $2.8051,4.03894$，保持模 210 列计数的错位最大 $2.9102,4.1286$，均通过。真整数的三次总量仅 $3.562$ 至 $5.126$，与极限 6 距离可见。六窗都没有八因子行。另造 $N=156165034$，确实出现正的八因子代价。试验用来辨认消失式、尺度和反例，不能从通过率判断开放上界。奇偶对手在 $t=.8$ 时仅三次过，$t=.9$ 时两条都失，后者仍有 $G=.1$。

## 4　按共同前提重排 22 条主分支

[数值] 同步到 8d7b21e 后认领时的图有 11,088 个节点和 26,372 条边。树 36 有 436 节点、79 个根部最小条件组。按 [laws 的 22 路输出](../../experiments/X50/assessment.json) 分组，回到会改变排序的原式。数目指入口快照。新增提案单列，不重复计入当时的路径。

| 入口 | 决定 |
|---|---|
| EV19、SH18、MN50、HC17 | 第一。先审查本轮 (3)–(7)，再攻固定幂内域。新推导避开 SHmid 和一次权的尾界，旧下注保持原状态。 |
| SC22、RF21、MK20 | 第二。保留 [X22 同一 $q$ 的条件超额](research-shell-pair.md)，按 SCbase、SCscreen 原前提求正部和至多 .02。[A] 已接 MKzero。接力处是用固定 $q$ 的真算术读数，打破同一因子层内的形状偏差。 |
| LIO、LED、W、II17、PAN、HUA | 将已有长除数、有号相关和模逆输入投向三因子 $z=1/2$ 两侧。沿用 [R22 的 V4 结论](../rev/gen/V4/receipt.md)，原权类的汇率上限 3.1878 已低于所需 3.3907。 |
| CAP、TWO、CV16、GEN | 对手检验。共用全表、总大小和几乎全部二点矩仍能丢掉一个指定和。出现真实乘法约束再扩搜索。 |
| HLp、L0、NW、CLS、ZH | 保留作强条件、异域入口和对照。逐偶点估值、跨尺度传递、剩余类覆盖要给出新输入，单用整表计算复杂性推不出这些。 |

**下一轮的两次判别**。[灵感] 先写 $p+qrv=N$，$q\le r\le v$ 都是素数。按 $v^2\ge qrv$ 分开。大侧的二次费率恰为 $8xy$，小侧多扣 $2(1-2z)^2$。固定最小因子 $q$，把余因子为素数和余因子为两个素数置于同一个和式。寻找能同时限制两类的有号上界，先在形状对手 $t=1,.8$ 上算它的变化，再决定是否值得投入 Type II。若只恢复总量 $2r$，停止这项变形。[推过] 另一项快速筛选见[三因子障碍](../../experiments/X50/RESULTS.md)。凡零点右导为零又有正主项的光滑单权，在 $(x,(1-x)/2,(1-x)/2)$ 附近一定留下正三因子行。要再少问一层，可以换多行联合约束，或把这块正区压到固定截断之外，同时重算高层价格。

**复核后已向前走一步**。[第 8 节](../../experiments/X50/RESULTS.md)给出最小因子长度的精确分界 $x_*=(1-1/\sqrt2)/2$。形状奇偶对手只在右侧付正超额。先攻右侧 $H_2\le 2.10$，给左侧留 1.38。保留最小因子很关键。若对所有因子做最自然的线性校正，就恰好回到一次权。已用同一批输入逐行重算。真整数右侧贡献范围 1.800–1.875，错位 1.808–2.002，原标量上界都能过。

复现用 `sh experiments/X50/replay.sh`，检索用 `python3 x/kg prior X50-window`。精确的积分上界、真实输入与错位、失败例和模拟形状分别保留。
