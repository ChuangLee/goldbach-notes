# X59　末端的长进程与大素数标记

[B]　[推过]　记号见 [ITERATE](ITERATE.md)。输入 $F=f-\mu$，$H$ 是至多 360 个 $G_{B,v}$ 的乘积，参数取自固定有限组。只要求
$$
 M=m_0 N,\qquad  NL^{9.5}\le Y\le NL^{10.5},\qquad L=\log N ,
$$
$m_0$ 为任一固定正整数。这里使用 Dirichlet GRH 的推论，对非主特征 $\chi\bmod q$，$q\le M$，任意 $N^\delta/2\le P\le C Y$ 和 $P'\in[P,2P]$，
$$
 \left|\sum_{P<p\le P'}\chi(p)\right|\ll_\delta \sqrt P\,L^2 .         \tag{T1}
$$
经典带 $\Lambda$ 的显式公式、去素数幂和分部求和即可。$\delta>0$ 任意固定。本稿允许非本原特征，删去导子外整除模数的素数最多 $O(L)$ 个。[依赖预印本及形式化工作](https://github.com/leanprover-community/riemann-hypothesis) 在此只通过 (T1) 使用。其余输入为单端素因子分布、特征正交、Halász 均值定理和初等估计。

**命题。** 任取固定 $C,A>0$，置 $z(n)=F(n)H(n)1_{0<n\le CY}$，则
$$
     \frac1Y\int_{\|M\theta\|\le A M/Y}
                     |\widehat z(\theta)|^2\,d\theta=o(1).            \tag{T2}
$$

## 1　化成各余类的平方和

$a$ 遍及模 $M$ 的全部剩余类，设
$$
 S_a(U)=\sum_{n\equiv a\bmod M} U(n)V(n/Y),\qquad
 \mathcal E(U)=\frac M{Y^2}\sum_{a\bmod M}|S_a(U)|^2,
$$
其中 $V$ 是支撑在固定紧子集 $[c,C']\subset(0,\infty)$ 的光滑函数。对离散 Fourier 变换用 Parseval，并在每段写 $\theta=b/M+\xi/Y$，只要证 $\mathcal E(FH)=o(1)$ 即可，$V$ 可吸收 $e^{2\pi i \xi t}$。$\xi$ 在任意固定紧区间，支配收敛足够。去掉光滑截断，先在两端留长度 $\epsilon$ 的带，误差由全圆 Parseval 控制其归一化二范数为 $O(\sqrt\epsilon)$。反复用到
$$
     \mathcal E(U)\ll_V Y^{-1}\sum_{n\le C'Y}|U(n)|^2,                \tag{T3}
$$
这由各类最多 $C'Y/M+1$ 项给出。以 $d=(n,M)$ 分组。因
$$
 \frac1Y\sum_{n\le C'Y}\log(n,M)
   \le C'\sum_{p\mid M}\frac{\log p}{p-1}\ll\log L
$$
（按 $p\le L^2$ 与其余分开），可删 $d>e^{\sqrt L}$，对有界输入代价 $o(1)$。

设 $q=M/d$，每组的类写成 $d a'$，$a'$ 取模 $q$ 的单位。特征正交把该组的平方和写成
$$
 \frac1{\varphi(q)}\sum_{\chi\bmod q}
      \left|\sum_{u\ge1}\chi(u)U(du)V(du/Y)\right|^2.                 \tag{T4}
$$
主特征对应同一组内的平均向量，记作投影 $\Pi$。其余记作 $1-\Pi$。这里的范数均带式 (T3) 左侧的归一化。下文先控制非主特征，再处理 $\Pi$。

## 2　非主特征只须标记一个素数

先删 $H$ 各素数中整除 $M$ 的那些。它们全大于 $L^{83}$，倒数和 $O(L^{-82})$。由 (T3) 可忽略，仍记 $H$。于是 $H(du)=H(u)$ 对 $d\mid M$。令 $0<\delta<r_0/2$ 固定。对 $n\asymp Y$ 插入
$$
 W_\delta(n)=\sum_{p\mid n,\ p>N^\delta}\frac{\log p}{L}.
$$
$0\le W_\delta\le1+o(1)$，在该区间 $Y^{-1}\sum|1-W_\delta|^2\ll\delta+o(1)$。因为忽略小素数损失的平均至多 $O(\delta)$，重复素数幂的平均额外对数为 $O(1)$，且 $\log n/L=1+o(1)$。由 (T3)，用 $W_\delta fH$ 替代 $fH$ 损失的范数 $O(\sqrt\delta)+o(1)$。删除的大 $d$ 仍可忽略。

固定 $d\le e^{\sqrt L}$，有 $W_\delta(du)=W_\delta(u)$。在 (T4) 中剥出一个被标记的 $p$，写 $u=pv$。完整求和为
$$
 f(d)\!\!\sum_{p>N^\delta}\frac{\log p}{L} f(p)\chi(p)
               \sum_{v\ge1} \chi(v) f(v)H(v)V(dpv/Y).                \tag{T5}
$$
这里 $H(pv)=H(v)$，因 $e^{4B}\ll N^\delta$。$f(p)$ 在每个固定素数格中为常数。按 $p\asymp P$ 与格切开，$v\ll Y/(dP)<q$，后一个不等式对于固定 $\delta$ 和充分大 $N$ 成立。Mellin 反演分离 $V$，可显式限制 $v\le C'Y/(dP)$。对非主特征，素数和以 (T1) 及分部求和得 $\ll_\delta(1+|t|)\sqrt P L^2$，$t$ 为 Mellin 变量。$v$ 侧的特征均方由正交至多 $C'Y/(dP)$，因长度小于模数。Minkowski 及 Mellin 变换的快速衰减后，每盒的归一化特征二范数 $\ll_{\delta,V}\sqrt{Y/d}\,L^2$。共 $O(L)$ 盒，故非主特征部分的 (T4) 至多
$$
                     O_{\delta,V}\big((Y/d)L^6\big).
$$
乘 $M/Y^2$ 再求和，利用 $\sum_{d\mid M}1/d\le 1+\log M$，总代价 $O_{\delta,V}(L^7M/Y)=o(1)$。令 $\delta$ 下降至零得
$$
                   \|(1-\Pi)S(fH)\|=o(1).                           \tag{T6}
$$

## 3　辅助素数权单独的方差

当 $\mu\ne0$ 还要控制 $S(H)$。写 $H(n)=\prod_{p\mid n}c_p$，$0\le c_p\le1$，只在
$L^{83}<p\le\exp(4L^{.09})$ 且 $p\nmid M$ 的有限范围可能不为 1。定义
$$
           \gamma=\prod_p(1+(c_p-1)/p).
$$
在 $n$ 与 $n+hM$ 同属固定长度 $O(Y)$ 的范围内，$0<|h|\ll Y/M$，单端期望为 $\gamma+o(1)$，双端为 $\gamma^2+o(1)$，允许光滑权和截断，指按 $Y$ 归一后乘相应积分。这些小量对 $h$ 一致。事实上 $|h|<L^{83}$，任何参与的 $p$ 都有 $p\nmid hM$。模 $p$ 的两类互斥，联合局部因子为 $1+2(c_p-1)/p$，乘积与 $\gamma^2$ 相差 $O(\sum_{p>L^{83}}p^{-2})$。独立模模型的转移用 [MARTINGALE](MARTINGALE.md) 的两轮 CRT，单轮两类就够。短的边界段可先按 $Y$ 计，长度小于 $N^{1/2}$ 时直接舍去。

因此
$$
  \mathcal E(H-\gamma)
    =\frac M{Y^2}\sum_h\sum_n(H(n)-\gamma)(H(n+hM)-\gamma)
                V(n/Y)\overline{V((n+hM)/Y)}=o(1).
$$
$h=0$ 的贡献 $\ll M/Y$，非零项各为 $o(Y)$。恒等输入 1 的各类和为 $(Y/M)\int V+O_V(1)$ 一致，故
$$
                  \|(1-\Pi)S(H)\|=o(1).                            \tag{T7}
$$
此处不能直接把所有人造权的均值换成 1。

## 4　主特征

对 $d\mid M$，$d\le e^{\sqrt L}$，设 $x=Y/d$。所需的统一估计为
$$
  \sum_{(u,q)=1}F(du)H(u)V(u/x)=o\big(x\varphi(q)/q\big).              \tag{T8}
$$
这使 (T4) 的主特征部分在按 $M/Y^2$ 加权后为 $o(\varphi(q)/M)$，总和 $o(1)$。全程保留 $\sum_{q\mid M}\varphi(q)=M$。

**情形 $e=0$。** $f(du)=f_0(u)$，$d$ 无格内素因子。先对 $u$ 固定一组互异的格内素数，乘积记作 $P$。删去整除 $M$ 的大素因子以及重复的大素因子，代价由 $\sum_{p\mid M,p>N^{r_0}}1/p+\sum_{p>N^{r_0}}1/p^2$ 控制，除以 $\varphi(q)/q$ 仍趋零。在 $(u,q)=1$ 下的格计数有统一有界的阶，按有限阶乘矩展开即可。对 $P\le N^{1-\eta}$，$0<\eta<1$ 固定，写 $u=Pw$，$x/P\ge N^{\eta/2}$。有
$$
 \sum_{(w,q)=1}H(w)V(Pw/x)
       =\frac xP\frac{\varphi(q)}q\big(\gamma\textstyle\int V+o(1)\big).
$$
为见此式，先对 $\prod(1-(1-c_p)1_{p\mid w})$ 作 Bonferroni 上下截断至相邻两阶 $\lfloor\sqrt L\rfloor,\lfloor\sqrt L\rfloor+1$。非负实权先证，或用绝对余项。每个选中的辅助素数积 $s$ 与 $q$ 互素，数 $(w,q)=1,s\mid w$ 的平滑倍数得主项与 $O_V(\tau(q))$ 误差，因 $H(Pw)=H(w)$。截断项数 $\le\exp(O(L^{.59}))$，$\tau(q)=N^{o(1)}$，故整数误差总计仍小。模型尾由 $(\sum_{p\le e^{4L^{.09}}}1/p)^j/j!$ 控制。上述公式一致成立。

对靠 1 的带 $P>N^{1-\eta}$，若直接去互素条件损失 $q/\varphi(q)$。改为用**边际的整段计数**。记 $K$ 为点数上界。只要某组 $P>N^{1-\eta}$，总对数中未入格的小素数所占长度至多 $\eta+o(1)$。取固定 $2\eta<r_0$，于是该整数必定不含 $(N^{2\eta},N^{r_0}]$ 中的任何素数。以下给出避免使用大模短筛的直接上界。可只取区间 $(N^{2\eta},N^{\sqrt\eta}]$，并设 $\sqrt\eta<r_0$。在 $(u,q)=1$ 的均匀样本中，计这个区间的素因子数。其一、二阶阶乘矩为 $a+o(1),a^2+o(1)$，$a=\log(1/(2\sqrt\eta))$，因为两个的总指数至多 $2\sqrt\eta<1$，数互素倍数误差为 $N^{2\sqrt\eta+o(1)}$。故无此段因子的比例至多 $1/a+o(1)$。所考查各阶矩和标签皆有固定上界，先取极限再令 $\eta\to0$，带区丢失趋零。此处取 $1\le u\le C'x$ 的均匀样本即可控制带权和。余下的各阶乘矩在 Mertens 求和后是相同的 $\gamma$ 乘标准 PD 矩与 $\int V$。因此 $f_0-\mu$ 的 (T8) 成立，允许 $\gamma$ 随 $N$ 变化。

**情形 $e=1$。** 此时 $F=f$，$\mu=0$。用 Halász 均值定理处理
$h(u)=1_{(u,q)=1}f(u)H(u)$，它乘法且模长至多 1。取 $|t|\le L^4$，距离在 $p\le N^{r_0}$ 处已有
$$
 \sum_{p\le N^{r_0}}\frac{1-\Re(h(p)p^{-it})}{p}
 \ \ge\ \log L-O(\log\log L).
$$
确实，$f(p)=-1$ 在此段。去掉 $p\mid q$ 损失 $\ll\log\log L$，由 $p\le L^2$ 的 Mertens 界及其余素数的个数给出。辅助乘积的损失至多
$\sum_{B,v}\sum_{p\le e^{4B}}(v\log p)/(2Bp)=O(1)$。
又 $\sum_{p\le N^{r_0}}\cos(t\log p)/p=\log|\zeta(1+1/L+it)|+O_{r_0}(1)$，由 Euler 积与素数倒数和；经典零点自由区的 $1/\zeta$ 在 $\Re s\ge1$ 上为 $O(\log(2+|\Im s|))$。于是 Halász 界给 $\sum_{u\le t_0 x} h(u)\ll x L^{-1}(\log L)^{O(1)}$，对 $t_0$ 在任一固定正紧区间一致。分部求和并用 $q/\varphi(q)\ll\log L$，再乘单位数 $f(d)$ 即得 (T8)。

合并 (T6)–(T8) 即得 (T2)。非主特征的代价只有一次标记产生的 $L^6$ 以及各公因子组的求和。将许多格分别作乘法分拆会使这一代价依赖格数。
