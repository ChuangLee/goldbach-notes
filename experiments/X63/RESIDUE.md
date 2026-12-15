# X63　任意变化的一个剩余类，逐类相对误差

2026-12-16 [B]。状态 [推过]，数值核对见 [residue_test.py](residue_test.py)。沿用 [MIX](MIX.md)、[UNITS](UNITS.md)、[AUDIT](AUDIT.md) 的输入。JD 为 [OpenAI，The joint Dickman law for consecutive integers，84 页](https://github.com/openai/math/blob/main/preprints/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf)。使用位置和读数范围见 [sources.json](sources.json)。本稿保留 $P_0=B^{1000}$。

## 1　命题与选择

$N$ 趋于无穷，$L=\log N$，$t=\lfloor\sqrt{\log L}\rfloor$。任选
$$
             1\le r\le L^{.00002},\quad a\bmod r,\qquad M=t!rN .
$$
沿 MIX 取任意 $G(n)=A(R(n))\zeta_1^{\Omega(n)},\ F(y)=B_N(R(y))\zeta_2^{\Omega(y)}$，相位固定，标签模不超过 1。$R$ 删去 $L^{83}<p<\exp(5L^{.09}),\ p\nmid N$ 的完整素数幂。$P_M$ 用 MIX (1) 在 $1\le v\le N$ 上分 $(v,M)$ 的组计算。$y=N+\sigma n$，$\phi$ 是 MIX 允许的固定测试。当 $N\to\infty$，
$$
 \boxed{\quad
 \frac rN\sum_{n\equiv a\bmod r}\phi(n/N)
   \left[G(n)F(y)-1_{\zeta_1=\zeta_2=1}P_MG(n)P_MF(y)\right]=o(1).
 \quad}                                                            \tag{R1}
$$
误差对 $r,a$ 和两侧标签一致。$r$ 与 $N$ 可有公因子，$a$ 与 $N+\sigma a$ 可以是任意非单位类，包括零类。开区间由边缘光滑逼近得到。允许对任意一组剩余类再按各自的真实行数加权平均。若两端还要测试 $\Omega\bmod k$，有限 Fourier 展开后同样成立。

还可同时指定 $(n,N)=d$，其中 $X=N/d$，$\log X\ge L^{1/3}$。这时将 $n=du$ 代入；若 $(d,r)\nmid a$ 无解。否则缩成一条 $u\bmod r'$ 的类，$r'=r/(r,d)$。在下述证明中以 $r'$ 为模，以 $X$ 代替原中心，标签变成 $G_d(u),F_d(v)$。若这一类与 $(u,X)=1$ 不相容则仍无解。否则令 $\kappa_m=\varphi(m)/m$，真实样本的归一化分母为
$$
           \frac{X\kappa_X}{r'\kappa_{(r',X)}} .                      \tag{R2}
$$
对应公因子投影应取 $t!r' N$，等价于约化后取 $t!r'X$。在固定正长度区间上，用行数平均只差一个固定区间因子与 $o(1)$。这里的 $r'$ 已吸收共同公因子，不要在 (R2) 再用一次 $r$。

以下统一处理。原始基准记 $X$，为 $N$ 或 $N/d$，约化后的模仍记 $r$。用 $U\mid X$ 表示互素限制 $(u,U)=1$，取 $U=1$ 或 $X$。置
$$
   \kappa=\kappa_U,\qquad g=(r,U),\quad
   \rho=\frac{\kappa}{r\kappa_g},\quad M_0=t!rX .
$$
假设 $(a,g)=1$。则该类且与 $U$ 互素的自然密度为 $\rho$，在长度 $H$ 上的误差为 $O(\tau(U))$，由包含排除直接得出。取初始位移 $Q=\pm X$，符号 $\sigma$ 与光滑支撑使 $Q+\sigma n>0$。以下先写 $Q=X$。负向位移只需按 MIX §4 将位置反序。

## 2　首轮 Cauchy 必须留下商的类

调用 X59 的候选尺度与正权。$B=L^\alpha$ 取整，$.084<\alpha<.089$，$T=\lfloor B^{.32}\rfloor$，故 $r\le B^{.00025}$。所有系数均与 $Nr$ 互素。首轮样本密度为 $\rho$。UNITS §3 的 CRT 在这一条额外的类中仍有效，单份模清单的误差最多再乘 $r$。其余量远小于此损失。故若输入的归一绝对值固定不小，乘入某个候选正权后仍有与 $C_*$ 无关的正下界。

避免与输入类 $a$ 混淆，记 JD 的两个系数为 $A,B'$，第三系数为 $c$，商为 $m$，初始整数为 $Am$。在 Cauchy 之前将 $A\bmod r$ 固定在外层，写 $A\equiv s\bmod r$，$s$ 遍及单位。每个 $s$ 的外层保留 $m\equiv a/s\bmod r$ 和 $(m,U)=1$，对角和平方都保留这两项。误差及所有归一化先按 $X\kappa$ 作分母，在这套归一化下初始带权和至少为常数乘 $(r\kappa_g)^{-1}$。JD 第 34–35 页的 Cauchy 分母为
$$
                 \ll \frac{\kappa_r}{\kappa_g}\,\frac BT.
$$
因为共 $\varphi(r)$ 个 $s$，每个商样本在互素样本中的比例是 $1/(r\kappa_g)$。平均 $K(m)$ 的依据同 UNITS §4。故相对 JD (4.10) 的归一平方和，须乘
$$
                  \mathcal R=r^2\kappa_r\kappa_g                      \tag{R3}
$$
才得到固定正下界。对角乘此因子后的代价 $\ll r\kappa_r Q_B/T=o(1)$，因为一次和中每个 $A$ 只出现于自身的类，且 $Q_B\le B^{2(h_0+\tau\log2)+o(1)}$。可取 JD 允许的 $\tau\le10^{-4}$。这一步没有把 $am\equiv bm$ 擅自约掉 $m$，两同余系数的条件直接来自外层分类。

## 3　非对角的确切模条件

令 $A-B'=jc$，按 A4 写
$$
        n'=B'(Q+\sigma Am)/c=u+iQ,\qquad
        n'+jQ=A(Q+\sigma B'm)/c=u+kQ,\quad k=i+j .
$$
互素样本仍为 $(u,U)=1$。令
$$
         y_0=Q+\sigma a,\qquad e=(y_0,r),\qquad q=r/e .
$$
由于 $(a,g)=1$ 且 $U\mid Q$，有 $(e,U)=1$。两系数在同一类等价于 $r\mid j$。在这个前提下，保留的商类条件等价于
$$
   c n'\equiv B'y_0\bmod r
    \quad\Longleftrightarrow\quad
   e\mid n',\qquad B'\equiv v c\bmod q,\qquad
     v=\frac{n'}e\left(\frac{y_0}e\right)^{-1}\bmod q .              \tag{R4}
$$
模 1 条件视为空。令 $u$ 在 $[1,Q]$ 取值。$u\bmod r$ 在与 $g$ 互素的 $r\kappa_g$ 个类上等概率至 $O(r\tau(U)/(\kappa Q))$ 误差。给定 $i$ 和任一组粗糙系数，(R4) 正好选出其中一个类，因为 $B',c$ 是单位，且 $y_0$ 与 $g$ 互素。可以按 $u\bmod r$ 先分块再对每块用 UNITS 的 CRT，真实类频率换成理论频率的误差乘 $B^{10}\mathcal R$ 仍小。由此，(R4) 对**每个非负的候选质量上界**在平均 $u\bmod r$ 后准确产生因子 $1/(r\kappa_g)$。对实际标签不作这种平均。

## 4　平均质量、正则损失与小位移

写 $J(j)=|j|/\varphi(|j|)$。JD (3.7)、(3.8)、(3.11) 及由它们推出的 (5.3)、(5.9)、(8.1) 中的 $\Sigma(j)$ 都可以在这些地方换为 $C J(j)$。JD 第 23 页第 1–27 行的筛积在 $p\mid j$ 处，$p<P_0$，一维粗筛由两条禁类变成一条，二维粗筛由三条禁线变成两条不同的线。相对于两份或三份**单个形式的基准乘积**，分别有
$$
      \frac{1-1/p}{(1-1/p)^2}
       =\frac{(1-1/p)^2}{(1-1/p)^3}=\frac p{p-1}.
$$
其余普通素数只产生 $1+O(1/p^2)$，有界初始素数可合并入常数。正则截断的倾斜只在 $p>P_0$ 的素数上发生，见 JD 第 24 页第 40–56 行，所以 $p\mid j$ 处仍是原基准比。

在 $r\mid j$ 的条件下写 $j=r l$。有 $\kappa_r J(rl)\le J(l)$，$J(l)$ 的一、二阶普通平均有界。故 (R3) 乘 (R4) 和平均后，
$$
  \mathcal R\frac1{r\kappa_g}
      \sum_{1\le l\le T/r}\frac{J(rl)}T\ll1 .                      \tag{R5}
$$
小于 $\eta T$ 的位移代价 $O(\eta)+o(1)$，位置条带同理可用二阶均方控制。所有绝对总量、光滑替换、正则截断的平均代价仍与 X59 同阶，尤其截断代价为 $O(e^{-c_3 C_*})+o(1)$。应先对 (R4) 的外部余类求平均，再使用 (R5)。若直接把 $\mathcal R$ 乘在未经平均的截断误差上，会失去固定参数选取。

## 5　模条件进入 JD 的圆法

按 X59 的位置小矩形处理光滑权，每块只需固定光滑函数。先给定 $u\bmod r$，在矩阵中保留 $r\mid j$ 与 $e\mid u+iQ$，其余位置置零。首轮相位乘积为 $z=\zeta_1\zeta_2$。与 TWIST 相同，两个端点的公平拆分分别乘 $z^{\Omega(B')},\bar z^{\Omega(A)}$，$z=1$ 时不变。去正则后的 JD (8.2) 额外乘
$$
      1_{B'\equiv vc\bmod q}
               =\frac1q\sum_{\xi\bmod q}e\bigl(\xi(B'-vc)/q\bigr).
$$
这里以及下文数论相位 $e(t)=\exp(2\pi i t)$ 与整数 $e=(y_0,r)$ 按自变量区分。故 JD (8.3) 前的三个 Fourier 和参数可取
$$
                \alpha,\qquad -\alpha+\xi/q,\qquad -j\alpha-\xi v/q .
$$
先不乘 (R3)。前两个和的 Parseval 与上确界均不变。按第三个频率取弧，JD (8.5)–(8.6) 仍有效。小弧和被舍的大分母在全部二倍盒上合计每条边 $\ll B^{-.15+o(1)}/T$。保留的分母 $k_0\le B^{.4}$。给定 $\xi$，在第三频率每个约分分数上仍有 $j$ 个抬升；写 $\alpha=\alpha_0+\beta/(jX_{\rm box})$。$\alpha_0$ 与 $-\alpha_0+\xi/q$ 的分母均整除
$$
                      D=j q k_0\le B^{.721}<B .
$$
抬升在每个端点分别无重复地嵌入模 $D$ 的频率全集。故在 JD 第 61 页 (8.9) 先放大成对全部频率求平方和，照旧只损失 $D/\varphi(D)$。对 $\xi$ 是平均，未损失一个 $q$。置 $j>0$，其余取反向。细格误差和剩余类投影误差的上界分别为
$$
 \frac{C_\eta}j\sum_{k_0\le B^{.4}}
       \frac1{\varphi(k_0)}\frac D{\varphi(D)}
            \left(B\delta_B+B^{-1/200}\right)\ll_\eta
                        \frac{B^{-.005+o(1)}}T .                    \tag{R6}
$$
其中 $j\ge\eta T$，$\delta_B\asymp B^{-11/10}$。细格误差使用无相位正包络 $U_D^1 1$。若有相位，仍有
$$
         \|(1-P_{\rm av})U_D^z\|\ll B^{-1/40}
$$
对一切 $|z|=1$ 一致，因为 [POISSON §2](../X59/POISSON.md) 中抽出的大点的余类独立均匀，乘整个有相位的点数不改变这一事实。细格误差与 (R6) 即使先直接乘 $\mathcal R\le B^{.0005}$，仍有正幂节省。$\xi$ 所造成的偏移只在有限剩余类上，实频率积分仍为 JD (8.15) 的实积分。


## 6　精确的局部因子

记 $\mathfrak r(x)=\mu(\operatorname{den}x)/\varphi(\operatorname{den}x)$，$x\in\mathbb Q/\mathbb Z$。它是频率 $x$ 对任一被其分母整除的模的单位类平均。余类投影后的算术因子为
$$
   \frac1q\sum_{\xi\bmod q}
   \sum_{\substack{\alpha_0\in\mathbb Q/\mathbb Z\\
             \operatorname{den}(-j\alpha_0-\xi v/q)\le Q_0}}
     \mathfrak r(\alpha_0)\mathfrak r(-\alpha_0+\xi/q)
     \mathfrak r(-j\alpha_0-\xi v/q),
       \qquad Q_0=B^{.4}.                                           \tag{R7}
$$
设
$$
 S_p(j)=
 \begin{cases}
      p/(p-1),&p\mid j,\\
      1-1/(p-1)^2,&p\nmid j ,
 \end{cases}
 \qquad S(j)=\prod_p S_p(j).
$$
把第三个分母放到无穷后，$p\nmid q$ 处为 JD (8.12)–(8.13) 的 $S_p(j)$。具体地，非零项的 $\alpha_0$ 在该素数处的分母至多为 $p$，设其分量为 $u/p$。用 $r_p(0)=1,\ r_p(u)=-1/(p-1)$ 对 $u\ne0$，局部和就是 $\sum_u r_p(u)r_p(-u)r_p(-ju)$。

若 $p^k\Vert q$，则 $p\mid j$，前两因子非零保证 $\alpha_0,\xi/q$ 的局部分母均至多为 $p$。局部和等于
$$
   p^{-k}\sum_{u,w\bmod p} r_p(u)r_p(w-u)r_p(-wv)
    =\frac{p^{2-k}1_{p\nmid v}}{(p-1)^2}
    =S_p(j)\frac{1_{p\nmid v}}{\varphi(p^k)} .
$$
中间一步用独立均匀的三单位 $a',b',c'\bmod p$ 表示三个因子，双重正交给出 $a'=b',\ b'=vc'$。这里包含了任意高次素数幂及 $v$ 为非单位的情况。

绝对收敛的尾也一致。每个 $p^k\Vert q$ 的绝对局部和最多 $p^{2-k}$，乘积最多 $q$。$p\nmid q$ 且 $p\mid j$ 的绝对局部和乘积最多 $J(j)$，并且不进入第三个分母。其余素数在第三个分母中出现时贡献 $1/(p-1)^2$。因此尾至多
$$
          q J(j)\sum_{s>Q_0/q}\frac1{\varphi(s)^2}
                    \ll q J(j)(q/Q_0)^{1/2}.
$$
由 JD 第 63 页第 64–66 行与第 64 页第 1–8 行，盒子总的绝对实积分计入 $B/j$ 后为 $O_\eta(1/j)$。故即使先乘 $\mathcal R$ 再对全部 $j\asymp T$ 求和，尾仍为 $o(1)$。

于是 (R7) 的无穷版本为 $S(j)1_{(n'/e,q)=1}/\varphi(q)$。写 $j=r l$，令 $S_{\not r}(l)=\prod_{p\nmid r}S_p(l)$。含模掩码与 (R3) 的主系数恰为
$$
         \frac{r^2\kappa_g}{\varphi(q)}\,
                    1_{r\mid j}1_{(u+iQ,r)=e}\,S_{\not r}(l).
                                                                    \tag{R8}
$$
注意 $S(rl)=S_{\not r}(l)/\kappa_r$，而 $e\mid n'$ 与 $(n'/e,q)=1$ 合起来等价于 $(n',r)=e$。固定 $i$，在与 $g$ 互素的 $r\kappa_g$ 个 $u\bmod r$ 中，恰有 $\varphi(q)$ 个通过此掩码。这是因为 $(e,U)=1$ 且 $g\mid Q$。故 (R8) 乘 $1/T$ 后每行的绝对总和在平均 $u\bmod r$ 时一致有界，$S_{\not r}(l)\le J(l)$。

若 $z\ne1$，将实积分按 JD (8.15)–(8.16) 的支撑先估成
$O_\eta(\|U_1^z\|\|U_1^{\bar z}\|/T)=o_\eta(1/T)$。这由 $|B(x-y)|\ll1$ 的 Schur 上界和 [TWIST](../X59/TWIST.md) 的通道消失得出。只在算完 (R8) 后用这一步，避免向通道消失索取幂次速率。若 $z=1$，同样按 JD (8.15)–(8.17) 做有界有限特征逼近。其平均误差由 (R8) 控制，先固定 $\eta$ 再细化。主项为 (R8) 乘 $1/T$、固定位置权和固定有限个端点特征的乘积和。

## 7　抽样误差仍统一为小量

这里的 $u\bmod r$ 作为外部参数保留，所有类型的随机化都只针对 JD 的辅助素数。不能要求每个 $u\bmod r$ 的正则截断误差都小。记 (8.19) 的逐类上界为 $E_0(u)$，包括正则截断、小位移、实积分粗化等非幂次误差。由 §§3–6，其对 $u\bmod r$ 平均可以任意小，逐类粗界 $E_0(u)\ll r^2$。所有以下小量对这些外部参数一致。

* 两轮 CRT 仍为 UNITS §3，先对模 $r$ 定类。JD §5.3 端点与额外根的耦合失败乘入 $r^2$ 仍为 $o(1)$。实际每个候选只是多了一个确定掩码。额外根的独立波动用原 Bernstein 证明，在 (R3) 之前对每个候选的上界仍为 $B^{-.07}$。若希望在 (R3) 后看出误差，可直接保留正包络总质量 $A$，归一方式是总和除以位置数 $M_b\asymp T$。条件方差至多 $C B^{-.07} M_b A$，每个增量至多 $C B^{-.07}$。对所有符号取并界并积分得切范数误差 $\ll B^{-.035}\sqrt A+B^{-.07}$。这里 $A$ 的均值有界，乘 $r^2$ 后仍为 $o(1)$。
* 对 JD §9 取实部或虚部，三角位置也可分别处理。对称非负包络可用
$$
           H_{ik}\ll r^2\big(L_{ik}+C J(k-i)/T\big)
                    \quad(i\ne k),\qquad H_{ii}=0 ,
$$
其中 $L$ 取 JD 的无掩码正核，$C$ 可依赖有限逼近参数。必要时把两向正核相加。由 JD (5.3)、(6.1)，每行给定自身类型的期望总和 $O(r^2)$，无条件平方和 $\ll r^4 B^{-.21}\ll B^{-.209}$。这里平方和指 $\sum_k\mathbb E H_{ik}^2$。归一总质量的二阶矩为 $O(r^4)$。
* 取 $d_B=B^{.07}$。给定第 $i$ 个类型，其余独立，方差平均由上一项控制。任一度超 $d_B$ 的概率至多 $O(B^{.32-.209-.14})=O(B^{-.029})$，在固定子集的诱导图中、给定外部类型时仍成立。$M_b^{-1}\sum_{ik}H_{ik}^2>B^{-.20}$ 的概率 $O(B^{-.009})$。两坏事件的期望损失 $\ll r^2 B^{-.0045}=o(1)$。
* 在好集取 $m_2=\lfloor M_b B^{-.18}\rfloor$。JD 第 69 页抽取列的损失仍为 $O(B^{-.01}+B^{-.11})$。固定该子集、符号和其类型后，JD 第 70 页的列均值估计给 $E_0(u)+o(1)$，方差损失 $\ll B^{-.209/2}$。McShane 延拓截到 $E_0(u)+3+\epsilon_2$，改动均值的代价至多 $O((1+r^2)B^{-.029})$，Lipschitz 常数仍为 $4d_B/M_b$。JD 第 71–72 页的 McDiarmid 指数 $\gg_{\epsilon_2}B^{.18}$ 压过选择数对数 $O(B^{.14}\log B)$。坏度事件只计一次。

所以完全自适应的标签也仅损失 $O(\mathbb E_{u\bmod r}E_0(u)+\epsilon_2)+o(1)$。这一步不假设标签与类型独立。


## 8　重排使首轮的全部稀疏代价消失

取 $z=1$。令
$$
 \begin{split}
     i&=i_0+r h,\quad 0\le i_0<r,\qquad
     w=(u+i_0X)/e,\\
     U'&=[U,q],\quad \kappa'=\frac{\varphi(U')}{U'}
             =\frac{\kappa\kappa_q}{\kappa_g},\\
     Q'&=qX,\quad T'=T/r,\quad Y'=Q'T'=XT/e.
 \end{split}                                                         \tag{R9}
$$
$[U,q]$ 表最小公倍数。$Q$ 的符号若为负，按 $|Q|=X$ 写位置，$j$ 改成 $-j$，对 (R8) 没有影响。因为 $e$ 与 $U$ 互素，$(q,U)$ 与 $g$ 具有相同的素因子。掩码通过且 $(u,U)=1$ 的 $(u,i_0)$ 与
$$
                     1\le w\le Q',\qquad (w,U')=1
$$
严格双射。确实 $u+i_0X$ 恰遍历 $1,\ldots,rX$，$\gcd(u+i_0X,r)=e$ 等价于整数性与 $(w,q)=1$，而 $\gcd(u,U)=\gcd(ew,U)$。新端点为 $e(w+hQ')$ 与 $e(w+(h+l)Q')$，故标签改为 $F_*(e\,\cdot)$。JD 第 10 节使用的降权 $G_{B,v}$ 的素数都大于 $r$，在这次换元中不变。归一化完全吻合，
$$
        \frac1{\kappa X T^2}\frac{r^2\kappa_g}{\varphi(q)}
                        =\frac1{\kappa' Q'(T')^2}.                   \tag{R10}
$$
可以取实数 $T'$，在划分整数区间时向下取整，因 $T'\to\infty$ 端点误差消失。

此时 $i/T=h/T'+O(1/T')$，位置端点有界偏移造成的损失由 $S_{\not r}(l)\le J(l)$ 的平均界控制。对固定 $P_1$ 以 $\prod_{p\le P_1,p\nmid r}S_p(l)$ 替代 $S_{\not r}(l)$，在 $1\le l\le K$ 的绝对平均误差 $\ll\sum_{p>P_1}p^{-2}$ 对 $r,K$ 一致。证明可用
$$
  S_p(l)\le 1+\frac{1_{p\mid l}}{p-1},
  \qquad |S_p(l)-1|\le\frac{1_{p\mid l}}{p-1}+\frac1{(p-1)^2}.
$$
逐因子做差，其他各项展开，互异素数乘积 $d$ 的倍数在区间中至多 $K/d$ 个。新权的周期可一律取 $\prod_{p\le P_1}p$，只出现固定有限种不同的权。故 JD §10 和 X59 AMPLIFY §§5–6 的分离和定类给固定区间、固定模 $D$ 的一条位置类、一个单独标签的能量下界。具体地，存在 $Z(t)=F_*(et)G_{B,v}(t)$，使
$$
 \frac1{\kappa' Q'}\sum_{\substack{1\le w\le Q'\\(w,U')=1}}
    \left|\frac1{T'}\sum_{\substack{h/T'\in I\\h\equiv a_0\bmod D}}
                   Z(w+hQ')\right|^2\gg 1 .                        \tag{R11}
$$
$F_*$ 取约化后的 $F-P_{M_0}F$ 或共轭相位情形的 $F$。将 JD 的端点特征换成 $G_{B,v}$ 时，平均是对 $(w,U')=1$ 的区间，所需素数有限尺度分布由 UNITS §3 的第一轮 CRT 给出，因为 $U'\mid Q'$ 且 $\tau(U')\le\tau(U)\tau(q)$。对 $h$ 每个固定值也可直接用 $[1+hQ',(1+h)Q']$ 及 (U3)。

将 (R11) 的长度 $\gg T'$ 的一维窗口平移 $\asymp T'$ 次，每次以 $D Q'$ 为步长，选固定充分小的比例，使边缘变动小于原能量的一半。每次平移保留 $(w,U')=1$，且不同平移的起点区间互不相交。由非负性扩张到全部起点后，得到分母 $\kappa' Y'$ 的完整能量。展开自相关，保留固定正比例的 $h\asymp T'$ 给出下一遍输入，位移是 $h DQ'$。输入的两个标签都仍为 $Z$ 或它的共轭，互素指示只放一次。其余 359 层按 UNITS §4，互素模 $U'$ 始终整除位移，$q\mid r$ 较小，所有辅助素数都与之互素。第一层的有效长度由 $T$ 改成 $T'$，仍趋于无穷并为 $L$ 的固定正幂量级区间。乘积频率提取只要求每层长度趋于无穷、固定有限层数和正比例，见 X59 ITERATE。可以在非整数长度上先取整。

## 9　末端模数与投影的兼容

由 UNITS (U5) 的同一推导，到末端的尺度与模数可取
$$
       Y_f=qX\,\frac{\prod_{\nu=1}^{360}T_\nu}{r},\qquad
       qX L^{9.5}\le Y_f\le qX L^{10.5},\qquad
       M'=b_0 qX,\quad b_0=O(1).
$$
所有下界常数与 $N,r,a$ 无关。用 $\kappa'$ 代替 $\kappa$。非主特征在 UNITS §5 原上界中只出现
$$
           \ll\frac{M' L^7}{\kappa' Y_f}=o(1),
$$
因为 $\kappa'^{-1}\ll\log L$，且各个标记素数皆不整除 $M'$。主特征测试可读 $(w,t!qX)$，因为 $b_0\mid t!$ 最终成立，$U'\mid qX$。

关键是 $M_0=e(t!qX)$ 且参考样本取 $w\le X/e$，从而
$$
    (ew,M_0)=e(w,t!qX),\qquad
    P_{M_0}F(ew)=
       \mathbb E_{\substack{v\le X/e\\
                   (v,t!qX)=(w,t!qX)}} F(ev).                       \tag{R12}
$$
此式对 $e\nmid X$ 同样成立，右侧的实上界按整数截断，空组按原约定。故无相位时 $F_*(e\,\cdot)$ 在此参考区间每组精确中心化。此参考覆盖与 $Y_f$ 之比至多 $L^{11}$，且 $\log(X/e)\ge L^{1/3}-O(\log L)$。AUDIT (A1)–(A3) 的证明照用，计数误差 $\tau(U')$，素数挑除保留 $p\mid N$，旧权和主特征均按约化标签计算。当第二相位非平凡时用 AUDIT (A3) 后的相位平均。均与末端正能量矛盾。

若两相位都为 1，交换初始两端再用一次，输入类换为 $Q+\sigma a\bmod r$。新外层的 $(a,g)=1$ 仍满足，因 $g\mid Q$。交换后重新计算 $e$、$q$，原投影 $M_0$ 保持相同。于是得到 (R1) 与 (R2) 两式。若 $\zeta_1\zeta_2\ne1$，在 §6 即得到零主项；若相乘为 1 但不都为 1，则刚才的非平凡相位平均已经完成证明。

## 10　可直接代入的稀疏条件

1. 任取 $r\le L^{.00002}$ 的非空一组类，逐类平均后可用其真实质量作分母，误差仍为 $o(1)$。任意一条类已可有 $L^{-.00002}$ 量级的密度。
2. 取 $r=\prod_{p\le c\log L}p$，其中 $c<.00002$ 固定。对偶数 $N$，保留 $n(N+\sigma n)$ 与 $r$ 互素的全部类，即对两端同时去掉这些小素数。因 $\log r\sim c\log L$，仍在适用范围。每一保留类在 $p\mid r$ 上两端都为单位，故相对误差是针对该双端预筛后的样本。此例与逐个 $(n,N)=d$ 可以在满足相容条件时合并。
3. 该参数没有到达素数对的 $L^{-2}$ 量级。相对误差来自重排 (R9)–(R10)，一般任意标签支撑的大小不能直接代入同样论证。

复现入口为同目录下执行 `python3 -B residue_test.py`。该脚本逐项检查同余等价、重排双射、归一化、有素数幂的局部正交及有意遗漏条件后的反例。
