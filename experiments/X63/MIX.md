# X63　两个整数各自保留几乎全部信息时，还有哪些相关

[B]　[推过]　[依赖预印本: OpenAI, The joint Dickman law for consecutive integers 的辅助引理]。使用 [X59 的放大](../X59/AMPLIFY.md)、[迭代](../X59/ITERATE.md)、[有相位的算子](../X59/TWIST.md) 和 Dirichlet GRH 下的素数和 (T1)。本篇换掉末端测试，保留任意变化的标签。下面的 $o(1)$ 对所述全部标签一致。

## 1　定理草稿

取 $L=\log N$，$N$ 任意正整数趋于无穷。写
$$
  \mathcal P=\{p\in\mathbb P:L^{83}<p<\exp(5L^{.09}),\ p\nmid N\},\quad
  D(n)=\prod_{p\in\mathcal P}p^{v_p(n)},\qquad R(n)=n/D(n).
$$
保留整除 $N$ 的素数可使局部恒等式准确。删掉它们也可以，$R$ 更少的信息可由此恢复。设
$$
  G(n)=A(R(n))\,\zeta_1^{\Omega(n)},\qquad
  F(n)=B(R(n))\,\zeta_2^{\Omega(n)},\qquad |A|,|B|\le1,\quad
  |\zeta_1|=|\zeta_2|=1 .
$$
$A,B$ 为任意序列，可随 $N$ 变化并先看完两侧全部数据，$\zeta_i$ 固定。$G$ 和 $F$ 各只读本侧。令
$$
 t=\lfloor\sqrt{\log L}\rfloor,\quad M=N t!,\qquad
 \mathcal E_M F(d)=
 \frac{\sum_{1\le u\le N,\ (u,M)=d} F(u)}
      {\#\{1\le u\le N:(u,M)=d\}}                                    \tag{1}
$$
空组填零。写 $P F(u)=\mathcal E_M F((u,M))$，这里及下文 $(u,M)$ 为最大公因子。$y=N+\sigma n$，$\sigma\in\{-1,1\}$。$\phi$ 为固定光滑权，支撑在 $n/N>0$、$y/N>0$ 的紧子区间。还允许任意固定剩余类 $n\equiv a\bmod m$。在相同的求和范围内有
$$
 \boxed{\quad
 \frac1N\sum_n\phi(n/N)G(n)F(y)
 =
 1_{\{\zeta_1=\zeta_2=1\}}\frac1N\sum_n\phi(n/N)\,PG(n)\,PF(y)+o(1).
 \quad}                                                              \tag{2}
$$
普通区间和阶梯权由逼近取得。两端各再读 $\Omega\bmod k$ 时，$k$ 固定，先作有限 Fourier 展开。在 (2) 右边把这两项读取换为两个独立均匀余数即可，(1) 只对相位为 1 的函数计算。

式 (2) 的左边可视为带重数的二部图，每行连接两个实际剩余整数，允许在每边独立选取任一集合。相位为 1 时，比较图只需保留每端的最大公因子分组和这两组的真实联合频率，再在给定两组时分别独立取 (1) 的样本。差异按任意矩形检验取上确界。两侧完整联合表的全变差另见 [LOCAL](LOCAL.md)。即便只保留最大公因子，直接按两侧独立分布相乘也有反例，例如 $p\mid N$ 时 $1_{p\mid n}=1_{p\mid y}$。

## 2　主特征的换尺度公式

分出两个不交素数段，均在 $\mathcal P$ 内，记作
$$
  S=\{p\in\mathcal P:\log p\le 4L^{.089}\},\qquad
  J=\{p\in\mathcal P:L^{.0893}<\log p<L^{.0899}\}.
$$
令 $H(u)=\prod_{p\mid u,\ p\in S}h_p$，$|h_p|\le1$。令 $W$ 为任意 $(u,M)$ 读数，即 $W(u)=w((u,M))$，$|w|\le1$。对任意 $N\le Y\le NL^{11}$ 和任一固定 $V\in C_c^\infty(0,\infty)$，有
$$
 \frac1Y\sum_u W(u) F(u) H(u) V(u/Y)=
 \begin{cases}
    \gamma_H\int V\cdot N^{-1}\sum_{u\le N}W(u)F(u)+o(1),&\zeta_2=1,\\
    o(1),&\zeta_2\ne1\ \text{且}\ \sum_{p\in S}|h_p-1|/p=O(1),
 \end{cases}                                                         \tag{3}
$$
其中 $\gamma_H=\prod_{p\in S}(1+(h_p-1)/p)$。$\int V$ 表示 $\int_0^\infty V(s)\,ds$。换尺度的一步也适用于 $V=1_{(0,1]}$。对固定 $V$，误差对 $B,w$ 和上述 $h_p$ 一致，在第二种情形固定所给常数。

**证明。** $J$ 中素数倒数和为 $(.0899-.0893)\log L+o(1)$，趋于无穷。一、二阶矩由对整段数倍数给出，误差 $\le\exp(O(L^{.0899}))/N$。所以 $u\le C Y$ 中无 $J$ 因子者仅 $o(Y)$，且含 $J$ 中素数平方者亦 $o(Y)$。写 $\omega_J$ 为该段不同素因子的个数。插入
$$
  \sum_{\substack{p\mid u\\p\in J}}\frac1{1+\omega_J(u/p)}
$$
在无平方的非空情形恰为 1，在其余情形介于 0 与 1。记 $u=pv$，$p\in J$。此时 $F(pv)=\zeta_2 F(v)$、$W(pv)=W(v)$、$H(pv)=H(v)$。这是只对一个素数作平均的入口。

设 $a=L^{.0893}, b=L^{.0899}, h=L^{.0891}$。$V$ 先支撑在 $[c,C]$，$c>0$，分段光滑有界变差即可。由素数定理，$\log(Y/v)$ 距 $a,b$ 均超过某个固定常数且位于其间时，
$$
  \sum_{p\in J} V(pv/Y)
    =\frac{Y/v}{\log(Y/v)}\left(\int V+O_V(1/a)\right).
$$
这里可先包括整除 $N$ 的素数。用的素数定理误差小于任意固定负对数幂，删掉的总量在原和内除以 $Y$ 后 $\ll_C\sum_{p\mid N,p>e^a}1/p=o(1)$。端点附近固定宽度用 $\ll_C(Y/v)/a$，其余在带外者为零。由于
$\sum_{a<\log(Y/v)<b} (v\log(Y/v))^{-1}=O(\log L)$，
误差和仍是 $o(1)$。若再保留不确定的端部宽度 $O(h+\log L)$，其代价 $\ll(h+\log L)/a=o(1)$。于是原式左边等于
$$
 \zeta_2\int V
 \sum_v\frac{W(v)F(v)H(v)}{v(1+\omega_J(v))}
             K(\log(Y/v))+o(1),\qquad
             K(x)=\frac{1_{a<x<b}}{x}.                               \tag{4}
$$
$K$ 在零处取零。$V=1_{(0,1]}$ 先限于 $[\epsilon,1]$，前一段原和 $\ll\epsilon$。下文给出 (4) 中余和的一致常数界，随后可令 $\epsilon\to0$。

令 $v=sw$，其中 $s$ 的全部素因子在 $S$，$w$ 无 $S$ 因子。令
$$
 Z_S=\sum_s 1/s=\prod_{p\in S}(1-1/p)^{-1}=O(L^{.089}),\qquad
  \Pr(s)=1/(sZ_S).
$$
在此律下 $\mathbb E\exp(\log s/(4L^{.089}))=O(1)$。逐素数展开几何级数并用 $\sum_{p\le e^x}(\log p)/p\ll x$ 即得。故 $\log s>h$ 的调和质量比例 $\ll \exp(-L^{.0001}/4)$。对每个给定 $s$，带内 $\sum_w K(\log(Y/(sw)))/w\ll\log L$，故此尾即使乘 $Z_S$ 仍可忽略。

当 $\log s\le h$，把 $K(\log(Y/(sw)))$ 改成 $K(\log(N/w))$。为避免乘 $Z_S$ 损失，用 $v$ 原指标求绝对和。两自变量距离 $\le h+11\log L$。靠边代价由 (4) 前的宽带估计给出。其余点相对变化 $O(h/a)$，乘 $O(\log L)$ 仍趋于零。改写后再恢复 $\log s>h$，同样按 $w$ 的和及调和尾估计。由此 (4) 精确分离成
$$
 \zeta_2\int V
 \underbrace{\left(\frac1{Z_S}\sum_s\frac{\zeta_2^{\Omega(s)}H(s)}s\right)}_{\Gamma}
 \underbrace{\left(Z_S\sum_{w:\,p\mid w\Rightarrow p\notin S}
   \frac{W(w) F(w)}{w(1+\omega_J(w))}\,K(\log(N/w))\right)}_{U}
 +o(1).                                                              \tag{5}
$$
$|U|$ 由取 $W=F=H=1$ 的正版本控制。用同一推导取 $\zeta_2=1$、$\int V=1$，可知该正版本为 $1+o(1)$。这也给出 (4) 及截断的常数界。

当 $\zeta_2=1$，$\Gamma=\gamma_H$，再用 $Y=N,V=1_{(0,1]},H=1$ 的 (5) 识别 $U$，得到 (3)。对于非平凡相位，
$$
   \Gamma=\prod_{p\in S}\left(1-\frac1p\right)
        \left(1+\frac{h_p\zeta_2/p}{1-\zeta_2/p}\right),\qquad
   \log|\Gamma|\le -(1-\Re\zeta_2)\sum_{p\in S}1/p+O(1).
$$
余项用 $\sum |1-h_p|/p=O(1)$，而首项趋于负无穷。这证明了换尺度公式。$\Omega$ 的相位可以替换为指定辅助带中按重数计的相位，其余素数上的有界标签重新吸收到 $B$ 即可。

## 3　有界标签的任意选择

下面给出 [X59 末端](../X59/TERMINAL.md) 的替代。令 $M'=a_0N$，$a_0\ge1$ 任意固定，充分大的 $N$ 下 $M'\mid M$。若 $\zeta_2=1$，取 $F_*=F-PF$。$PF$ 由 $R$ 决定，因为 $\mathcal P$ 与 $M$ 互素。若 $\zeta_2\ne1$，取 $F_*=F$。对 $NL^{9.5}\le Y\le NL^{10.5}$、固定 $C,A>0$，
$$
 \frac1Y\int_{\|M'\theta\|\le A M'/Y}
       |\widehat{F_* H 1_{(0,CY]}}(\theta)|^2\,d\theta=o(1).            \tag{6}
$$
此处 $H$ 为迭代所生的有限乘积，去掉整除 $N$ 的辅助素数。去掉只影响 $O(Y\sum_{p\mid N,p>L^{83}}1/p)=o(Y)$ 个整数。每个 $G_{B,v}$ 所付 $\sum_{p\le e^{4B}}(v/(2B))\log p/p=O_v(1)$，故 (3) 可用。

按 X59 的 (T2)–(T4) 令 $S_r=\sum_{u\equiv r\bmod M'} F_*(u)H(u)V(u/Y)$，只需证
$$
                \frac{M'}{Y^2}\sum_{r\bmod M'}|S_r|^2=o(1).
$$
主特征把每个 $d\mid M'$ 对应的 $\varphi(M'/d)$ 个余类投影为同一个均值。每个均值 $\ll Y/M'$，因每类至多 $O(Y/M')$ 项。因此主特征对上式的贡献至多常数乘
$$
 \frac1Y\sum_{d\mid M'}\left|\sum_{u:\,(u,M')=d}
                     F_*(u)H(u)V(u/Y)\right|=o(1).
$$
最后一步用 (3)，取 $W(u)$ 为按 $(u,M')$ 分组误差的共轭单位相位，它可由 $(u,M)$ 读出。无相位时 $F-PF$ 在 $[1,N]$ 的各组准确中心化。有相位时用 (3) 第二行。无需逐个小组取相对误差。

对非主特征插入 §2 的同一标记，误差在 (T3) 的范数下是 $o(1)$，不要求 $F_*$ 在其余素数上乘法。固定 $d\mid M'$，令 $q=M'/d$，$u=dpv$，$p\in J$ 与 $M'$ 互素。此时 $\omega_J(dv)=\omega_J(v)$，(T4) 内的特征和变为
$$
 \zeta_2\sum_{p\in J}\chi(p)\sum_{v\ge1}\chi(v)
      \frac{F_*(dv)H(dv)}{1+\omega_J(v)}\,V(dpv/Y).                   \tag{7}
$$
若 $\zeta_2=1$，$F_*(dpv)=F_*(dv)$ 包含中心化项，等式仍准确。对每个二倍盒 $P<p\le 2P$ 使用 Dirichlet GRH 的
$$
       \left|\sum_{p\in J,\ P<p\le P'}\chi(p)\right|
            \ll\sqrt P\,L^2,\qquad P'\le2P,\quad \chi\ne\chi_0.
$$
这里 $P\ge e^{L^{.0893}}/2$，显式公式可取 $\log^2(2qP)$，总至多 $O(L^2)$。删去整除 $N$ 的额外素数最多 $O(L)$ 个。$v\le C'Y/(dP)<q$，超出此条件的 $d$ 只给空和。按 (T5) 的 Mellin 反演和特征正交，单盒二范数 $\ll_V\sqrt{Y/d}L^2$。至多 $O(L)$ 盒，平方、求 $d$ 和并按 (T6) 归一得 $O_V(L^7M'/Y)=o(1)$。得到 (6)。

## 4　把投影放回原反射

若两相位乘积不为 1，使用 X59 [TWIST](../X59/TWIST.md) 的一次放大。若需满足其关于整带全部素数的叙述，先以去掉 $p\mid N$ 后的整数作为 $A,B$ 的输入，只在两个端点各 $o(N)$ 行上发生改动。若两相位互为共轭且非平凡，按 [EXTEND](../X59/EXTEND.md) 的消相位等式，用 (6) 代替旧末端。整个过程中 $F_*$ 的倍乘性质只要求在系数素数处成立，因为 $(abc,Q)=1$ 且 $N\mid Q$。它们都属于 $\mathcal P$。对其它素数不作任何假设。

两者都平凡时，先令第二侧为 $F-PF$。它在所有系数下准确不变，末端服从 (6)，故与任意 $G$ 的相关为 $o(1)$。再把两侧调换，对 $G-PG$ 和 $PF$ 重复。反射时只是光滑权和剩余类的替换。顺向时，调换得到 $u=n+N$ 与 $u-N$。乘积位移公式在初始 $Q=-N$ 时完全相同，取 $u'=b(Q+am)/c$，$u'+jQ=a(Q+bm)/c$，位置按 $|Q|$ 排列，$j$ 改号，矩阵转置。支撑远离零，在模 $p^2$ 上用有符号的 $Q$ 作单位变换，在频率处取 $\|DQ\theta\|$。第一次相关展开后可取正位移，后续与 X59 相同。

**直接转读的障碍。** $PF(N+\sigma n)$ 只读 $(N+\sigma n,M)$。当 $p\mid N$，记 $p^k\Vert N$。若 $p$ 不属于 $t!$，此处读取的是 $\min(k,v_p(n))$。当 $p\mid t!$ 且 $p^k\mid n$，还要额外读取 $(N/p^k+\sigma n/p^k)\bmod p^{v_p(t!)}$。这个读数一般不能由 $(n,M)$ 单独恢复。因而直接把 $PF$ 当作第一端的公因子权会漏读，主证明采用交换两端再放大。对有负位移的初始式，可先以 $s=|Q|$ 和 $u'=u+i s$ 排位置，令第二位置 $i-j$，核的 $c$ 仍为 $(a-b)/j$，$u+i s\bmod p^2$ 乘 $Q^{-1}$ 后等于 $v-i$。以 $v$ 的平移及位置反序把 $v-i$ 还原为 JD 模型，只有行、列同时反序。其余光滑分割按此更换代表点即可。
