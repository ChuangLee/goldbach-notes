# X63　独立审稿、主特征替代证明与敌对输入

2026-12-16 [B]。审 [MIX](MIX.md)，接 [X59 审稿](../X59/AUDIT.md) 与 [Poisson 替代证明](../X59/POISSON.md)。下文用 JD 的 (5.3)、(6.1)、(8.19)、(9.1) 和 Dirichlet GRH 所给的素数特征和作输入。阅读范围见 [sources.json](sources.json)。稀疏互素版本另见 [UNITS](UNITS.md)。

## 1　主稿逐处核对

* $M=N t!$ 的作用是让任何固定末端模数倍 $M'=a_0N$ 在充分大的 $N$ 下整除 $M$。$t=\lfloor\sqrt{\log L}\rfloor$ 足够。所有放大系数的素因子大于 $t$ 且不整除 $N$，故 $(an,M)=(n,M)$。于是 $PF$ 和 $F-PF$ 在新增系数下都准确不变。将 $N$ 的素因子留在 $R$ 中最直接。
* §2 标记 $\sum_{p\in J,p\mid u}(1+\omega_J(u/p))^{-1}$ 恒在 $[0,1]$，非空且无重复时为 1。分解 $v=sw$ 后只在删去段 $S$ 产生调和权 $1/s$。先用原来的 $v$ 指标估平移误差，再恢复长尾，有效避开 $Z_S$ 倍损失。用正版本取得 $U=O(1)$ 时先取支撑远离零且积分为 1 的非负测试，随后才用 $1_{(0,1]}$，依赖顺序正确。
* 式 (7) 不需要 $F$ 在删去段之外乘法。对 $d\mid M'$、$p\in J$ 有 $p\nmid M'$，$F_*(dpv)=\zeta_2 F_*(dv)$，且 $H(dpv)=H(dv)$。$C'Y/(dP)<M'/d$ 来自 $P>\exp(L^{.0893})/2$，不依赖 $d$。非主特征和用 $\sqrt P\log^2(2qP)$，删去整除 $N$ 的额外素数至多 $O(L)$ 个。Mellin 分离后 $v$ 指标长度小于模数，特征均方给期望阶。主特征在每个公因子组中是同一常数，由每条进程的长度上界把平方范数降为整个分组的一范数，再取误差的相位作 $W$，可避免任何小组的相对误差要求。
* $N+n$ 的投影不能直接把 $PF(N+n)$ 写作 $(n,M)$ 的函数。若 $N\equiv1\bmod 3$，且 $t\ge3$，在 $n\equiv1,2\bmod3$ 的两类，$3\nmid n$ 都成立，$3\mid N+n$ 却只在后一类成立。可以另取 $n$ 同时避开其余模因子。改用翻面后的 $Q=-N$ 正确。位置 $u+i|Q|$ 经模乘 $Q^{-1}$ 变为 $v-i$，统一反序后正是 JD 的端点窗口。符号不进入 $K(m)$，位移相位用 $\|D Q\theta\|$，第一次自相关展开后取正位移。
* (2) 给任意矩形测试的一致绝对误差。同一整数对的全部联合分布与这个比较分布在全变差上通常相距很远。一个没有删去因子的素数行本身可由 $R$ 完整认出，绝对误差不提供这种低质量行的相对误差。

## 2　主特征更短的证明

此证明适于实际迭代所得的 $H$，满足 $\sum_{p\in S}|h_p-1|/p=O(1)$。MIX §2 在 $\zeta_2=1$ 时还允许任意 $|h_p|\le1$，那个更强版本可保留原证。

记 $a=L^{.0893}$，$b=L^{.0899}$，$h=L^{.0892}$，$J$ 是 $a<\log p<b$ 且 $p\nmid N$ 的素数，$K=\sum_{p\in J}1/p\to\infty$。设 $|U|\le1$ 且在该段满足 $U(pv)=\zeta U(v)$。所有标签允许依赖 $N$。为同时记录稀疏版本，令区域基准 $X=N$ 或 $X=N/d$，其中 $d\mid N,\log X\ge L^{1/3}$。记 $\mathcal C(u)$ 为 1 或 $1_{(u,X)=1}$，$\kappa$ 分别为 1 或 $\varphi(X)/X$。对 $|\log(Y/X)|\le h$ 和支撑在正紧区间的固定光滑函数 $V$，
$$
 \frac1{\kappa Y}\sum_n\mathcal C(n)U(n)V(n/Y)
  =\bigg(\int V\bigg)\frac1{\kappa X}\sum_{n\le X}\mathcal C(n)U(n)+o(1).
 \tag{A1}
$$
固定有界变差测试也可用。

**证明。** 在 $[1,CY]$ 上以 $\mathcal C$ 条件化后，$\omega_J$ 的均值 $K+o(1)$，方差 $O(K)$。对任一、二个不同素数数倍数，条件化带来的计数误差至多 $\tau(X)$，总误差 $O(e^{2b}\tau(X)/(\kappa Y))=o(1)$。故用 $\omega_J/K$ 替换 1 仅损失 $O(K^{-1/2})$。令 $n=pv$，无论 $p^2\mid n$ 与否，每次标记只给一份。置
$$
          k(w)=1_{a<w<b}/w ,
$$
在区间外定义为 0。素数定理与分部求和给
$$
  \frac{\zeta}{K}\int V(s)
       \sum_v\frac{\mathcal C(v)U(v)}v
                      k(\log(Ys/v))\,ds+o(\kappa)                    \tag{A2}
$$
为 $Y^{-1}\sum_n\mathcal C(n)U(n)V(n/Y)$。确实，对固定 $v$ 的素数和可换成 $\int_{e^a}^{e^b}V(tv/Y)\,dt/\log t$，误差 $\ll_{A,V}(Y/v)a^{-A}$。存在贡献的 $v$ 的倒数和 $O(b)$，而 $\kappa^{-1}\ll\log L$。删去的 $p\mid N$ 的影响 $\ll\sum_{p\mid N,p>e^a}1/p\ll Le^{-a}$。代入 $s=tv/Y$ 即得上式。

平移 $w$ 不超过 $2h$ 时，$\|k(\cdot+\Delta)-k\|_1\le2|\Delta|/a$。在 (A2) 中 $\log(Ys/X)=O_V(h)$，对绝对值上界用
$$
     \sum_{v\le t}\mathcal C(v)=\kappa t+O(\tau(X))
$$
分部求和，得到相应加权离散误差 $O_V(\kappa h/a)+o(\kappa)$，因全部可能的 $v$ 均超过 $X^{1/2}$。将核的自变量改成 $\log(X/v)$，其余和不依赖 $Y,s$。同理正核总量 $\sum_v\mathcal C(v)k(\log(X/v))/v\ll\kappa K$。对 $Y=X,V=1_{(0,1]}$ 先去掉 $s\le\epsilon$，原和损失 $O(\epsilon)$，最后令 $\epsilon$ 下降至零，即得 (A1)。

**去掉旧权。** $U(n)=W(n)F(n)$，其中 $W$ 只读 $(n,t!X)$，$F$ 在删去段满足 $F(pn)=\zeta F(n)$。因 $p\in S$ 时 $p\nmid t!X$，有精确的 Dirichlet 卷积
$$
         UH=U*\alpha,\qquad
  \alpha(p)=\zeta(h_p-1)\ (p\in S),\quad
  \alpha(p^j)=0\ (j\ge2),
$$
其他素数处为零，$\alpha(1)=1$ 且乘法延拓。直接把 $H(n)$ 展开为各素数的常数项和降权项相乘即可。于是
$$
 \sum_r\frac{|\alpha(r)|}{r}\ll1,\qquad
 \sum_r\frac{|\alpha(r)|\log r}{r}\ll L^{.089}.
$$
当 $X\le Y\le XL^{11}$，对 $\log r\le h/2$ 用 (A1) 于 $Y/r$，得到
$$
 \frac1{\kappa Y}\sum_n\mathcal C(n)U(n)H(n)V(n/Y)
 =\bigg(\prod_{p\in S}(1+\zeta(h_p-1)/p)\bigg)
       \bigg(\int V\bigg)
          \frac1{\kappa X}\sum_{n\le X}\mathcal C(n)U(n)+o(1).        \tag{A3}
$$
大于 $h/2$ 的尾在左边可先舍互素条件，用 $O(\kappa^{-1}L^{.089}/h)=o(1)$；右边更小。

**消去非平凡相位。** 若 $\zeta\ne1$，另取固定任意 $C>0$，用 $\mathcal S_0$ 表示 $L^{.04}<\log p<e^C L^{.04}$ 且 $p\nmid N$ 的素数。写 $U'(n)=U(n)\zeta^{-\Omega_{\mathcal S_0}(n)}$，其中计重数。则
$$
        U=U'*\beta,\qquad \beta(p^j)=(\zeta-1)\zeta^{j-1}
                           \quad(p\in\mathcal S_0,\ j\ge1)
$$
仍作乘法延拓，其他素数处为零。$\sum |\beta(r)|/r=O_C(1)$，对数矩 $O_C(L^{.04})$。故用 (A1) 于 $U'$ 得
$$
 \frac1{\kappa X}\sum_{n\le X}\mathcal C(n)U(n)
 =
 \prod_{p\in\mathcal S_0}\frac{1-1/p}{1-\zeta/p}
 \ \frac1{\kappa X}\sum_{n\le X}\mathcal C(n)U'(n)+o_C(1).
$$
右方乘积模为 $\exp(-(1-\Re\zeta)C+o(1))$。先令 $N$ 趋向无穷，再令 $C$ 趋向无穷，得到 (A3) 左侧为 $o(1)$。此证明全程只对 $J$ 与 $\mathcal S_0$ 使用相位条件，再加上 $S$ 内旧权真正不恒为 1 的素数。这些段外完全可任意指定标签。

## 3　若不使用 GRH，必须消灭的一类敌手

取奇素数 $q$、$N=2q$、非主模 $q$ 特征 $\chi$、固定 $|\zeta|=1$。令
$$
 A(r)=\chi(r)\zeta^{-\Omega(r)},\qquad B(r)=\overline{A(r)},
 \qquad \zeta_1=\zeta,\quad \zeta_2=\bar\zeta .
$$
除去 $q\mid n$ 的零密度行，用 $y=N+\sigma n$ 得
$$
 G(n)F(y)=\overline{\chi(\sigma)}
   \prod_{p\in\mathcal P}
      (\zeta\bar\chi(p))^{v_p(n)}
      (\bar\zeta\chi(p))^{v_p(y)} .
$$
在 $n$ 的任何固定比例区间上平均，两端在各 $p$ 的一次命中互斥。忽略平方的误差 $\ll\sum_{p>L^{83}}p^{-2}+o(1)$。用 X59 两轮 CRT 的首轮与分部求和，
$$
 \frac1N\sum_n \phi(n/N)G(n)F(y)=
    \overline{\chi(\sigma)}\int\phi\cdot
    \exp\left(-2\sum_{p\in\mathcal P}
             \frac{1-\Re(\bar\zeta\chi(p))}{p}\right)+o(1).           \tag{A4}
$$
$\zeta\ne1$ 时 MIX 预言右侧趋零。$\zeta=1$ 时还须核查公因子投影。由 (A3) 的无权版本无从直接判断 $\chi(R)$ 的组均值，下面用实际完整周期的近似正交。

设沿一列 $\sum_{\mathcal P}(1-\Re\chi(p))/p=O(1)$。若只有 $\chi(p)=1$，则 $G(n)=\chi(n)$，对任意 $|w|\le1$ 有
$$
 \left|\sum_{n\le2q} w((n,2qt!))\chi(n)\right|
   \ll\tau(2qt!)^2\sqrt q\log q=o(q)
$$
由公因子分组、互素展开和 Pólya–Vinogradov。一般情况也可把 $G$ 写成 $\chi*\alpha$，这里 $p\in\mathcal P$ 时 $\alpha(p^j)=1-\chi(p)$，其余素数处为零。由 $\sum_{p\in\mathcal P}1/p=O(\log L)$，$\sum|\alpha(r)|/r\ll L^{O(1)}$。取 $\eta=1/(5L^{.09})$，同样有 $\sum|\alpha(r)|/r^{1-\eta}\ll L^{O(1)}$。舍 $r>q^{.1}$ 的归一化误差 $\ll q^{-.1\eta} L^{O(1)}=o(1)$。余下每个 $r$ 与 $2qt!$ 互素，用上面的不完整特征和界，$\sum_{r\le q^{.1}}|\alpha(r)|\le q^{.1} L^{O(1)}$，仍为 $o(q)$。于是 $\sum_{n\le N}|PG(n)|=o(N)$，(2) 的主项亦小。只需反射取非负非零 $\phi$ 即可。

因此 MIX 对所有标签的结论蕴含
$$
       \min_{\chi\ne\chi_0\bmod q}
          \sum_{p\in\mathcal P}\frac{1-\Re(\bar\zeta\chi(p))}{p}
                   \longrightarrow\infty                           \tag{A5}
$$
对每个固定 $\zeta$ 成立。取二次特征和 $\zeta=1,-1$，分别要求该段非剩余素数与剩余素数的倒数和都趋于无穷。式 (A4) 是有条件的反例测试，没有声称已发现违反 (A5) 的素模。固定的真零点自由半平面可直接压制此敌手，却不自动给出 MIX 末端的平方根规模非主特征界。

若将两枚常相位直接扩大到任意完全乘法相位，甚至固定模特征也会有真实反例。取 $4\mid N$，令 $\chi$ 为模 4 非主实特征，按奇素数放相位 $\chi(p)$，在 2 上取 1，另让 $A,B$ 只选奇数。这样两端各为 $\chi$，反射乘积在奇数行恒为 $-1$，公因子组均值却趋零。直接把 $p^{it}$ 当作可自由消失的相位也不行，因为两个端点的比值在固定区间可被平滑权直接看见。要推广相位必须保留低模、实频率等额外结构。
