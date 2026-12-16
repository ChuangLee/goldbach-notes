# 固定系数跨越临界截点的精确阶

[B] 2026-12-16。[推过]。与 [KTH](KTH.md) §§4–6 合读。下界直接在素数盒上证明，只用素数定理。取固定 $K\ge2$，$0<\eta\le 1/K$，$I=[\alpha,\beta]\subset(0,1)$ 正长度，$L=\log N$。允许截点随 N 变化，
$$
 D=N^{1-1/K}\exp(\sigma)\le N^{1-\eta},\qquad \sigma\ge0,\qquad
 R_*=1+\log\frac L{1+\sigma}.
$$
令
$$
 F(x)=\sum_{d\mid x,\ d\le D} f_d,\qquad f_1=1,\qquad
 E=\sum_{\substack{x/N\in I\\2\le\Omega(x)\le K}}|F(x)|^2 .
$$
系数任意复数，可随 N 选取，每个模数只有一个值，和 x 的位置无关。则一致有
$$
 \boxed{\quad\inf_f E\asymp_{I,K,\eta}
       \begin{cases}
         N/(L^2(1+\sigma)),& K=2,\\
         N R_*/L^3,&K=3,\\
         N/L^3,&K\ge4 .
       \end{cases}\quad}                                           \tag{1}
$$
可在 $|f_d|\ll_{K,I,\eta}1$ 下达到，且同时有
$$
       \frac L N\sum_{x/N\in I}|F(x)|^2
             \ll_{I,K,\eta} \begin{cases}R_*,&K=2,\\1,&K\ge3.\end{cases}
                                                                    \tag{2}
$$
于是固定 $D=N^\theta$，$1/2\le\theta<1$ 时，即使只要求在二因子上消光，仍必留平方误差，且靠增大系数不能消除。

## 1　二因子的路径恒等式

本节适用于所有 $\sqrt N\le D\le N^{1-\eta}$。取 $\alpha<c_0<\beta$，$\rho=\sqrt{c_0}$。取充分小定步长 $a>0$ 使 $c_0e^{\pm 4a}$ 均在 I 内且 $a<-\log \rho/4$。取整数 $m\ge1$ 及 $a'\asymp a,\ a'\le2a$，使
$$
          \log(D/(\rho\sqrt N))=(m+1/2)a'.
$$
如令 $m=\lfloor\log(D/(\rho\sqrt N))/a\rfloor$。则 $m+1\asymp_I1+\log(D/\sqrt N)$。以 $-m\le j\le m+1$ 编号，$J_j$ 为区间
$$
            \rho\sqrt N\exp(a'j+[-w,w]),\qquad w=a'/20
$$
中的素数。各盒不交，最小盒的中心 $\gg_I N^\eta$，故每盒人数均与该盒中心除以 L 同阶，常数只依赖 $I,\eta$。$j\le m$ 时全部素数 $\le D$，$j=m+1$ 时全部 $>D$。

将不可见模数系数补成零，$A_j$ 为盒内 $f_p$ 的平均。取 $i+j\in\{0,1\}$，所有 $p\in J_i,q\in J_j$ 的乘积均在内窗，大于 D。取不同 p、q 的有序对，样本数 $\asymp_{I,\eta}N/L^2$。即使 $i=j$，两个边缘仍均匀。故 $F(pq)$ 的均值为
$$
                            M_{ij}=1+A_i+A_j .
$$
有精确恒等式
$$
               1=M_{00}+2\sum_{j=0}^m (M_{j+1,-j}-M_{j,-j}) ,        \tag{3}
$$
因 $A_{m+1}=0$。应用 Cauchy，一切出现的 $|M_{ij}|^2$ 之和 $\gg1/(m+1)$。再以每个盒对的样本平方和支配均值平方乘人数，素数分解唯一且同一整数至多用常数次，得到
$$
 \sum_{\substack{x/N\in I\\\Omega(x)=2}} |F(x)|^2
                   \gg_{I,\eta}\frac{N}{L^2(1+\log(D/\sqrt N))}.     \tag{4}
$$
这已给 (1) 的 $K=2$ 及 $K\ge4$ 下界。对 $K=3$，当 $R_*$ 有固定上界时也足够。

## 2　三因子给出的调和增量

令 $K=3$，$\rho=c_0^{1/3}$。选充分小定步长 $a>0$，使 $c_0e^{\pm4a}$ 都在 I 内，$a<-2\log\rho/4$。这次取 $b\ge1$、$d\asymp a,\ d\le2a$ 使
$$
            (b+1/2)d=\sigma-2\log\rho,\qquad b\asymp_I 1+\sigma .
$$
设 $w=d/20$，取素数盒
$$
      P_j=\rho N^{1/3}\exp(dj+[-w,w]),\qquad
      Q_j=\rho^2 N^{2/3}\exp(dj+[-w,w]).
$$
只取指数 $|j|\le 3L/(C R_*)$，其中 C 为充分大的常数。以下仅须考虑 $R_*\ge R_0(C,I)$，故 $b+1\ll_I Le^{1-R_*}$ 远小于 $L/(C R_*)$。两族全体盒互不相交，且规模分别为 $N^{1/3+O_I(1/(C R_*))}$、$N^{2/3+O_I(1/(C R_*))}$。P 盒全部可见。$Q_j$ 可见当且仅当 $j\le b$，$P_iP_j$ 全部可见当且仅当 $i+j\le b$。这里可见指模数 $\le D$。凡盒号和为 0 或 1 的 $P_iQ_j$ 及 $P_iP_jP_k$ 都在内窗。

记 $A_j,B_j$ 分别为两族盒内素数的 $f_p$ 平均，仍将不可见者补零。二因子盒对 $i+j=0,1$ 的均值为 $M_{ij}=1+A_i+B_j$。同上一节，
$$
                  \sum_{i+j=0,1}|M_{ij}|^2\ll_I E L^2/N .
$$
若 $E>NR_*/L^3$ 已完。反之取
$$
         b+1\le s\le\lfloor L/(C R_*)\rfloor,\qquad
                        l=-b,\quad h=s+b+1 .
$$
则
$$
 \begin{split}
 |1+A_{-s}|&=|M_{-s,s}|\ll_I\sqrt{R_*/L},\\
 |1+A_h|&\le |M_{-b,b+1}|+
          \left|\sum_{j=-b}^{h-1}(M_{j+1,-j}-M_{j,-j})\right|
                      \ll_I \sqrt{s R_*/L}\ll_I C^{-1/2}.
 \end{split}                                                        \tag{5}
$$
首式和第二式起点用 $B_s=B_{b+1}=0$。取 C 大使两项分别小于 $1/10$，再取 $R_0$ 足够大。所有已用盒号均在取值范围内。

固定 s。在 $P_{-s},P_i,P_j$ 内各取一枚素数，两两不同，考虑两行有序盒对
$$
 \begin{array}{c|c}
    i+j=s+1&l\le i\le h\\
    i+j=s&l\le i\le h-1 .
 \end{array}
$$
$-s<l$，所以第一枚必定是唯一最小者。若 $i=j$，其余两枚为不放回的有序均匀抽样。三元组人数 $\asymp_I N/L^3$。由于 $i+j\ge s>b$，后两枚的乘积不可见。令 $D_i$ 为第一枚与盒 i 内一枚的乘积所给系数平均。于是每个三元组盒的 F 均值恰为
$$
       R_{ij}=C_i+C_j,\qquad C_i=A_i+D_i+(1+A_{-s})/2 .
$$
$h-s=b+1$，故 $D_h=0$，由 (5) 得 $|C_h|\ge 4/5$。关键是两行的对称区间恰差一个端点，
$$
             \sum_{i=l}^h R_{i,s+1-i}
                 -\sum_{i=l}^{h-1}R_{i,s-i}=2C_h .                  \tag{6}
$$
所以这一对行上均值平方和 $\gg1/s$。对不同 s，第一枚最小素数的盒不同，不会用到同一整数。在同一 s 内交换后两枚至多重复两次。合计
$$
    E\gg_I\frac{N}{L^3}\sum_{s=b+1}^{\lfloor L/(C R_*)\rfloor}\frac1s
       \gg_I \frac N{L^3}\left(R_*-1-\log R_*-O_I(1+\log C)\right)
       \gg_I NR_*/L^3 .
$$
最后一式在 $R_*\ge R_0$ 成立，其余由 (4) 补足。此下界完全不要求真正最优的系数只按长度取值，盒内平均是由逐整数取样导出的。

## 3　上界和过渡宽度

只改 [KTH](KTH.md) 中的末步。保留 $c=1/K$、原有早期阈值、递归及所有颜色处理规则，将 $\delta$ 另缩至小于 $\eta/100$。写
$$
        c'=1-\log D/L=c-\sigma/L\ge\eta,\qquad \theta'=1-c'.
$$
在末步用 $r=u-c'=\theta'-s$，宽度 $R=\min(r,c'/4)$，比例为
$$
             \frac{(u-c')_+^2}{(u-c')_+^2+\sum_i(v_i-c')_+^2} .
$$
分母为零时仍取零。每个有贡献的实际漏片长至少 $\eta/2$，排除含 $p^2$ 且 $p\ge N^{\eta/2}$ 的整数代价 $O(N^{1-\eta/2})$。在 KTH §5 的证明中，$N/d\ge N^\eta$，余段 $t\le c'L/4$ 的取整误差为 $O(N^{c'/2})$，而实际 $N/d\ge N^{c'}$，所以仍可用 (9)。在早期余核 $\chi$ 处用 $2\delta<\eta$。

末步补片组成总长为一的 K 片，现有 $M_d=\max t_i-c'\ge\sigma/L$。于是 $M_d+1/L\asymp z$ 的二进组要求 $z\gg(1+\sigma)/L$，且所有片仍在原中心 c 的 $O_K(z)$ 内。故 KTH §5 的幂和从这一尺度加起，给 (2)。同理，KTH §6 的实际 K 片总长 $1-\Delta$，$\Delta\ll_I1/L$，所以 $M=(\max t_i-c')_+$ 满足 $M+1/L\gg_{I,K}(1+\sigma)/L$，各片在原中心 c 的 $O_{K,I}(M+1/L)$ 内。导数估计及 (11) 原样成立。故其总误差至多
$$
             \ll_{I,K,\eta}\frac N{L^3}
                  \sum_{(1+\sigma)/L\ll z\ll1} z^{K-3}
$$
加上较低层 $O_{I,K,\eta}(N/L^3)$。二进求和正给 (1)。

**复演。** 同目录 `python3 -B kth_check.py --verify`。程序在真素数盒里按所有地址逐项检查 (3)、(6) 以及重复计数，再在有重复素因子的完整小窗内比较 KTH 的合并系数和逐步递推。解析阶由上文给出。
