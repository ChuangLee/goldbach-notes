# 先保留完备化频率，再平均四个 Kloosterman 和

[B] [推过] 从 X89 LONGPAIR §4 完备化前的同一组变量出发。§7 仅用普通 Weil 界。§4 的另一种估计另外使用 [Fouvry–Kowalski–Michel, A study in sums of products, 推论 3.3](https://arxiv.org/pdf/1405.2293#page=18)。$r,q$ 都可为任意整数，两者的联合权任意。

## 1　结论

令 $T=X^t,M=X^{1-t},R=X^d,Q=X^{x-d}$，$0<d<t<x<1$。设 $a\ne0$，$|a|\ll X^{O(1)}$，$\psi$ 光滑紧支撑。允许 $\alpha_m,b_{r,q}$ 为 $X^{o(1)}$ 的任意复权。
$$
 E(a)=\sum_{r\sim R,q\sim Q} b_{r,q}
   \sum_{\substack{m\sim M\\(m,rq)=1}}\alpha_m
   \left(\sum_{n:\ mn\equiv a\bmod rq}\psi(n/T)
   -\frac T{rq}\widehat\psi(0)\right).
$$
当 $(a,rq)=1$ 时同余自动给出 $(m,rq)=1$。该限制也可以直接留在式中，此时允许 $(a,rq)>1$。记
$$
 k=x-t,\qquad j=2x-d-1+t,\qquad
 \beta=3x-d/2-1-t,\qquad
 \sigma=\min\{k/4,\ (j-d/2)/4,\ d/10\}.
$$
当 $j>d/2$ 时有
$$
 \boxed{\left|\frac{E(a)}{X}\right|^2
 \ll X^{o(1)}\left(X^{d-t}+X^{2x-3t}+X^{\beta-\sigma}\right).} \tag{Q1}
$$
这里 $X^{o(1)}$ 可按任意固定正幂损失理解。故只须 $d<t,\ 2x<3t,\ \beta<\sigma$。$j\le d/2$ 时仍有 $\sigma=0$ 的旧界。两因子可以对换。与旧式的差别在最后一项，原本需要 $\beta<0$。

* $(x,d,t)=(.510,.250,.400)$ 时 $k=.110,\ j=.170,\ \beta=.005,\ \sigma=.01125$，平方后余量 $.00625=1/160$，最终可省任意小于 $1/320$ 的固定幂。
* 换 $d=.260$ 时 $\beta=0,\ \sigma=.0075$，平方后余量 $3/400$。
* $\beta<(j-d/2)/4$ 等价于 $10x-d/2<3+5t$。当 $d=.25,t=.40$ 时这条给出 $x<.5125$。其余两项需要另外检查。

## 2　两个 Poisson

记 $e_c(z)=\exp(2\pi i z/c)$。取小正数 $\epsilon$，
$$
 K=X^\epsilon RQ/T,\qquad J=X^\epsilon RQ^2/M.
$$
对 $n$ 作 Poisson 去掉零频，取 $0<|u|\le K$，更高频任意省幂。把 $b_{r,q} RQ/(rq)$ 与 $\widehat\psi(uT/(rq))$ 合为 $v_{r,q,u}$，统一 $X^{o(1)}$。误差除以 $X$ 后为
$$
 \frac1{MRQ}\sum_{r,m}\alpha_m
       \sum_{q,u:(m,rq)=1} v_{r,q,u}e_{rq}(au\overline m).
$$
对 $(r,m)$ 用 Cauchy，平方后的 $m$ 和以固定非负光滑包络 $w(m/M)$ 放大。展开并取
$$
    C=rq_1q_2,\qquad \Delta=u q_2-v q_1,\qquad
    S(A,h;c)=\sum_{s\bmod c}^{*}e_c(A\bar s+hs).
$$
首次 Poisson 的两个频率以 $u,v$ 表示。因 $(m,C)=1$ 等价于 $(m,rq_i)=1$ 同时成立，两相位之差精确等于 $e_C(a\Delta\overline m)$，不要求 $r,q_1,q_2$ 两两互素。对 $m$ 模 $C$ 作 Poisson，得到平方后的上界，除去 $X^{o(1)}$ 为
$$
 \frac1{RQ^2}\sum_{r,q_1,q_2}\frac1C
   \sum_{|h|\le J}|\widehat w(hM/C)|
     \left|\sum_{u,v}v_{r,q_1,u}\overline{v_{r,q_2,v}}
                               S(a\Delta,h;C)\right| .          \tag{Q2}
$$
$h$ 尾部任意省幂。这里一直保留两枚频率的和。

$h=0$ 时首先取 $\Delta=0$。按相等整数积计数，$(q_1,q_2,u,v)$ 的组数 $\ll KQX^{o(1)}$，归一化后 $\ll K/Q$。余下用 Ramanujan 界
$$
  |S(a\Delta,0;C)|/C\le (a\Delta,C)/C
       \ll (a,C) K/(RQ).
$$
按整数积聚类，$\sum_{r,q_1,q_2}(a,rq_1q_2)\ll X^{o(1)} RQ^2$，故这一部分 $\ll X^{o(1)}K^3/(RQ)$。以上即 (Q1) 前两项，带 $X^{O(\epsilon)}$ 损失。

对 $h\ne0$ 允许 $\Delta=0$ 继续在内，定义
$$
  Z_h=C^{-1/2}K^{-2}\sum_{u,v}f_u g_v\, S(a\Delta,h;C),
       \qquad |f_u|,|g_v|\le1 .
$$
只需在 $1\le h\le J$ 证明
$$
 \frac1{RQ^2}\sum_{r,q_1,q_2}\frac1J\sum_{h=1}^{\lfloor J\rfloor}|Z_h|
 \ll X^{o(1)}
 \left(K^{-1/4}+\left(\frac{\sqrt R}{J}\right)^{1/4}
                           +R^{-1/10}\right).                  \tag{Q3}
$$
负频率同理。即使 $f,g$ 依赖于 $r,q_1,q_2,h$，此界仍成立。乘回 $K^2J/\sqrt{RQ^2}=X^{\beta+3\epsilon}$，即得 (Q1)。若 $J\le\sqrt R$ 直接用普通 Weil 界和 $\sum_{h\le J}(h,C)^{1/2}\ll J\tau(C)$。

## 3　分离互素部分及低秩矩阵

固定 $q_1,q_2$，写 $g_0=(q_1,q_2)$，把 $r=PW$ 分成两部分。$P$ 是恰好一次整除 $r$ 且不整除 $2a q_1q_2$ 的素数之积。于是 $P$ 无平方因子，$C=P L$，$L=Wq_1q_2$，$(P,L)=1$。有
$$
 \sum_{W\le 2R}^{*}W^{-1/2}\ll X^{o(1)},\qquad
 \sum_{r\sim R}\sqrt W\ll R X^{o(1)}.                           \tag{Q4}
$$
第一式星号表示所有允许的 $W$。其不整除 $2a q_1q_2$ 的素因子必须有至少二次方，二次方以上的 Euler 乘积为 $\prod_{p\le2R}(1+O(1/p))=X^{o(1)}$。对整除 $2a q_1q_2$ 的素因子允许一次方，乘积至多固定常数的 $\omega(2a q_1q_2)$ 次幂。第二式按每个 $W$ 至多 $2R/W$ 个 $P$ 即得。对 $W>R^{1/5}$ 用普通 Weil 界和正频率的公因子均值，由 (Q4) 得总贡献 $\ll R^{-1/10}X^{o(1)}$。

余下 $W\le R^{1/5}$。分 $\delta=(h,P)$，写 $h=\delta l,\ F=P/\delta$，有 $(l,F)=1$。$L,\delta,F$ 两两互素。记归一和为 $\mathcal S_c=S(\cdot,\cdot;c)/\sqrt c$。CRT 给
$$
  C^{-1/2} S(a\Delta,h;C)
     =\prod_{c\in\{L,\delta,F\}}
      \mathcal S_c(\lambda_c a\Delta,\lambda_c h),\qquad
       \lambda_c=\overline{C/c}\pmod c .                       \tag{Q5}
$$
为 1 的模数直接略去。$\delta$ 部分展开为不超过 $\delta$ 个加性字符，每个带 $\delta^{-1/2}$，且 $e_\delta(\lambda_\delta a\Delta\bar s)$ 精确分离为 $u,v$ 两列的乘积，故只花 $\sqrt\delta$。

$L$ 部分记为矩阵 $B(u,v)$。其秩至多 $Wg_0$。确实，若 $p^w\parallel W,p^b\parallel q_1,p^c\parallel q_2$，$b\ge c$，则局部因子只通过 $v\bmod p^{w+c}$ 依赖 $v$，因为 $v$ 的系数是 $q_1$ 的倍数，局部模数为 $p^{w+b+c}$。若 $b<c$ 对调两列。各局部矩阵逐项相乘，秩至多局部秩的积。于是普通 Weil 给
$$
 \operatorname{rank}(B)\le Wg_0,\qquad
 \|B\|_{\rm HS}\ll X^{o(1)}K(l,L)^{1/2}.                       \tag{Q6}
$$
其中 $(h,L)=(l,L)$。乘上 $f_u g_v$ 和 $\delta$ 部分的分离字符不增这两界。

$F$ 部分记为矩阵 $A_l(u,v)$。设 $\|A\|_{S_4}^4=\operatorname{tr}((AA^*)^2)$，$D_l=K^{-4}\|A_l\|_{S_4}^4\ge0$。矩阵对偶和奇异值的 Cauchy 不等式给
$$
 \left|\sum_{u,v}B(u,v)A_l(u,v)\right|
 \le \|B\|_*\|A_l\|_{\rm op}
 \le \sqrt{\operatorname{rank}(B)}\,\|B\|_{\rm HS}\|A_l\|_{S_4}.
$$
$\|\cdot\|_*$ 表示奇异值之和。乘回 $\sqrt\delta$，对 $l$ 用指数 $4/3,4$ 的 Hölder，并用 $\sum_{l\le Y}(l,L)^{2/3}\le Y\tau(L)$。得到
$$
 \frac1J\sum_{h\le J}|Z_h|
 \ll X^{o(1)}\sqrt{Wg_0}
 \sum_{\delta\mid P,\ \delta\le J}\delta^{-1/2}
    \left(\frac1Y\sum_{\substack{l\le Y\\(l,F)=1}}D_l\right)^{1/4},
       \qquad Y=J/\delta .                                      \tag{Q7}
$$
上述所有 $h,l$ 从 1 起算。

## 4　四个角上的和

展开 $D_l$，四个角由 $(u_i,v_j)$ 确定，$i,j=1,2$。置
$$
 z_{ij}=u_iq_2-v_jq_1,\qquad
 D=\prod_{\alpha}z_\alpha\prod_{\alpha<\gamma}(z_\alpha-z_\gamma),
$$
$\alpha,\gamma$ 遍历四个角。这里 $D$ 是普通整数，与 $r$ 无关。$D=0$ 最多 $O(K^3)$ 个四元组，因为每个因子都是非恒零线性式。$l$ 与 $F$ 互素时每个角上的值 $\ll X^{o(1)}$，故这些四元组在 (Q7) 的括号内至多贡献 $X^{o(1)}/K$。

若 $D\ne0$，固定素数 $p\mid F$。在 $p$ 处 $h=\delta l$ 是单位，故 $A_l$ 的局部因子变成
$$
 \mathrm{Kl}_2(c_p z_{ij} l;p),\qquad
   c_p=a\delta\,\overline{C/p}^{\,2}\not\equiv0\pmod p,
 \qquad \mathrm{Kl}_2(b;p)=p^{-1/2}S(b,1;p).
$$
这里对整个 $C$ 直接作 CRT，$c_p$ 与角无关。二阶 Kloosterman 和为实数，展开迹时共轭无影响。若 $p\nmid D$，四个伸缩 $l\mapsto c_p z_{ij}l$ 非零且互异。由 [FKM 推论 3.3](https://arxiv.org/pdf/1405.2293#page=18) 取秩 2 和四个变换，任何局部加性扭曲的完全和均为 $O(\sqrt p)$，包括零扭曲。去掉 $l=0$ 只改 $O(1)$。若 $p\mid D$，用 $O(p)$。

按 CRT 相乘，对模 $F$ 的任意加性扭曲，限制 $(l,F)=1$ 后的完全相关和至多 $X^{o(1)}\sqrt{F(F,D)}$。因 $F$ 无平方因子，所有局部常数之积是 $X^{o(1)}$。区间 $[1,Y]$ 先分完整周期再对零头作 Fourier 完备化，除以 $Y$ 得
$$
 X^{o(1)}\left(F^{-1/2}+\frac{\sqrt F}Y\right)\sqrt{(F,D)}.
$$
$F=1$ 同样成立。合并四元组，记
$$
 U(P)=K^{-4}\sum_{u_1,u_2,v_1,v_2:\ D\ne0}\sqrt{(P,D)} .
$$
因 $F=P/\delta$ 和 $Y=J/\delta$，(Q7) 的括号至多
$$
 X^{o(1)}\left[K^{-1}+
       \sqrt\delta\left(P^{-1/2}+\frac{\sqrt P}{J}\right)U(P)\right].
$$
外层的 $\delta^{-1/2}$ 足够吸收四次根后的 $\delta^{1/8}$，约数个数是 $X^{o(1)}$。所以
$$
 \frac1J\sum_{h\le J}|Z_h|
  \ll X^{o(1)}\sqrt{Wg_0}
     \left[K^{-1/4}
       +\left(R^{-1/10}+(\sqrt R/J)^{1/4}\right)U(P)^{1/4}\right]. \tag{Q8}
$$
此处用 $P\gg R^{4/5}$。

## 5　对原始模数平均

仍固定 $q_1,q_2$。每个 $D\ne0$ 满足 $|D|\le X^{O(1)}$。对任意 $W$ 先放宽 $P$ 的条件，有
$$
 \sum_{P\le2R/W}\sqrt{(P,D)}
 \le \sum_{s\mid D}\sqrt{s}\left\lfloor\frac{2R}{Ws}\right\rfloor
 \ll (R/W)X^{o(1)}.
$$
故 $\sum_{P\sim R/W}U(P)\ll (R/W)X^{o(1)}$，换成 $U(P)^{1/4}$ 也成立。按 (Q8) 求和，每个 $W$ 的归一化代价至多 $\sqrt{g_0/W}$，由 (Q4) 可求和。最后
$$
 Q^{-2}\sum_{q_1,q_2\sim Q}(q_1,q_2)^{1/2}
    \le 4\sum_{g=1}^\infty g^{-3/2}\ll1.
$$
连同 $W>R^{1/5}$ 的估计，这就给出 (Q3)。整个证明只要求给定 $r,q$ 的两列 $u,v$ 权可以分离，故 $b_{r,q}$ 任意。

## 6　同 X89 公因子处理对接

反射和若原来允许 $(m,rq)>1$，先按 $g_1=(m,r),g_2=(m/g_1,q),g=g_1g_2\mid a$ 分组。令
$$
  m=g m',\quad r=g_1 r',\quad q=g_2 q',\quad a=g a',
$$
则 $(m',r'q')=1$，另有 $(r',g_2)=1$ 留在联合模权中。新尺度为 $X'=X/g,M'=M/g,R'=R/g_1,Q'=Q/g_2$，$T$ 不变，主项正是 $Tg/(rq)$。若 $g\le X^\eta$ 且 (Q1) 的指数严格有余量，取足够小的 $\eta>0$，各指数连续，仍有固定幂节省。

在原始反射内窗 $0<mn<a$、$a\asymp X$，若 $g>X^\eta$，真实行有 $g\mid mn$ 且 $g\mid a$。每个 $g$ 给 $O((X/g)X^{o(1)})$ 行，$mn$ 与非零的 $a-mn$ 均只能有 $X^{o(1)}$ 种因子分法。主项也可直接按 $g_1,g_2$ 拆开，由正倍数计数得 $\ll X^{1+o(1)}/g$。两种损失都可按 $g\mid a$ 求和。若不使用内窗，另计 $mn=a$，至多 $X^{x+o(1)}$。这只在 $x<1$ 时使用。

以短核 $B,s$ 改为 $Bmn\equiv a\bmod rqs$ 且 $(a,rq)=1$，可按 PAIR §5 取 $c=(Bm,s),h=(a/c,s/c)$， $m'=Bm/c,n'=n/h,r'=rs/(ch),a'=a/(ch)$。先处理 $c\nmid a$ 的无解情形，余下在新盒上套用 (Q1)。任意联合权允许把 $r'$ 的整除限制留在外层，短核总长度按 (Q1) 的严格余量缩小。

## 7　改善到 $Q\ge R$ 时的 $x<.520$，容许任意整数模

[推过] 当 $Q\gg R$，只需 $j>0$，可把 (Q1) 中的 $\sigma$ 换为
$$
             \boxed{\sigma_q=\min\{k/4,d/4\}.}                  \tag{Q9}
$$
这里用到四个角求和后得到的迹非负。把两枚 $q$ 同时延长到完整剩余系，沿二维线性解空间的射影方向直接求和。特别地，$d=x/2$ 时需要
$$
 \frac{11x}4-1-t < \min\{(x-t)/4,x/8\}
 \ \Longleftrightarrow\
 x<\min\{(4+3t)/10,\ 8(1+t)/21\}.
$$
$t=2/5$ 时右侧为 $13/25=.520$。$x=.519,d=.2595$ 的平方余量为 $.0025$，而 $.520$ 时等号。一般 $Q<R$ 也可把新节省降为 $\sigma_q-(2d-x)_+/2$。选两法中较大的非负节省。

### 7.1　素幂分离

逐个把 $p^\nu\parallel r$ **整个素幂**分给满足条件的第一组
$$
 A:\ p\mid 2a,\qquad B:\ p\mid q_1q_2,\qquad
 H:\ p\mid h,\qquad G:\ \text{其余}.
$$
写 $G=F V$，其中 $F$ 收纳恰一次的素数，$V$ 收纳指数至少为二的素幂。五个整数 $A,B,H,F,V$ 两两互素，积为 $r$。令 $L=ABq_1q_2$，则 $C=LHG$ 且这三者两两互素。记 $b=\operatorname{rad}(B)$，$\rho=\operatorname{rad}(H)$。

对 $L$ 仍有 (Q6)，秩至多 $ABg_0$，Hilbert–Schmidt 范数至多 $K(h,L)^{1/2} X^{o(1)}$。对 $H$ 部分展开加性字符花 $\sqrt H$，此时 $e_H(\lambda_H hs)$ 只依赖外参。以 $G$ 部分为矩阵 $\mathcal A(q_1,q_2,h)$，仍令
$$
  D(q_1,q_2,h)=K^{-4}\|\mathcal A(q_1,q_2,h)\|_{S_4}^4\ge0.
$$
故 $|Z_h|\ll X^{o(1)}\sqrt{ABH g_0}\,(h,L)^{1/2}D(q_1,q_2,h)^{1/4}$。

先固定 $r$ 及一种分组。在实际的 $(q_1,q_2,h)$ 上取平均，记 $\mathbb E$ 为以 $Q^2 J$ 归一的和，不随限制重定分母。令 $\mathcal I$ 表示满足该分组的条件。按 $4/3,4$ 用 Hölder，得到
$$
 \mathbb E\,1_{\mathcal I}|Z_h|
 \ll X^{o(1)}\sqrt{ABH}
  \left(\mathbb E\,1_{\mathcal I}g_0^{2/3}(h,L)^{2/3}\right)^{3/4}
  \left(\mathbb E\,1_{\mathcal I}D(q_1,q_2,h)\right)^{1/4}.         \tag{Q10}
$$
第一括号至多 $X^{o(1)}/(b\rho)$。确实，$\rho\mid h$ 且 $(\rho,L)=1$，对 $h$ 求和花 $\tau(L)/\rho$。又 $b\mid q_1q_2$，将 $b=b_1b_2$ 分给 $q_1,q_2$，因 $b$ 无平方因子两者互素。对 $g_0$ 枚举公约数 $s$，
$$
 Q^{-2}\sum_{q_1,q_2:\, b\mid q_1q_2}g_0^{2/3}
 \ll \sum_{b_1b_2=b}\sum_{s\ge1}
      \frac{s^{2/3}}{[b_1,s]_{\rm lcm}[b_2,s]_{\rm lcm}}
 \ll \frac{\tau(b)}{b}\sum_{s\ge1}\frac{(b,s)}{s^{4/3}}
 \ll X^{o(1)}/b .
$$
最后用 $\sum_{e\mid b} e^{-1/3}\le\tau(b)$。

### 7.2　两枚模因子的像

在第二括号里只留下 $\rho\mid h,(h,G)=1$ 与 $(q_1q_2,G)=1$。由 $D\ge0$ 可以放宽。固定 $h$，在模 $G$ 上取
$$
 c=a h\,\overline{r/G}^{\,2},\qquad
 y_1=c\,\overline{q_1^2q_2},\qquad y_2=c\,\overline{q_1q_2^2}.
$$
三个都是单位。因 $G$ 模下 $h$ 可逆，
$$
   \mathcal A(u,v)=G^{-1/2} S(y_1u-y_2v,1;G).
$$
$(q_1,q_2)\mapsto(y_1,y_2)$ 在模 $G$ 的单位群平方上的纤维至多 $3^{\omega(G)}$。因为 $y_2/y_1=q_1/q_2$ 决定输入的比，再解一个单位立方根。奇素幂的单位群为循环群。每个剩余类有 $O(1+Q/G)$ 个原始整数。利用 $D\ge0$，以全部 $y_1,y_2$ 单位对的平均替代原来的 $Q^{-2}$ 平均，代价至多 $X^{o(1)}(1+R/Q)^2$。这一变换允许任意原始 $q$ 系数，因为 (Q10) 已经消去了系数。

此处还有第二次放大。定义任意 $y_1,y_2\bmod G$ 上的矩阵为 $G^{-1/2} S(y_1u-y_2v,1;G)$，定义仍有 $D\ge0$。因此能把输出端的单位对扩为全部剩余对，再展开四阶迹。下面仅用普通 Weil 界和有限群正交性。

令 $D_0=(u_1-u_2)(v_1-v_2)$，$D_0=0$ 的四元组至多 $O(K^3)$。对 $D_0\ne0$，在 $p\mid F$ 的局部，两枚 $y$ 可同时乘以 $\overline{G/p}^{\,2}$ 而不改均值。故需估计
$$
       \frac1{p^2}\sum_{y_1,y_2\bmod p}
          \prod_{i,j=1}^2\mathrm{Kl}_2(y_1u_i-y_2v_j;p).          \tag{Q13}
$$
$S(z,1;p)$ 为实数，故共轭无影响。若 $p\mid D_0$ 用平凡界。若 $p\nmid D_0$，展开
$$
 \mathrm{Kl}_2(z;p)=p^{-1/2}\sum_{s\ne0} e_p(zs+1/s).
$$
由两次加法正交，(Q13) 等于
$$
 p^{-2}\!\sum_{\substack{s_{ij}\ne0\\
       \sum_{i,j}u_i s_{ij}=\sum_{i,j}v_j s_{ij}=0}}
                       e_p\!\left(\sum_{i,j}1/s_{ij}\right).
$$
写 $w=\sum_{i,j}s_{ij}$，$z=s_{11}$，$U=u_2/(u_2-u_1)$，$V'=v_2/(v_2-v_1)$。两条线性方程的全部解为
$$
   (s_{11},s_{12},s_{21},s_{22})
       =(z,Uw-z,V'w-z,(1-U-V')w+z).
$$
把四个倒数之和通分，分子为
$$
     Uw(V'w-z)((1-U-V')w+z)+(1-U)wz(Uw-z).
$$
其中 $wz^2$ 的系数恒为 $-1$。所以在 $\mathbf P^1(\mathbf F_p)$ 上至多三条方向令分子为零。某个坐标为零的方向整条略去。其余每条方向沿共同标量 $\lambda\in\mathbf F_p^\times$ 求和，结果为 $p-1$ 或 $-1$，前者只出现在上述至多三条方向。因此 (Q13) 为 $O(1/p)$，包括输入中有 $u_i\equiv0$ 或 $v_j\equiv0$ 的情形。

若 $p^\nu\parallel V$，第二个 Kloosterman 参数仍为单位，归一 Weil 界给 $O((\nu+1)^4)$。完整平均按 CRT 相乘，故
$$
 \mathbb E\,1_{\mathcal I}D(q_1,q_2,h)
 \ll \frac{X^{o(1)}}\rho (1+R/Q)^2\left[K^{-1}+F^{-1}U_0(F)\right],
 \quad U_0(F)=K^{-4}\sum_{D_0\ne0}(F,D_0).                       \tag{Q11}
$$
这里的 $1/\rho$ 来自 $h$ 的倍数计数。$F=1$ 或 $G=1$ 时平凡界已够。代回 (Q10) 得
$$
 \mathbb E\,1_{\mathcal I}|Z_h|
 \ll X^{o(1)}(1+R/Q)^{1/2}
    \frac{\sqrt{ABH}}{b^{3/4}\rho}
    \left[K^{-1/4}+F^{-1/4}U_0(F)^{1/4}\right].                \tag{Q12}
$$

### 7.3　全部模数的求和

固定 $A,B,H,V$ 后，$F\asymp R/(ABHV)$。由 $\sum_{F\le Y}(F,D_0)\le Y\tau(|D_0|)$ 对每个 $D_0\ne0$ 成立，
$$
       \sum_{F\sim R/(ABHV)}\left(1+U_0(F)^{1/4}\right)
         \ll \frac R{ABHV} X^{o(1)}
$$
对非空的盒成立。把 (Q12) 的 $F^{-1/4}$ 换成 $O(R^{-1/4}(ABHV)^{1/4})$，对 $K^{-1/4}$ 也放大 $(ABHV)^{1/4}$。对 $r$ 求和并除以 $R$ 后，只需下列四个级数
$$
 \sum_{A\mid(2|a|)^\infty} A^{-1/4},\quad
 \sum_{B\le 2R}\frac{B^{-1/4}}{\operatorname{rad}(B)^{3/4}},\quad
 \sum_{H\ge1}\frac{H^{-1/4}}{\operatorname{rad}(H)},\quad
 \sum_{V\ \mathrm{squarefull}} V^{-3/4}.
$$
第一个为 $X^{o(1)}$。其余三个 Euler 乘积的首个非恒定项分别为 $p^{-1},p^{-5/4},p^{-3/2}$。第二个级数对 $B\le2R$ 截断，损失 $X^{o(1)}$。后两个收敛。由此证明
$$
 \frac1{RQ^2J}\sum_{r,q_1,q_2,\,1\le h\le J}|Z_h|
 \ll X^{o(1)}(1+R/Q)^{1/2}(K^{-1/4}+R^{-1/4}).
$$
这即 (Q9) 和不等长时的延伸。

## 8　复算与前例

[数值] 运行 `python3 -B quad_check.py`，结果见 [quad_checks.json](quad_checks.json)。

* §2–4 在 770 组分解中核对 302160 个整相位，含 $(q_1,q_2)>1$ 的 440 组和 $(r,q_1q_2)>1$ 的 460 组。坏模低秩矩阵在含对应单位根的有限域逐个算秩，365 组秩上界小于矩阵维数，其中 55 组达到秩上界。
* §7 的 (Q13) 在 $p=3,5,7,11,13$ 各取 $u_1-u_2=v_1-v_2=1$。这覆盖所有两差均非零的情况，因为可分别缩放两枚 $y$。共 373 组四元组、46309 个输出对。直接在 $\mathbb Z[X]/(1+\cdots+X^{p-1})$ 算四个和的乘积并求和，与射影计数完全相同。对 18 个奇数模、37920 对输入单位测试立方映射，包括 $27,63,81,91,105,125$，最大纤维为 9。
* (Q9) 在 $(x,d,t)=(.510,.250,.400),(.510,.260,.400),(.519,.2595,.400)$ 的平方余量分别为 $9/400,9/400,1/400$。$(.520,.260,.400)$ 为等号，$(.521,.2605,.400)$ 余量为 $-1/400$。

[前例] §4 的相关和是 [FKM 推论 3.3](https://arxiv.org/pdf/1405.2293#page=18) 的直接输入。§7 的齐次三次式是四个倒数之和通分得到的 Cayley 三次曲面在一条直线上的限制。[Ebadi, 2610.04099, §1.2](https://arxiv.org/pdf/2610.04099#page=5) 同样把四重乘积、有限群正交和射影方向联系起来，处理一个线性条件下的平面截面。这里用两条齐次线性约束，限制到直线后 $wz^2$ 的系数固定，直接数根即够。可继续核对的贡献是把两枚模因子的完整平均、正的四阶迹、低秩坏模和联合权的分布区间接在一起。资料与题录见 [前例记录](../../x/kg/surveys/X93-price.json)。

## 9　把 $h$ 也放进像，允许 $Q<R$

[推过] 用 [Cochrane–Shi 定理 1](https://www.math.ksu.edu/~cochrane/research/xyequvmodm.pdf#page=2) 的非主乘法特征四次矩，改进 §7 的不等长情形。记 $m_*=\min\{x-t,d\}$。当 $j>0$，(Q1) 可用
$$
 \boxed{\sigma_{\rm mix}
 =\min\left\{\frac{m_*}4,\
     \frac{m_*+2(x-d)+\min(j,d)-2d}{8}\right\}.                 \tag{Q14}
$$
在 $x-t\le d,\ 0<j\le d$ 的区间，$\beta<\sigma_{\rm mix}$ 等价于
$$
        11x-2d<4+3t,\qquad 19x+d<7+8t.
$$
两者同时有解要求 $49x<18+19t$。当 $t=.4$，从下方可逼近 $128/245=.522448979\ldots$，此时 $d$ 逼近 $67/245$。例 $(.522,.273,.400)$，有 $k=.122,j=.171,\beta=.0295,\sigma_{\rm mix}=.0305$，平方余量 $.001$。

### 9.1　模像的重数

沿用 §7。(Q10) 第一括号不变。第二括号仍只留 $\rho\mid h$ 及 $(hq_1q_2,G)=1$。置 $h=\rho l$，$Y=J/\rho$。非空时 $Y\ge1$。因 $(\rho,G)=1$，两枚输出的共同单位常数可合进坐标，只须研究
$$
        (q_1,q_2,l)\mapsto
        (l\overline{q_1^2q_2},\ l\overline{q_1q_2^2})
                                 \quad\bmod G .
$$
先假设 $Q,Y\le G$。写 $\Phi=\varphi(G)$，$M(y_1,y_2)$ 为单位对上的像重数，$T_0=Q^2Y$。存在分解 $M=M_0+M_1$ 满足
$$
  \|M_0\|_\infty\ll X^{o(1)}T_0/G^2,\qquad
          \sum_{y_1,y_2}|M_1(y_1,y_2)|^2\ll X^{o(1)}T_0.          \tag{Q15}
$$
证明如下。写 $S_Q(\alpha)=\sum_{q\sim Q}\alpha(q)$，$S_Y(\zeta)=\sum_{1\le l\le Y}\zeta(l)$。模 $G$ 的乘法特征 $\chi,\psi$ 变换给出的频谱，取共轭约定之一，为
$$
  \overline{S_Q(\alpha)S_Q(\gamma)}\, S_Y(\zeta),
  \qquad
  \alpha=\chi^2\psi,\quad\gamma=\chi\psi^2,\quad
  \zeta=\chi\psi,\quad \alpha\gamma=\zeta^3.
$$
每个满足末式的三元组唯一确定 $\chi=\alpha/\zeta,\psi=\gamma/\zeta$。把 $\alpha=\gamma=1$ 的全部频率归入 $M_0$，其中有 $\zeta^3=1$ 的非主频率。它们总共至多 $3^{\omega(G)}$ 个，每项由平凡上界除以 $\Phi^2$ 即满足 (Q15) 第一式。

余下用 Parseval。对任意 $1\le D\le G$ 的区间特征和，[Cochrane–Shi 定理 1](https://www.math.ksu.edu/~cochrane/research/xyequvmodm.pdf#page=2) 给
$$
    \sum_{\alpha\ne1}|S_D(\alpha)|^4\ll \Phi D^2 X^{o(1)} .
$$
当 $\alpha,\gamma$ 均非主时，给定 $\zeta$，$\gamma=\zeta^3/\alpha$ 为一一对应。对 $\alpha$ 用 Cauchy 得
$$
     \sum_{\alpha\gamma=\zeta^3\atop\alpha,\gamma\ne1}
             |S_Q(\alpha)S_Q(\gamma)|^2 \ll \Phi Q^2 X^{o(1)}.
$$
再用 $\sum_{\zeta}|S_Y(\zeta)|^2\le\Phi Y$，除以 $\Phi^2$ 得所需。若恰有一枚主特征，只看 $\alpha=1$。此时 $\gamma=\zeta^3\ne1$，故 $\zeta\ne1$。立方映射至多 $3^{\omega(G)}$ 对一，对两枚非主和再用 Cauchy，
$$
 \Phi^{-2}Q^2\sum_{\zeta^3\ne1}|S_Q(\zeta^3) S_Y(\zeta)|^2
 \ll X^{o(1)} Q^3 Y/\Phi
 \ll X^{o(1)} Q^2Y .
$$
此即第二式。$G=1$ 可直接用平凡界。

### 9.2　回到四阶迹

由 §7 的完整平均，记 $D_* = K^{-1}+F^{-1}U_0(F)$，则 $\sum_{y_1,y_2} D(y_1,y_2)\ll X^{o(1)}G^2 D_*$，这里 $D$ 是四阶迹的归一值。由普通 Weil 界，每项 $0\le D\le X^{o(1)}$，故二次和也同阶有界。先乘 $M_0$，再对 $M_1$ 用 Cauchy，得
$$
  T_0^{-1}\sum_{y_1,y_2} M(y_1,y_2)D(y_1,y_2)
   \ll X^{o(1)}\left[D_*+\left(\frac{G^2}{Q^2Y}D_*\right)^{1/2}\right].
$$
$Q\ge G$ 时 §7 直接用完整平均，仅需第一项。$Q<G$ 且 $Y>G$ 时，因 $D\ge0$，将 $l$ 区间放大成整数个完整周期，代价至多 2，按 $Y=G$ 处理。于是对 (Q10) 第二括号总有
$$
 \mathbb E\,1_{\mathcal I}D(q_1,q_2,h)
 \ll \frac{X^{o(1)}}{\rho}
 \left[D_*+\left(\left(\frac{R^2\rho}{Q^2J}
                                  +\frac{R}{Q^2}\right)D_*\right)^{1/2}\right].
$$
第一项按 §7.3 求和。第二项开四次根，(Q10) 外的系数至多
$$
 \frac{\sqrt{ABH}}{b^{3/4}\rho^{7/8}}
       \left(\frac{R^2}{Q^2J}+\frac R{Q^2}\right)^{1/8}
       \left(K^{-1/8}+F^{-1/8}U_0(F)^{1/8}\right)X^{o(1)} .
$$
对 $F$ 用 §7.3 同样的公因子平均。对 $A,B,H,V$ 的级数依次为
$$
 \sum_{A\mid (2|a|)^\infty}A^{-3/8},\qquad
 \sum_B B^{-3/8}\operatorname{rad}(B)^{-3/4},\qquad
 \sum_H H^{-3/8}\operatorname{rad}(H)^{-7/8},\qquad
 \sum_{V\ \mathrm{squarefull}}V^{-7/8}.
$$
首项 $X^{o(1)}$，后面三项收敛。故最终平均至多
$$
 X^{o(1)}\left[
    K^{-1/4}+R^{-1/4}
      +\left(\frac{R^2}{Q^2J}+\frac R{Q^2}\right)^{1/8}
                  (K^{-1/8}+R^{-1/8})\right].
$$
代入即为 (Q14)。

[数值] 同一程序另枚举 180 组模长和盒长，共 1054453 个 $(q_1,q_2,l)$。由共同伸缩 $(s q_1,s q_2,s^3 l)$ 独立核对像重数的平方和，再按 $y_1y_2$ 的立方陪集核对 (Q15) 的投影。144 组有非平凡三次特征，其中 92 组的 $M_0$ 确实不为常数。$(.5224,.2734,.4)$ 的平方余量为 $1/10000$，$(128/245,67/245,2/5)$ 恰为等号，$(.523,.274,.4)$ 为 $-11/8000$。

## 10　改用四阶迹的二次矩

[推过] §9 在 $M_1$ 上使用了 $\sum D^2\ll X^{o(1)}\sum D$。利用 [FKM 推论 3.3](https://arxiv.org/pdf/1405.2293#page=18) 的八因子情形改进这一步，(Q14) 可另取
$$
   \boxed{\sigma_8=
    \min\left\{\frac{m_*}4,\
       \frac{\min(2k,d/2)+2(x-d)+\min(j,d)-2d}{8}\right\}.}      \tag{Q16}
$$
在 $d/4\le k\le d,\ 0<j\le d$ 的区间，$\beta<\sigma_8$ 等价于
$$
         11x-2d<4+3t,\qquad 40x+d<14+18t.
$$
两者合给 $91x<32+39t$。在 $t=.4$，从下逼近 $x=34/65$ 时 $d$ 逼近 $18/65$。取 $(.523,.277,.400)$ 有 $k=.123,j=.169,\beta=.0305,\sigma_8=.0306875$，平方余量 $3/16000$。

以下证明所需的完整平均。$D$ 仍是 §7 的四阶迹，求和仅遍历单位对。展开 $D^2$，共有两个四边形，八个角的系数对分别为
$$
   (u_i,v_j),\quad i,j\in\{1,2\},\qquad
   (u_i,v_j),\quad i,j\in\{3,4\}.
$$
若所有整数系数对的重数均为偶数，则这样的八元组只有 $O(K^6)$ 个。确实，若第一个四边形有行或列相同，四个角各按偶次出现，第二个也须有行或列相同，两边各 $O(K^3)$。若第一个非退化，则第二个必须四个角完全相同，只余行列顺序选择，共 $O(K^4)$。

对余下的八元组记非零整数
$$
  D_8=\prod_{i=1}^4 u_i v_i
    \prod_{\substack{i<i'\\u_i\ne u_{i'}}}(u_i-u_{i'})
    \prod_{\substack{j<j'\\v_j\ne v_{j'}}}(v_j-v_{j'}).
$$
对 $p\mid F,\ p\nmid D_8$，把 $\lambda=y_2/y_1$ 固定。不同的整数系数对给出不同的模 $p$ 一次多项式 $u_i-\lambda v_j$。至多排除 $8+\binom82$ 个 $\lambda$ 后，这些不同多项式的取值互异且非零。因此至少一个伸缩在八个角中具有奇数重数。对 $y_1$ 求和用 FKM 推论 3.3，秩为 2，伸缩有八个，扭曲为零。局部平均为 $O(p^{-1/2})$，被排除的 $\lambda$ 贡献 $O(p^{-1})$。若 $p\mid D_8$ 或 $p^\nu\parallel V$，用平凡归一 Weil 界。由 CRT 得
$$
 \Phi^{-2}\sum_{y_1,y_2}^{*} D(y_1,y_2)^2
  \ll X^{o(1)} \left[K^{-2}+F^{-1/2}U_8(F)\right],\qquad
 U_8(F)=K^{-8}\sum_{\text{余下八元组}}\sqrt{(F,D_8)}.
$$
对 $F$ 的平均如 §5 处理，所有 $D_8$ 均非零且大小 $X^{O(1)}$。

§9 的 $M_0$ 项保持不动。只在 $M_1$ 的 Cauchy 中把 $D_*$ 换成 $K^{-2}+F^{-1/2}U_8(F)$。§9.2 中对 $A,B,H,V$ 求和的四个级数仍够用，因为 $F^{-1/16}$ 带回的 $(ABHV)^{1/16}$ 比原先 $(ABHV)^{1/8}$ 小。最终平均上界为
$$
 X^{o(1)}\left[
    K^{-1/4}+R^{-1/4}
      +\left(\frac{R^2}{Q^2J}+\frac R{Q^2}\right)^{1/8}
                  (K^{-1/4}+R^{-1/16})\right].
$$
这就给出 (Q16)。

[数值] 对大小 $n=2,3,4$ 的频率集合，穷举 $72353$ 个八元组，逐项核验上述两类全偶退化。两类计数分别为 $(2n^3-n^2)^2$ 和 $4n^2(n-1)^2$。$(.523,.277,.400)$ 给 $3/16000$，$(34/65,18/65,2/5)$ 为零，$(.5231,.277,.400)$ 给 $-1/16000$。
