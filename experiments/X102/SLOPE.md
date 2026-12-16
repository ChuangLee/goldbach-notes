# 右导数和一枚窄带奇偶位

[B] [证过] 折线恒等式、真子列上的定量等价和条件结论。输入为 [X75 PAIRED](../X75/PAIRED.md) (1)、(2)、(13)、(14)，[X75 GATE](../X75/GATE.md) (5)，以及 [X75 CROSS](../X75/CROSS.md) §§1–3。[推过] §5 的原始整数窄带。

## 1　统一归一化

N 逐个取大偶数。取固定对称内窗 $I=1-I\subset(0,1)$，如 $[1/5,4/5]$，$L=\log N$，$S(N)$ 如 [NONEMPTY](NONEMPTY.md)。对平方自由 x 写 $t_i=\log p_i/\log x$，$s_J=\sum_{j\in J} t_j$，
$$
 Df(x)=\sum_J(-1)^{|J|} f(s_J),\qquad
 Vf(x)=\mu(x)Df(x)=D(f(1-s))(x),\quad P(x)=1_{\rm prime}.
$$
以下子列公式用
$$
 [X,Y]_N=\frac{L^2}{S(N)|I|N}
       \sum_{\substack{x+y=N,\ x/N\in I\\\mu^2(xy/(x,y))=1}}
                                              X(x)Y(y).
$$
求和条件等价于 x 和 y 各自平方自由，允许共素因子。任意无界偶数列可以按 PAIRED §6 细取子列，使下述折线、固定光滑核和 P 的配对都收敛。极限记 $[X,Y]$。设
$$
 A(T)=D(T-s)_+,\quad
 F(T)=[P,A(T)]-1,\quad g=[P,P],\quad \Delta=g-1 .
$$
$g$ 是有序素数对数目乘 $L^2/(S(N)|I|N)$ 的子列极限。以 $E$ 表示任一 $1/2<E<17/33$。已知
$$
 [A(T),A(U)]=1\quad(0<T,U\le E),\qquad
 F(T)=0\quad (0<T\le1/2).                                         \tag{1}
$$
对应 PAIRED、GATE 的变量 $v=1-2s$，这里的 $A(T)$ 是原来 $D_k (v-(1-2T))_+$ 的**一半**，故主项为一。PAIRED §6 的一致高频尾与固定频块连续性保证 $F(T)$ 在 $(0,E]$ 连续。对称窗使左右配对相同。以下等式均在真实子列上使用，不要求联合测度有密度。

## 2　严格只差一项

给 $0<h<E-1/2$，$T=1/2+h$，置
$$
 \begin{split}
 a_h(s)&=\frac{1}{2h}(T-s)_+
             -\frac{1/2-h}{h}(1/2-s)_+,\\
 f_h(s)&=s-a_h(1-s)=
  \begin{cases}
      s&0\le s\le1/2-h,\\
      \dfrac{1/2-h}h(1/2-s)&1/2-h<s<1/2,\\
      0&1/2\le s\le1 ,
  \end{cases}\\
 \Psi_h(s)&=(1-|s-1/2|/h)_+,\qquad B_h=V f_h.
 \end{split}
$$
因 $D(1-s)=P$，有 $P=Da_h+B_h$。$B_h(x)$ 逐项是 $\mu(m)f_h(\log e/\log x)$，只在 $em=x,\ 1<e<\sqrt x,\ m>\sqrt x$ 非零。$D\Psi_h$ 只见平方根上下 h 宽的带，且由互补对称性，在奇数层逐点为零。式 (1) 给出
$$
 [Da_h,Da_h]=1,\qquad [P,Da_h]=1+F(T)/(2h),\qquad
 [P,D\Psi_h]=F(T)/h.
$$
最后一式用 $h D\Psi_h=A(T)-2 A(1/2)+A(1-T)$。故有精确等式
$$
 \boxed{\quad
 g-1=[B_h,B_h]+\frac{F(1/2+h)}h
             =[B_h,B_h]+[P,D\Psi_h].
 \quad}                                                             \tag{2}
$$
所有项为原始加法配对。特别 $[B_h,B_h]$ 不是单整数均方，未由平方符号取得非负性。

**固定宽条件。** 若有固定 $h$、常数 $\eta\ge0,\ c>0$，对所有子列极限都有
$$
 [B_h,B_h]\ge-\eta,\qquad [P,D\Psi_h]\ge-1+\eta+c ,
$$
就有 $\liminf_N [P,P]_N\ge c$，从而每个充分大的偶数在 I 中有 $\gg_{I,c} NS(N)/L^2$ 个有序素数表示。证明为任取违反下界的偶数列，提取上述子列，代入 (2)。

**右导数条件。** 也可用同一个趋零序列 $h_j$。只要每个子列极限满足
$$
 \liminf_j [B_{h_j},B_{h_j}]\ge-\eta,\qquad
 \limsup_j F(1/2+h_j)/h_j\ge-1+\eta+c ,
$$
仍有同一结论。特别若右导数为零且 $\eta<1$ 即可用。先固定 j 再取真实极限，最后令 j 趋大。对两项只要能保证它们的和严格大于 $-1$ 也足够。PAIRED 给出的 $O(h^\sigma)$ 折点尺度尚不能在除以 h 后给出这些条件。

## 3　全部近半长的非空扭曲测试等价于一条斜率约束

取非负 $C^\infty$ 概率密度 w，紧支撑在 $(1/2,E)$，记
$$
 a_w(s)=(1-s)\int_s^1 w(v)dv,\qquad
 f_w(s)=s-a_w(1-s),\qquad B_w=Vf_w.
$$
$f_w$ 在 $[0,1-E]$ 为 s，且在 $1/2$ 之前的某点开始恒零。因此 $B_w$ 只用非空标记，Möbius 余项严格长过平方根固定幂。$Da_w$ 由折线积分 $\int a_w''(T)A(T)dT$ 得到，交换由 PAIRED 的一致绝对上界保证。$a_w''=2w-(1-s)w'$，$\int a_w''=1$。从 (1) 和 $P=Da_w+B_w$ 得
$$
 \begin{split}
 [B_w,B_w]&=\Delta-2\langle F+(1-T)F',w\rangle,\\
 [B_w,B_v]&=\tfrac12([B_w,B_w]+[B_v,B_v]).
 \end{split}                                                       \tag{3}
$$
导数在开区间 $(1/2,E)$ 上按分布理解。第二式说明整个反面权表可以由同核配对恢复。

若对所有 w 都有 $\alpha\le[B_w,B_w]\le\beta$，则
$$
       (\Delta-\beta)(T-1/2)\le F(T)\le
       (\Delta-\alpha)(T-1/2) \qquad(1/2<T<E).                       \tag{4}
$$
只给下界 $\alpha$ 时保留右侧不等式，只给上界 $\beta$ 时保留左侧不等式。确实 (3) 给 $\Delta-\beta\le2(F+(1-T)F')\le\Delta-\alpha$ 的分布序。利用
$$
       \left(\frac{F(T)}{1-T}\right)'
                    =\frac{F(T)+(1-T)F'(T)}{(1-T)^2}
$$
从半长起积分并用 $F(1/2)=0$ 即得 (4)。右端系数恰为一，没有随 E 恶化的常数。反过来若 $F(T)=\Delta(T-1/2)$，则 (3) 对一切 w、v 都为零。于是
$$
  [B_w,B_v]=0\ \text{对所有 }w,v
   \quad\Longleftrightarrow\quad
  F(T)=\Delta(T-1/2)\ \text{于 }1/2<T<E .                            \tag{5}
$$
这里的核族精确限定为上述 $f_w$。若给全体严格短于半长的非空扭曲对，其中特别含这一族，故右侧必要。

由 (4)，只要对每个真子列极限给 $\inf_w[B_w,B_w]\ge-\eta$，再给**任一** $1/2<T<E$ 的 $F(T)\ge(-1+\eta+c)(T-1/2)$，即可推出 $g\ge c$。T 可按子列选，c 和 $\eta$ 统一。若 $[B_w,B_w]=0$ 对所有 w 且右导数为零，就有 $g=1$。对照 [HALF](HALF.md) §3 的模型，$\Delta=-z$ 时 $F_z(T)-1=-z(T-1/2)_+$，恰满足 (5)，故由全部 [B,B] 为零本身不能推出右导数为零。HALF 使用 $F_z$ 表示未减一的配对，这里 F 已减一。


## 4　半长附近加一枚奇偶位，两个标记可同时非空

固定 §3 的一个 w，记 $B_*=B_w,\ f_*=f_w$。由 (1) 和 $a_w(1/2)=1/2$ 得 $[Da_w,D\Psi_h]=0$，事实上 $D\Psi_h$ 是三个折线系数和为零的组合。于是
$$
 [B_*,D\Psi_h]=[P,D\Psi_h],\qquad
 [B_h-B_*,B_h-B_*]=0.
$$
第二式直接把 $B_h-B_*=Da_w-Da_h$ 代回 (1)。因此
$$
 \boxed{\quad g=1+[B_*,\,2B_h-B_*+D\Psi_h]. \quad}                 \tag{6}
$$
$B_*$ 可以固定后让 h 任意小。平方自由 y 上，在 $em=y,\ s_e=\log e/\log y$ 的短一侧逐个取互补项，
$$
 D\Psi_h(y)=\sum_{\substack{em=y\\1<e<\sqrt y}}
       2\mu(m)1_{\mu(e)=\mu(m)}\Psi_h(s_e).
$$
在 $s<1/2$ 上 $\Psi_h(s)=2(s-f_h(s))$。故 (6) 第二端的完整系数为
$$
 \mu(m)\{2 f_h(s_e)-f_*(s_e)
                 +4\,1_{\mu(e)=\mu(m)}(s_e-f_h(s_e))\}.             \tag{7}
$$
只有 $1/2-h<s_e<1/2$ 需要这枚相等位。选 h 小于 $1/2-\sup\operatorname{supp} f_*$ 时，花括号处处非负。第一端余项幂严格大于 $1/2$ 一个固定量，第二端也严格长于平方根。两个标记均非空，两端只读合数。HALF 的反例表明若两端都只给非空短总长核，连同可积闭包仍有 $g=0$。式 (7) 在同一个平方根边界上只加一枚奇偶位便可恢复。这里的最少位数针对这个受限的总长读数族。

## 5　把这枚位收进随 N 收缩的带

本节改用未除以 L 的整数权和
$$
 \langle X,Y\rangle=\frac{1}{N|I|S(N)}
                 \sum_{x+y=N,\ x/N\in I} X(x)Y(y),
 \qquad G_N=\langle\Lambda,\Lambda\rangle .
$$
取 $1/2<q<17/33$，$Q=N^q$，$R=\sqrt N\exp(-(\log L)^3)$，
$z=L^{200}$，$R_z(n)=1_{P^-(n)>z}$。在平方自由 $n\asymp_I N$ 上令
$$
 \begin{aligned}
 U(n)&=R_z(n)\sum_{\substack{em=n\\m>Q}}\mu(m)\log e,\\
 W(n)&=R_z(n)\sum_{\substack{em=n\\1<e<\sqrt n}}
   \mu(m)\log e\big(1_{e\le R}+2\,1_{e>R}1_{\mu(e)=\mu(m)}\big).
 \end{aligned}
$$
非平方自由行取零。则
$$
             G_N=1+\langle U,2W-U\rangle+o(1).                    \tag{8}
$$
每个非零项有 $e>1$。$\mu(e)=\mu(m)$ 只需在 $R<e<\sqrt n$ 读，原始对数带宽不超过 $(\log L)^3$。在 $2W-U$ 中，剥去 $\mu(m)\log e$ 后，$m>Q$ 给系数一，$\sqrt n<m\le Q,\ e\le R$ 给二，$e>R$ 给零或四。这里不要求 $\sqrt n<m\le Q$ 再有固定幂余量。

**证明。** 在粗数上先保留普通 $\Lambda$。由互补因子配对和 $\Lambda(n)=\sum_{m\mid n}\mu(m)\log(n/m)$，
$$
 \begin{aligned}
 X(n)&=R_z(n)\Lambda(n)-U(n)
       =R_z(n)\sum_{m\mid n,\ m\le Q}\mu(m)\log(n/m),\\
 Y(n)&=R_z(n)\Lambda(n)-W(n)\\
     &=R_z(n)\sum_{m\mid n}\mu(m)
          \{(\log n-2\log m)_++1_{m\le R}\log m\}.
 \end{aligned}
$$
这些等式先在平方自由行用。可在校准时把 X 和 Y 按右式延到所有粗数。含 $p^2\mid n,\ p>z$ 的行数 $O(N/z+\sqrt N)$，各侧绝对值至多 $O(L\tau(n))$，Cauchy 和四次除数矩给 $o(N)$ 的未归一总误差。删粗筛内的素数幂也只付 $N^{1/2+o(1)}$。

所需校准为
$$
 \langle Y,\Lambda\rangle=1+o(1),\qquad
 \langle X,X\rangle=\langle Y,Y\rangle=\langle X,Y\rangle=1+o(1).
                                                                    \tag{9}
$$
首式中，Y 的折线给 2，由 PAIRED (13)–(14) 及其去粗筛结论。短截 $\log m$ 给 $-1$，由 CROSS §§2–3 的 $U=\sqrt N\exp(-(\log L)^3)$ 版本。该文 $\ell_n(m)=\tfrac12\log n-\log m$ 可直接改成 $\log m$，因为 $\sum\mu(m)/m$ 的常数项消失，$\sum\mu(m)\log m/m$ 的主项是 $-1$。

余三式把每个 X 当作系数 $\log n-\log m$，每个 Y 拆成系数 $\log n-2\log m$ 的移动半截和 $\log m$ 的短截。展开粗筛如 CROSS §2，截到 $\lceil\log L\rceil$ 个小素数之前，误差任意省对数，额外模数不超过 $\exp(O((\log L)^2))$。因保留 $R_z(m)$，小筛模和 m 的乘积唯一确定两者。全部模长都 $\le N^{q'}$，可固定 $q<q'<17/33$。固定截点用 GATE (6) 的双模主项，移动半截按 GATE §2 冻结 $\log n$ 和部分求和。也可在 $L^{-C}$ 相对宽度窗冻结整条正部，截点处的误差按正部函数的 Lipschitz 界逐除数支付，取足够大的 C。恢复 CRT 主项中小筛乘积的误差按 CROSS (6) 的绝对调和总量估计；其 Euler 积 (7) 的单端系数是 X 的 1 与 Y 的 $2-1$。这证明 (9)。

令 $V=R_z\Lambda$。由 (9)，$G_N=1+\langle W,W\rangle+o(1)$，且
$\langle W-U,W-U\rangle=\langle X-Y,X-Y\rangle=o(1)$。利用对称性相减即得 (8)。这里缩带的论证从实际整数粗筛和 BV 重新开始，没有把固定形状的极限交换成随 N 的宽度。

## 6　逐行反查和一份更短的校准式

置
$$
      Y_h=Da_h-\frac12D\Psi_h
           =\frac{(1+2h)A(1/2)-A(1/2-h)}{2h}.
$$
则 $2B_h+D\Psi_h=2(P-Y_h)$ 在每个平方自由整数上精确成立，而且 $Y_h$ 只用左半长和端点。故对固定 $h,w$，有限 N 时 (6) 的逐项版为
$$
 \begin{aligned}
 [P,P]_N={}&[B_*,2B_h-B_*+D\Psi_h]_N\\
   &+2[P,Y_h]_N-2[Da_w,Y_h]_N+[Da_w,Da_w]_N .
 \end{aligned}
$$
第二行只用可校准的三项，分别趋于 $2,-2,1$。同样的有限式中把 $P,Da_w,B_*,Y_h,2B_h+D\Psi_h$ 换成 $R_z\Lambda,X,U,Y,2W$，便得到 (8) 的粗筛平方自由行版本。

运行 `python3 -B slope_test.py --verify`，用 [nonempty.py](nonempty.py) 的同一套整数素数表，在 $N=8192,131072,200002,262144$ 上逐行核对 (2)、(6)、(7)、(8)，最大误差小于 $10^{-10}$。结果见 [slope_test.json](slope_test.json)。有限测试将 §3 的累计概率换为分段五次平滑过渡，§5 的 $z,R$ 改为 $1,\sqrt N/4$，只保留平方自由行，所有加法配对只除以 N。`calibration` 保留每个 N 的有限校准值，`shifted` 将 y 改为 $N-x+1$，`missing_bit` 在同一行拿掉整个 $\Psi_h$，或在硬带内强制不用相等位、只取一次 $\mu(m)\log e$。这些列检验代数，不对随 N 收缩的误差作数值外推。
