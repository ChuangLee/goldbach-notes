# T27　单位根频率树上的赋值

**[草稿，待独立审稿]** 记 $K=\mathbf Q_p(\zeta)$，$\pi=1-\zeta$，$v(\pi)=1$，$v(0)=\infty$。重数一律计入根的数目。本文给出可实现形状的充要条件、各层的一般值和例外频率的计数。

## 1　单位圆盘内的根

**[已知定理+出处]** 完备离散赋值环上的 Weierstrass 预备定理说，若幂级数的第一个单位系数出现在次数 $\lambda$，它唯一分解为一个可逆幂级数与一个 $\lambda$ 次首一多项式之积，后者的非首项系数都属于极大理想。可逆幂级数的常数项是单位。这里采用形式幂级数版本。[Sharifi，定理 2.2.3，讲义原文含证明](https://math.ucla.edu/~sharifi/notes/iwasawa-ch02.html)

**[草稿，待独立审稿]** 令 $F(X)=\sum_{x=0}^{M-1}f(x)X^x$，$g(T)=F(1+T)$。平移在次数 $<M$ 的整多项式之间可逆，故本原性给出 $0\le\lambda=\operatorname{ord}_T\bar g<M$。写 $g=UP$ 如上。若 $v(t)\le 0$，在 $P(t)$ 中首项的赋值严格小于所有其他项的赋值，所以 $P$ 的 $\lambda$ 个根 $\rho_i$ 均满足 $v(\rho_i)>0$。$v(t)>0$ 时 $U(t)$ 收敛且是单位，$t=0$ 也适用。于是
$$
 v(\widehat f(\xi))=\sum_{i=1}^{\lambda}v(\tau_\xi-\rho_i),
 \qquad \tau_\xi=\zeta^\xi-1.                                      \tag{1}
$$
空和取 $0$。反过来，在 $\overline K$ 的开单位圆盘内指定大小 $\lambda<M$ 的有限根多重集，令 $P$ 为以它为根的首一多项式。若该多重集在 $\operatorname{Gal}(\overline K/K)$ 下不变，则所有非首项系数在 $\pi\mathcal O$。取 $g=P$，$F(X)=P(X-1)$ 即可实现 (1)。下面还可消去这个 Galois 条件，得到只用整数和频率的判据。

## 2　同余树与例外的精确位置

**[草稿，待独立审稿]** 写 $r_h=p^h$（$0\le h<a$），$r_a=\infty$。节点间的接近程度为
$$
 D(\xi,\eta)=v(\tau_\xi-\tau_\eta)=
 \begin{cases}p^{v_p(\xi-\eta)}&\xi\ne\eta,\\ \infty&\xi=\eta.\end{cases}          \tag{2}
$$
事实上，若 $p\nmid t$，则 $(1-\zeta^t)/(1-\zeta)$ 为单位，剩余类是 $t\bmod p$。而 $1-\zeta^{p^h}$ 分解成 $p^h$ 个 $1-\zeta\omega$ 的积，其中 $\omega^{p^h}=1$，每个 $\zeta\omega$ 仍为 $M$ 次本原根。故赋值为 $p^h$。再乘一个单位就得到 (2)。剩余域是 $\mathbf F_p$。事实上 $\Phi_{p^a}(1+T)$ 为首一，模 $p$ 是 $T^{\varphi(M)}$，常数项是 $p$，故是 Eisenstein 多项式。也可在商环 $\mathbf Z_p[X]/\Phi_{p^a}(X)$ 中直接令 $X=1$ 得到剩余域。

模 $p^h$ 的一个类 $C$ 是树的一个节点，包含 $p^{a-h}$ 个频率。在根所在的空间内，它对应闭球 $v(z-\tau_c)\ge r_h$，其中 $c\in C$ 任取。它的 $p$ 个子类 $J$ 对应互不相交的开球 $v(z-\tau_j)>r_h$，$j\in J$。这里的开球用于判别刚过分支高度的根。下一层闭球的高度为 $r_{h+1}$。

**[草稿，待独立审稿]** 节点 $C$ 的一般值、所含根数、子类所分到的根数分别为
$$
 G_C=\sum_i\min\{r_h,v(\tau_c-\rho_i)\},\qquad
 N_C=\#\{i:v(\tau_c-\rho_i)\ge r_h\},\qquad
 n_J=\#\{i:v(\tau_j-\rho_i)>r_h\}.
$$
式 (2) 和超度量不等式保证三个数与各自代表元无关。对每一叶 $\xi\in J$，有
$$
 v(\widehat f(\xi))=G_C+
 \sum_{v(\tau_j-\rho_i)>r_h}\bigl(v(\tau_\xi-\rho_i)-r_h\bigr).                 \tag{3}
$$
因为球外的根对该叶贡献恰为截断值，球内的每个根都多贡献严格正的一项。这给出精确的例外集和两个上界
$$
 \{\xi\in C:v(\widehat f(\xi))>G_C\}
   =\bigsqcup_{J:n_J>0}J,\qquad
 \#\{\text{例外叶}\}=p^{a-h-1}\#\{J:n_J>0\}
       \le p^{a-h-1}\min(p,N_C),\qquad \sum_Jn_J\le N_C\le\lambda.              \tag{4}
$$
有空子球时，$G_C$ 正是 $C$ 中的最小值。所有子球都含根时，整个 $C$ 的值都严格超过 $G_C$。例如 $a\ge2$ 时把 $p$ 个根各放在一个模 $p$ 子类的频率上即可。同一层内的闭球两两不交，因此该层的 $N_C$ 之和也至多为 $\lambda$。节点本身还给出 $r_hN_C\le G_C$，因为闭球内每个根对截断值贡献 $r_h$。

**[草稿，待独立审稿] 模幂的统一界。** 因为 $G_C\le\lambda p^h$，一个赋值 $>\lambda p^h$ 的叶必在占用的子类中。全层至多有 $\min(\lambda,p^{h+1})$ 个这样的子类，故
$$
 \#\{\xi:\widehat f(\xi)\equiv0\bmod\pi^{1+\lambda p^h}\}
       \le p^{a-h-1}\min(\lambda,p^{h+1})\qquad(0\le h<a).
$$
特别在 $h=a-1$ 时右端为 $\lambda$。已知精确剩余支撑 $k$ 时，把这个末层界两侧的 $\lambda$ 换成 $\Lambda_a(k)$ 仍成立。其计数上界可由恰有 $\Lambda_a(k)$ 个真零点的构造达到。[极值提升](T27-weights.md)

**[草稿，待独立审稿]** 沿边可继续求出每一处的值。令 $L_c(t)=\sum_i\min\{t,v(\tau_c-\rho_i)\}$。对 $J$ 的任一代表 $j$，从父节点高度 $r_h$ 到子节点高度 $r_{h+1}$ 的增量为
$$
 G_J-G_C=\int_{r_h}^{r_{h+1}}\#\{i:v(\tau_j-\rho_i)>t\}\,dt.                  \tag{5}
$$
在最后一边把 $G_{\{\xi\}}$ 定义为 $v(\widehat f(\xi))$，取单调极限。最上面从 $0$ 到 $1$ 的增量为 $G_{\mathbf Z/M}$。式 (5) 逐根积分即得，包括根在叶上的无穷值。

这些数据也能直接从系数读出。若 $g(\tau_c+Y)=\sum_\ell b_\ell Y^\ell$，则对 $t>0$
$$
 L_c(t)=\min_\ell\bigl(v(b_\ell)+\ell t\bigr).                                  \tag{6}
$$
右端对乘积可加，理由是两个因子各自达到最小值的最低次项，其乘积在该次数唯一达到最小。对 $Y+\tau_c-\rho_i$ 应用即得其截断值。平移后的 $U$ 仍有整系数、单位常数，贡献为零，平移的各系数由 $v(\tau_c)>0$ 保证收敛。故 (6) 成立。其左、右斜率分别计数接近程度 $\ge t$、$>t$ 的根，恰好区分 (4) 中的两种球。给定 $j\ge1$，模 $\pi^j$ 为零的频率正是沿路径累加 (5) 至少为 $j$ 的叶。

**[草稿，待独立审稿]** 若按 $v_p(\xi)=h<a$ 读图，写 $s_i=v(\rho_i)$，则这一层的一般值为
$$
 b_h=\sum_i\min(r_h,s_i).
$$
根的 $s_i\ne r_h$ 时，超度量不等式已经决定其贡献。只有 $s_i=r_h$ 的根落入 $v(z-\tau_\xi)>r_h$ 才产生超额。故例外恰是 $p-1$ 个非零首位子类 $\xi\equiv t p^h\bmod p^{h+1}$（$1\le t<p$）中有这类根的子类之并。例外频率至多
$$
 p^{a-h-1}\min\bigl(p-1,\#\{i:s_i=r_h\}\bigr).
$$
每个占用的子类继续使用 (3)–(5)。$\xi=0$ 单列，其值为 $\sum_i s_i$。一整层都例外时，$b_h$ 仍是截断值。

## 3　可实现形状的纯数值充要条件

**[已知定理+出处]** 完备离散赋值域的赋值唯一延拓到每个有限扩张，因而共轭元素等赋值。每个正整数 $d$ 都是某个 $\mathbf F_p$ 上首一不可约多项式的次数。以下分别用来归并共轭根及实现恰好停在分支高度的根。两项均核到讲义正文和证明。[Sutherland，定理 10.4](https://math.mit.edu/classes/18.785/2021fa/LectureNotes10.pdf) · [Conrad，推论 2.3](https://kconrad.math.uconn.edu/blurbs/galoistheory/finitefields.pdf#page=4)

**[草稿，待独立审稿]** 取有限多个三元组 $(d,\eta,t)$。其中 $d$ 为正整数，$\eta\in\mathbf Z/M$，$t=m/d$（正整数 $m$）或 $t=\infty$。当 $t\in\{1,p,\ldots,p^{a-1}\}$ 时要求 $d\ge2$。则**所有本原函数的赋值形状恰为**
$$
 \boxed{\quad V(\xi)=\sum_{(d,\eta,t)}d\min\{t,D(\xi,\eta)\},
                 \qquad \sum d=\lambda<M.\quad}                                 \tag{7}
$$
可指定 $\lambda$，空族也允许。每项在分支以外恒定，沿通向 $\eta$ 的路径升到 $dt$ 即停止。每个有限取值都是整数。

必要性。把 $P$ 在 $K$ 上分成首一不可约因子，按因子的重数重复。取一个 $d$ 次因子的一根 $\rho$，选 $\eta$ 使 $t=v(\rho-\tau_\eta)$ 在频率间最大。若 $D(\xi,\eta)\ne t$，超度量性质给出 $v(\rho-\tau_\xi)=\min(t,D(\xi,\eta))$。若相等，超度量给下界，最大性的定义给上界。$K$ 完备使赋值在代数扩张上唯一，所有共轭根在每个频率有同一贡献。$t$ 有限时，在 $\tau_\eta$ 取该因子的值就得 $dt\in\mathbf Z_{>0}$。若根属于 $K$ 且 $t=r_h$，则包含 $\eta$ 的模 $p^h$ 类的 $p$ 个儿子，各取代表 $j$。元素 $(\tau_j-\tau_\eta)/\pi^{r_h}$ 的剩余类因 (2) 两两不同，恰取遍 $\mathbf F_p$。其中一个与 $(\rho-\tau_\eta)/\pi^{r_h}$ 的剩余类相同，给出更近的频率，矛盾。故分支高度不能出现 $d=1$。

充分性。对每个三元组构造一个首一 $d$ 次整多项式。

- $t=\infty$ 时取 $(T-\tau_\eta)^d$。
- $t=m/d$ 有限且非分支高度时取 $(T-\tau_\eta)^d-\pi^m$。其根到 $\tau_\eta$ 的接近程度都为 $t$，其他叶的距离由 (2) 决定。
- $t=r_h$、$d\ge2$ 时，取一个 $\mathbf F_p$ 上 $d$ 次首一不可约多项式的整提升 $H$，用 $\pi^{dt}H((T-\tau_\eta)/\pi^t)$。若 $D(\xi,\eta)\ge t$，缩放后的频率在剩余域中，$H$ 的值为单位。若 $D(\xi,\eta)<t$，$H$ 的首项唯一主导。两种情况下求得的赋值均是 (7) 的该项。所需有限域多项式存在，例如 $\mathbf F_{p^d}^{\times}$ 的生成元在 $\mathbf F_p$ 上具有次数 $d$。

三个构造都模 $\pi$ 化为 $T^d$。其积 $P$ 的次数 $<M$，回到 §1 取 $F(X)=P(X-1)$ 即可。这个证明也允许在给定形状后指定剩余多项式。任取次数 $<M$、阶恰为 $\lambda$ 的 $\bar F=(X-1)^\lambda\bar H$，提升 $\bar H$ 为同次数 $H$。将 $P(X-1)$ 乘 $H(X)$，每个 $H(\zeta^\xi)$ 都是单位，得到指定的 $\bar F$ 和原来的形状。

## 4　独立核对素数阶草稿

**[草稿，待独立审稿]** $a=1$ 时设 $k=|\operatorname{supp}\bar f|$。若 $\lambda\ge k$，则对 $0\le j<k$ 有 $((X\,d/dX)^j\bar F)(1)=\sum_x\bar f(x)x^j=0$。支撑中的 $x$ 模 $p$ 互异，相应 Vandermonde 可逆。故 $\lambda\le k-1$。这里次数 $<p$ 使 $\lambda<p$，也包括 $k=p$ 的边界。[Frenkel，引理 2，原文](https://arxiv.org/pdf/math/0312398)

此时树只有 $p$ 个叶球。应用 (3)–(4) 得
$$
 n_0=\sum_i\min(1,s_i)=\min_\xi v(\widehat f(\xi))\le\lambda,\qquad
 \#\{\xi:v(\widehat f(\xi))>n_0\}
 \le\#\{i:s_i\ge1\}\le\min(n_0,\lambda).
$$
第一式的取等靠 $\lambda<p$ 保证至少一个空球。第二式中每个 $s_i\ge1$ 给 $n_0$ 贡献 $1$。任取 $\lambda+1$ 个频率必取到 $n_0$，模 $\pi^k$ 为零的频率至多 $k-1$。因此 notes/36 §2 的四条在所写的本原整系数域上均成立。若引用 Tao 对所有复系数函数的下界，还须补上换域论证，见试运行。[T27 试运行](T27-trials.md)
