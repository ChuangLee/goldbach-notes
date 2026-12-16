# X102 · 一段局部多点相关的镜像与归一尾概率

[B] 独立审查。[推过] 以下条件推论。先看到 WORDS 的题面、参数与推导提纲，独立核过 X75、X89 和 Jensen 后才读 WORDS 正文。沿用 [WORDS](WORDS.md) 的 $A,J,L=\log X,l=\log L,H,B,g_N,S(N)$。§§3、4 有自己的前件，均可单独使用。

## 1　核验、额外费用与方向

取 $x_i=u+i,y_i=v+H-1-i,w_i=B(x_i)B(y_i)$。对 $N\in[X,2X)$ 偶数，固定 $u+v+H-1=N$ 后，平均 $\mathbb E_N$ 在 A 的合法起点上均匀，原两段独立抽样给这条线的概率恰为 $1/|\mathcal J|$。记 $M_N=HS(N)/L^2$。WORDS (4) 及其相同的固定矩推广给
$$
 \mathbb E_N\sum_i w_i=M_N(g_N-1+o(1)),\qquad
 \mathbb E_N\sum_i |B(x_i)|^r |B(y_i)|^s\ll_{r,s}M_N               \tag{1}
$$
对每对固定正整数 $r,s$ 一致。边缘只需 $O(H^2 X^{-1+o(1)})$，除以 $M_N$ 后仍是 $o(1)$。窗口长度换成 $X^\theta,\theta<1$ 时保留粗筛截点 $X^{o(1)}$，(1) 仍成立。短除数两侧最大模长 $O(X^{2/5})$，CRT 逐项求积可丢 $O(X^{4/5})$，BV 的端点形式允许光滑权随实际位置变。Euler 主项由 $-a'(0)=1$ 确定。X89 DIRECT §2 的固定矩足够支撑 (1) 及删除平方因子和小素因子。

令 $Z=\sum_i\log(1-b(x_i)b(y_i))$。WORDS (6) 的混合导数证法对任意幅度成立。由 (1)，
$$
        \mathbb E_N Z=4L S(N)(1-g_N+O(l^{-2})+o(1)).
$$
若 $U_n$ 是给定任意可取和 n 后窗口对的均匀分布，$Q_n$ 由 $dQ_n=e^Z\,dU_n/\mathbb E_{U_n}e^Z$ 给出，则
$$
 {\cal R}_X=\sum_n\Pr(u+v+H-1=n)
       \exp\big(\mathbb E_{U_n}Z+D_{\rm KL}(U_n\Vert Q_n)\big).     \tag{2}
$$
这直接量出 (W) 超过逐中心均值的要求。单个 $(u,v)$ 即满足 $Z\le(3+o(1))L$，因为它在全局占 $\asymp X^{-2}$。一条完整反射满足 $\mathbb E_N Z+D_{\rm KL}(U_N\Vert Q_N)\le(2+o(1))L$。用 $S(N)\ge 2 C_2$，$C_2=\prod_{p>2}(1-(p-1)^{-2})$，统一下界为 $1-1/(4C_2)-o(1)$，约 $.621305-o(1)$。

还可只假定 $\Pr(Z>cL)=o(L/(HX))$。由 $Z\le H\log2$，固定 N 后超额贡献 $o(L)$，得到 $g_N\ge1-c/(4S(N))-o(1)$。取 $c>2$ 时 (W) 经 Markov 给出这个尾条件。取 $c=2$ 时需要另验临界的对数因子。若沿 WORDS 改成 $b=\tanh(B/t)$，$t\to\infty,t=o(l)$，同样的多项式碰撞上界给 $1-g_N\ll t^2/l^2+t^{-2}+o(1)$，取 $t=\sqrt l$ 即可达 $g_N\ge1-o(1)$。

**方向。** 保持反序、乙改取正号，则 (W) 给 $g_N\le 1+1/(2S(N))+o(1)$。保持负号、乙改成正序 $y_i=v+i$，此时固定的是差 $h=v-u$。每个 $5X/8\le h\le13X/8$ 的偶差都能用 A 全段。改用同一段两次、排除相同起点，还容许 $h=2$，末端仅少两行。这时 (1) 的归一比改为 $L^2\sum_{x\in A}P(x)P(x+h)/(S(h)|A|)$。BV 只换剩余类，CRT 与筛法的局部条件均由 $p\mid h$ 判定。相应同向假设会给孪生素数下界。

**随机对照。** 每个给定分离窗对，有效行的 $\eta_i=\sigma(x_i)\sigma(y_i)$ 是整串独立均匀符号。任何非空子集在两侧选取同样多个整数，各侧内部互素且平方自由，故子乘积成平方当且仅当两侧乘积相等，严格大小次序排除。于是全部非常数 Walsh 系数为零。同向的 $h\ne0$ 即使两窗重叠，也因逐对的严格大小次序成立。这个独立性对给定窗对使用，跨窗仍共用同一个素数符号场。确定性对象对应全部符号取正。

**自碰撞障碍。** 取同一词分布两次，独立抽位，$2^H$ 倍的自碰撞率至少为
$$
 \frac1{|\mathcal A|}\exp\left(\mathbb E_u\sum_i\log(1+b(u+i)^2)\right)
 \ \ge\ X^{-1}\exp(cL^2).
$$
在 A 中固定比例内段，取 $X^{.42}<p<X^{.44}$ 及 $pq$ 落在该段的素数 q。PNT、Mertens 给 $\gg X/L$ 行，两个因子指数均大于 $.4$，$B(pq)=-1$。这些行在指数中贡献 $\gg H/(Ll^2)$。同证 J 段，也适用于随机符号。用两份自碰撞的几何均值控制 (W) 会损失任意固定幂。

## 2　一个全局尾事件

取 $D=-\sum_i w_i,V=\sum_i w_i^2$。下列新前件只问少量大偏差。固定某个 $\alpha>1$，
$$
           p=\Pr_{u,v}(D>\sqrt{2\alpha L V})=o(1/(XL^2)).            \tag{3}
$$
则 $g_N\ge1-o(1)$。把 D 换成 $|D|$ 给 $g_N=1+o(1)$。确实 $p_N\le|\mathcal J|p$，给定 N 后在好窗用阈值，坏窗用 $|D|\le\sqrt{HV}$。两次 Cauchy 和 (1) 给
$$
 1-g_N\le O\left(\sqrt{\frac{L^3}{HS(N)}}+
                          L\sqrt{\frac{p_N}{S(N)}}\right)+o(1).
$$
只要 $H/L^3\to\infty,H=X^{o(1)}$ 便足够。反之，若 $1-g_N>\delta$，大 X 上坏窗至少占全局 $\gg_\delta S(N)/(XL^2)$。在同一随机积性符号场下对每个给定窗对，$\prod_i\cosh(t w_i)\le\exp(t^2 V/2)$，故 $\mathbb E_\sigma p^\sigma\le X^{-\alpha}$，双侧多因子二。沿二幂尺度用 Markov 求和，(3) 对几乎所有无限符号场成立。自归一方法可参见 [de la Peña、Klass、Lai](https://arxiv.org/pdf/math/0410102) 引言及 Lemma 1.4。这里给定窗对后 V 固定。

## 3　单段、固定偶阶、只取不同位置

取 $2k=m$ 固定，$H=\lfloor X^\theta\rfloor$，$0<\theta<1,k\theta>1$。在 $I=[X/8,15X/8]$ 内取与 WORDS 相同的 B，粗筛截点改为 $L^4$，段外取零。令 $\mathcal I$ 为长 H 的窗与 I 相交的所有起点，$M=|\mathcal I|$。对 $|U|=m,\min U=0,d=\max U<H$ 置
$$
 T(U)=M^{-1}\sum_{a\in\mathbb Z}\prod_{i\in U} B(a+i),\qquad
 U^*=d-U,\qquad W(U)=\sqrt{H-d}\,T(U).
$$
这些读数是同一条序列的短距离多点相关。参见 [Jaming–Kolountzakis §1](https://arxiv.org/pdf/math/0207051) 的 k-deck。考虑一个上界
$$
      \mathcal P_m=\sum_U W(U)W(U^*)
                      \le o\left(\frac{H^m}{X L^{2m}}\right).         \tag{4}
$$
写 $W_\pm(U)=(W(U)\pm W(U^*))/2$，左端为 $\|W_+\|_2^2-\|W_-\|_2^2$。若用相邻间隔向量记录 U，星号只是倒序。时间反演与多点统计的先例见 [Hinich–Rothman pp. 73–75](https://www.la.utexas.edu/hinich/files/Statistics/TR-test.pdf)。此处要求一次能量差上界，时间反演对称本身会让反对称能量为零。

**条件推论。** (4) 推出所有目标 $g_N=1+o(1)$。若 $(k-1)\theta>1$，可在 (4) 中删去全部 $U=U^*$，例如取 $m=6,\theta=.55$。

**证明。** 取独立均匀的 $a,b\in\mathcal I$，写 $w_i=B(a+i)B(b+H-1-i)$，$D=\sum_i w_i,V=\sum_i w_i^2$。以 $e_m$ 表示基本对称多项式。零延拓保证一份图形在任何平移上取同一平均值，故
$$
      \mathcal P_m=\mathbb E_{a,b}\,e_m(w_0,\ldots,w_{H-1}).
$$
确实每份锚定形状有 $H-d$ 个平移，反序后的锚定形状为 $U^*$。由 Newton 恒等式，
$$
       D^m\le 2m!e_m(w)+C_m V^{m/2}.
$$
把 $m!e_m$ 展成幂和乘积，首项 $D^m$，其他每项含至少一个 $p_r,r\ge2$，满足 $|p_r|\le V^{r/2}$。于是余项可用 $\tfrac12 |D|^m+O_m(V^{m/2})$ 吸收。因 $V\le H X^{o(1)}$ 且 $k\theta>1$，得到 $\mathbb E_{a,b}D^m=o(H^m/(X L^{2m}))$。仅保留 $a\in\mathcal A,b=N-a-H+1$ 的非负项，这些项占 $\asymp1/X$。由 Jensen 及 (1) 得结论。自镜像 U 的间隔向量是回文，至多 $H^k$ 份，乘上 $H-d$ 及逐行界，总贡献 $\ll H^{k+1}X^{o(1)}$。当 $(k-1)\theta>1$ 时可删。证毕。

这里只有镜像乘积的符号很重要。把 (4) 换成 $\sum_U W(U)^2$ 会遇到同向同址项。事实上该平方和等于 $\mathbb E_{a,b}e_m(B(a+i)B(b+i))$。同一 Newton 不等式、同址及 §1 半素数下界给它至少 $\gg_m H^m/(XL^m)$，量级高出所需上界至少 $L^m$。

**随机模型。** 对任一窗对置 $n=a+b+H-1$。每个有效 $u,v=n-u$ 均平方自由，Walsh 单项式的标号为 $s=uv/(u,v)^2$。给定 $d=(u,v)\mid n$ 及 s，$u(n-u)=d^2s$ 至多两解。故每个标号最多 $2\tau(n)$ 行，二范数平方至多 $2\tau(n)V$，次数 $\ll L/\log L$。由 Bonami–Beckner 超收缩，固定 m 时 $\mathbb E_\sigma |D^\sigma|^m\le H^k X^{o(1)}$，同样控制 $\mathbb E_\sigma |e_m(w^\sigma)|$。这就给出 (4) 的随机版本，利用幂余量、Markov 和二幂求和可得几乎处处。(4) 是确定性取值上的新输入。上述随机证明沿用 [Tian Cao Lin §3.2.1–2](https://arxiv.org/pdf/2611.29521#page=13) 的度数和重数方法，换成任意带权短窗，二次方程把文中的 $\tau(n)\tau(s)$ 改为 $2\tau(n)$。

## 4　多对数长度与单一符号阶

回到 $H=\lceil 4L^3 l^2\rceil$，为允许同段重叠，将粗筛截点改为 $2H$，沿用 §3 的 I、零延拓、起点和 M。置 $m=2\lceil L\rceil,k=m/2,t=\sqrt l$，$F=\max(-1,\min(1,B/t))$。对互不相交的位集 $S,U\subseteq\{0,\ldots,H-1\}$，仅取 $|S|=m$，定义
$$
 T(S,U)=M^{-1}\sum_a\prod_{i\in S}F(a+i)\prod_{j\in U}|F(a+j)|,\qquad
 R i=H-1-i,\qquad
 c_r=\sum_{j=0}^r(-1)^{r-j}{r\choose j}(m+j)^{-k}.
$$
考虑如下单段条件，常数 C 固定
$$
     \mathcal K_m=m!\sum_{S,U}c_{|U|}\,T(S,U)T(RS,RU)
                 \ \le\ X^C m^{m/2}.                                 \tag{5}
$$
有号位置固定为 m 个，绝对值位置的数目未限制。这些系数可用 $c_r=\Gamma(k)^{-1}\int_0^\infty s^{k-1} e^{-ms}(e^{-s}-1)^r ds$ 算。另有按实际交叠位数的计算方式，可避开 $c_r$ 的抵消。

**条件推论。** (5) 推出 $|g_N-1|\ll 1/\sqrt l+o(1)$，对目标一致。

**证明。** 在两个独立窗口中逐位独立抽取 $Z_i\in\{0,\operatorname{sgn} F(a+i)\}$，非零概率 $|F(a+i)|$，另一窗同法抽 $Z'_i$。令
$$
  \epsilon_i= Z_i Z'_{Ri},\qquad D=\sum_i\epsilon_i,\qquad
  Q=\sum_i\epsilon_i^2,\qquad P_j=j!e_j(\epsilon).
$$
约定 $Q=0$ 时以下所有比值均取零。对单项式 $\prod_{i\in S}\epsilon_i$，非零时 Q 等于 m 加其余有效位个数。对 $(m+h)^{-k}$ 作二项反演得到
$$
   \mathcal K_m=\mathbb E[P_m/Q^k].                                   \tag{6}
$$
具体地，$ \sum_{U\subseteq [H]\setminus S}c_{|U|}\prod_{j\in U}\epsilon_j^2=(m+h)^{-k}$，其中 $[H]=\{0,\ldots,H-1\}$，h 是 S 外有效位数。再用独立性逐位取平均。

固定 Q 后 $P_j$ 是 D 的首一二元 Krawtchouk 多项式，因
$$
 \sum_{j\ge0} P_j\,z^j/j!
     =(1+z)^{(Q+D)/2}(1-z)^{(Q-D)/2}.
$$
对 z 求导得 $P_0=1,P_1=D$ 及 $P_{j+1}=DP_j-j(Q-j+1)P_{j-1}$。参见 [DLMF 18.22.2 及表 18.22.1](https://dlmf.nist.gov/18.22)。若 $Q\ge m$，这是 m 阶实对称三对角矩阵的特征多项式递推，主对角为零，副对角为 $\sqrt{j(Q-j+1)},1\le j<m$。各根实且模至多 $2\sqrt{mQ}$。若 $|D|>4\sqrt{mQ}$，因 m 偶，有 $P_m\ge(|D|/2)^m$。否则 $|P_m|\le(6\sqrt{mQ})^m$。若 $0<Q<m$，则 $P_m=0,|D|\le Q$。三者统一给
$$
 (|D|/\sqrt Q)^m\le 2^m P_m/Q^k+(16\sqrt m)^m.
$$
由 (5)、(6)，左边全局平均开 m 次根为 $O_C(\sqrt L)$。限制到任意目标的 A 段反射，仅损失 $O(X^{1/m})=O(1)$。由 (1) 和截断误差 $|F-B/t|\le |B|^2/t^2$，
$$
 \mathbb E_N D=(M_N/t^2)(g_N-1+O(t^{-1})+o(1)),\qquad
 \mathbb E_N Q\ll M_N/t^2 .
$$
这里两个期望还包括逐位随机化。Cauchy 给 $|\mathbb E_N D|\ll_C\sqrt{L M_N}/t$，于是
$|g_N-1|\ll_C t/\sqrt{l^2 S(N)}+t^{-1}+o(1)$，如所需。证毕。

**随机模型。** 给定两个窗口和所有保留位。两窗不交时由 §1，行积的随机乘性符号独立。重叠时并集跨度小于 $2H$，所有有效的不同整数互素且平方自由，故各整数上的随机符号独立。反射无序对至多重复两次，至多一个自配点。于是 $D^\sigma$ 是常数模至多一加独立 Rademacher 和，系数平方和至多 $2Q$。因此 $\|D^\sigma/\sqrt Q\|_{L^m(\sigma)}\ll\sqrt m$。根界给 $\mathbb E_\sigma |P_m^\sigma/Q^k|\le(C_0\sqrt m)^m$。经 (6) 与 Markov，(5) 对几乎所有无限随机素数符号场在某个固定 C 下成立。

**幅度。** 更一般的充分条件为 $(\max(0,\mathcal K_m))^{1/m}=o(\sqrt{M_N}/t)$ 一致且 $m\asymp L$。有限阶数下的多点均匀分布、符号词的种数、单端局部平均消去均未计入 (5) 的绝对值位置和镜像乘积。检验 (5) 时可直接经 (6) 从 $(D,Q)$ 读数，不要求先存下全部位集。


## 5　数值与文献边界

[数值] 运行 `python3 -B mirror_check.py`。两份有理数列、窗长 6 和 7、各取 $m=2,4,6$。精确分数核对锚定形状、逐起点展开、(6) 的位集变换与按 $(D,Q)$ 的概率递推。29,889 组 $(m,Q,D)$ 核对 Krawtchouk 系数及吸收不等式。第二份输入的六阶 $\mathcal K_6<0$，说明 (5) 的单侧读法有实际差别。

[数值] 去掉粗筛条件，取 $X=2^{20}$，$H=73669$，$N=1083654$。起点 $u=176399$，$v=907255-H+1$。第 0、8500 位两行分别是 $(176399,907255),(184899,898755)$。四数都平方自由，去筛后 B 约为 $(-1,-.117322),(.090588,-1.242921)$。两行乘积的平方自由核同为 902945，故这两行的随机乘性符号恒等。取 $(r,s,t,u')=(419,421,429,431)$，两行由 $(rs,5su'),(tu',5rt)$ 生成。数据见 [mirror_check.json](mirror_check.json)。

[推过] [来源记录](mirror_sources.json) 按正文、摘要、检索命中区分。[Matomäki–Radziwiłł–Tao](https://arxiv.org/abs/1503.05121) 的平均 Chowla 固定阶，归一平均为 $o(1)$。对照 (4) 需要在镜像乘积中节省 $X L^{2m}$。 [Pylaiev 定理 1.13](https://arxiv.org/pdf/2611.14579#page=6) 给平方自由随机积性反射和的正态极限， [Mangerel](https://arxiv.org/abs/2412.17199) 在 GRH 下给大偶数的 Liouville 双负号分解。这里要保留的量是确定性 B 的局部多点相关与其镜像的乘积。后续先测 §3 六阶删回文后的带符号能量，再比真实顺序、反射对称化与同一素数符号场的差。
