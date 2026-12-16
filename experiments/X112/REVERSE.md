# [B] X112 · 哪些余类会钉住反射粗层

[推过] 设 $N$ 偶，$I=[N/3,2N/3]$，$L=\log N$，$X=\int_I dt/\log t$，$P=1_{\mathbb P}$。记 $S_N=2C_2\prod_{2<r\mid N}(r-1)/(r-2)$ 为 Goldbach 奇异级数，$r$ 总指素数，$M=S_N N/L^2$。用 $R_\beta=\{x\in I:P^-(N-x)>N^\beta\}$ 表示真实地址。每个 $N$ 允许另选一张 $0\le B(x)\le1$ 的表。

## 1　从单个移位和零类恢复每个固定粗层

只需以下两条。

1. 对某个固定 $0<\kappa<1/2$ 有
\[
\sum_{\substack{d\le N^\kappa\\(d,N)=1}}\mu^2(d)
  \left|\sum_{\substack{x\in I\\x\equiv N\bmod d}}B(x)-\frac X{\varphi(d)}\right|=o(M).
\]
2. 对每个固定 $0<\epsilon<1/10$ 有
\[
\sum_{r\le N^{1/2-\epsilon}}\ \sum_{\substack{x\in I\\r\mid x}} B(x)=o_\epsilon(M).
\]
第二条可只数并集。素模零类各自 $\le N^{1/2+o(1)}$ 即够。所有主特征的素数主项与总量作差也够。只给互素余类逐类平方根时，求和损失 $r-1$。

则每个固定 $0<\beta<1$ 都有
\[
                  \sum_{R_\beta}|B-P|=o_\beta(M).
\]
特别地 $\beta=1/2$ 覆盖全部中央双素行。若两侧都换表，第 2 条使表的质量除 $o(M)$ 外落在自身首因子大于 $N^{0.45}$ 的点上，用 $R_{0.45}$ 逐侧替换也只费 $o(M)$。这也给有界权任意重编和任意子集的绝对误差。它没有给出真双素行本身的下界，也没有把误差缩到单盒尺度。

**先数添行。** 固定 $0<\delta<\min(\beta,\kappa/4,1/20)$。去掉第二条覆盖的点，剩下的合数只能是 $x=ab$，$N^{1/2-\epsilon}<a\le b$，$a,b$ 均素。固定 $a$，对 $b(N-ab)$ 筛至 $N^\delta$。每个小素模有两根，整除 $N$ 时一根。上界筛得
\[
\#\{b:ab\in R_\delta,\ b\ {\rm prime}\}\ll_\delta \frac{S_N N}{a L^2}.
\]
例如用 [Ford 定理 2.4](https://ford126.web.illinois.edu/sieve2023.pdf#page=18)，模 $d$ 取整误差 $O(2^{\omega(d)})$，主项乘积 $\ll S_N/(\delta L)^2$，常数对 $\epsilon$ 一致。对素数 $a$ 求和，倒数和为 $-\log(1-2\epsilon)+o(1)$。先令 $N\to\infty$ 再令 $\epsilon\downarrow0$，得到 $\sum_{R_\delta}(B-P)_+=o_\delta(M)$。

**再数删行。** 真素数满足第一条，用 Bombieri–Vinogradov 或 GRH。两表同时对 $N-x$ 用线性筛，略过 $r\mid N$，这些小素模的漏数已由第二条控制。局部密度 $1/(r-1)$，筛积 $\asymp S_N/(\delta L)$，筛比 $s=\kappa/\delta$。由[线性筛定理 2 及其后渐近](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/comment-page-1/)有
\[
\frac1M\left|\sum_{R_\delta}(P-B)\right|
\ll \delta^{-1}e^{-\kappa/\delta}+o_\delta(1).
\]
用 $R_\beta\subset R_\delta$ 及 $|B-P|=2(B-P)_++P-B$，最后令 $\delta\downarrow0$。这里需要 $B\le1$，允许在真素数上增重会破坏第一步。

## 2　少测任何固定幂次都能漏掉主项级换行

[推过，用 GRH] 任给 $\sigma<1/2$，固定 $\max(\sigma,1/4)<\tau<1/2$。取
\[
H=\{ab\in I:N^\tau<a<b,\ a,b\ \text{素}\},\qquad
c=\log((1-\tau)/\tau)>0 .
\]
唯一分解与 PNT 给 $|H|\sim cX$。常数来自 $\int_\tau^{1/2}dt/(t(1-t))$。固定 $0<\theta<\min(c,1)$，对素数和 $H$ 分别以
\[
 t_P=(1-\theta)X/|I\cap\mathbb P|,\qquad t_H=\theta X/|H|
\]
录入，其余点全零。两概率最终都在 $(0,1)$。

**固定 $I$ 的全体互素余类。** 对每个 $d\le N$、$(u,d)=1$，期望计数都是
\[
             X/\varphi(d)+O(\sqrt N L^C).
\]
素数项由 GRH。对 $H$ 的主特征，公因子 $r\mid d$ 造成的脱落除以 $\varphi(d)$ 后至多
$\sum_{r\mid d,\ r>N^\tau}N/(r\varphi(d))\ll N^{1-2\tau}L^C$。关键是使用实际池子大小归一。

非主特征项按 $a\asymp A,\ b\asymp D,\ AD\asymp N$ 分盒。由 [Lagarias–Soundararajan 引理 5.3](https://arxiv.org/pdf/1102.4911#page=21)，删去素数幂再分部求和，任意 $|t|\le N^{10}$ 时每边 $\sum_{p\asymp A}\chi(p)p^{it}\ll\sqrt A L^C$，非本原特征只多去掉模数的素因子。用截断 Perron 分离 $ab\in I$ 和 $a<b$，两核各费 $O(L)$。具体把乘积边界移到半整数，比例边界取 $b/a>1+1/(2N)$，积分实部 $1/L$、高度 $N^5$，各点离界的对数距离 $\gg1/N$。故 $\sum_H\chi(x)\ll\sqrt N L^C$。作特征正交后仍是这个误差。

独立抽样，或把 $\{x,N-x\}$ 作独立块、块内任意保持边际，Hoeffding 加并合界可同时保住所有互素类的误差。所有 $r\le N^\sigma$ 的零类都空。任给非单位误差指数 $\nu>1/2$，再选 $\tau>1-\nu$，则任一非单位类或全体与模数不互素的点都只有 $O(N^{1-\tau}L)\ll N^\nu$ 个。

真素数在任一预定 $0<\beta<1/4$ 的粗层有 $\gg_\beta M$ 行，由正的线性下筛。抽样删去其中 $(\theta+o(1))$ 比例且第一条仍成立，故绝对差达到主项级。若 $c>1$ 还可取 $\theta=1$，完全不录真素数。只换一侧时，删掉原行之后，新增合数仍可能与对面的真素数配对。

## 3　若同一张二元表可以替换两侧

取 $1/4<\tau<1/(1+e)$，则 $c>1$。在 $(I\cap\mathbb P)\cup H$ 上统一取边际 $t=X/(|I\cap\mathbb P|+|H|)<1/2$。对两点都在池中的反射对，一张表以概率 $t,t,1-2t$ 取左、右、空。另一张以概率 $t,1-t$ 取双、空。只有一点在池中时两张均按普通边际抽。中点 $N/2$ 略去，改动至多一行。

两表各自仍有上节全部互素类读数精度。第一张 $\sum B(x)B(N-x)=0$，第二张期望至少为 $t$ 倍真双素行数减一，实测偏差 $O(\sqrt N L)$ 可同时做到。无穷多个 $N$ 的差达到 $\gg M$，取 $[Y,1.1Y]$ 内两素数相加再平均即得，所用 $\sum_{N\asymp Y} S_N\ll Y$ 直接展开欧拉积。若 $\sigma$ 更接近半长，改用第 2 节边际，在每对取共现概率的上、下端 $\min(t_x,t_y)$ 和 $\max(0,t_x+t_y-1)$。真双素对仍贡献固定正差，其他对的期望差非负。

**判断。** 单表的硬读数是从接近半长的一整批素模取零类，联合任一正水平的反射移位分布。互素类逐条校准到平方根依然容许非平凡的二元替代。第 3 节改变两侧的素数谓词，不给固定真素数一侧的零和反例。


## 4　把任意子区间、任意频率纳入同一张表

[推过，用 GRH] 先独立于目标中心给每个整数指定边际 $w(n)$。按 $R=2^k$ 的二倍段 $[R,2R)$ 做，$\tau\in(1/4,1/(1+e))$ 固定。取 $0\le h\le1$ 光滑紧支于 $(\tau,1/2)$，使
\[
 c_h=\int_\tau^{1/2}\frac{h(v)}{v(1-v)}\,dv>1,\qquad
 \frac12<\theta<\frac{c_h}2 .
\]
这是因为 $\log((1-\tau)/\tau)>1$。写 $h_R(a)=h(\log a/\log R)$，$\Pi=\sum_p\delta_p$，$D=1_{t\ge2}\,dt/\log t$，$E=\Pi-D$，星号表示乘法卷积。定义
\[
\rho_R(x)dx=(h_R\Pi)*D+(h_RD)*\Pi-(h_RD)*D .
\]
于是 $(h_R\Pi)*\Pi=\rho_R\,dx+(h_RE)*E$。三个有密度的卷积各自的密度，在段上一致为 $(c_h+o(1))/\log x$。例如前两项为
\[
\sum_p\frac{h_R(p)}{p\log(x/p)},\qquad
\sum_p\frac{h_R(x/p)}{p\log(x/p)}
\]
（只计活跃范围）。PNT 分部求和给上述估计，求导也见 $|\rho_R'|\ll1/(R\log R)$。

若 $n$ 是素数，置 $w(n)=1-\theta$。若 $n=ab$ 为两素数的积，$a<b$，置
\[
                w(n)=\frac{\theta h_R(a)}{\rho_R(n)\log n}.
\]
其余点为零。乘积支撑保证 $a<b$。两种边际都一致小于 $1/2$，因为第二种至多 $\theta/c_h+o(1)$。取一个固定足够大的起始段，更小的整数全部置零。

**所给读数。** 对任意 $Y\ge2$，任意区间 $J\subset[2,Y]$，每个模 $q\ge1$ 的非主特征（可非本原）和 $q=1$ 的平凡特征，以及每个 $t\in\mathbb R$，令 $D_t(J)=\int_Ju^{-it}du/\log u$、$K=\log(2Yq(2+|t|))$，则一致有
\[
 \sum_{n\in J}w(n)\chi(n)n^{-it}
    =1_{q=1}D_t(J)+O(\sqrt Y K^C).               \tag{4.1}
\]
$q,t$ 均无多项式上限。对每个 $q\ge1$ 与 $(u,q)=1$，也有
\[
 \sum_{n\in J,\ n\equiv u\bmod q}w(n)n^{-it}
    =D_t(J)/\varphi(q)+O(\sqrt Y K^C).            \tag{4.2}
\]

**证明。** 先看单段。由第 2 节引用的 [Lagarias–Soundararajan 引理 5.3 式 (5.4)、(5.5)](https://arxiv.org/pdf/1102.4911#page=21)，对 $|v|\le |t|+R^6$，任一二倍子段 $A\le x\le2A$ 上 $\chi(x)x^{-iv}d\Pi(x)$ 的积分在非主情形为 $O(\sqrt A K^C)$。非本原时补删的素数至多 $O(\log(2q))$ 个。平凡情形同界适用于 $x^{-iv}dE(x)$。

对两素数项，按 $a\asymp A,b\asymp B,AB\asymp R$ 分段，$h_R(a)$ 及 $\theta/(\rho_R(x)\log x)$ 均有界且总变差有界，后者在乘积变量 $x=ab$ 上最后分部求和。分离 $ab\in J$ 只需一道 Perron，实部 $1/\log R$、高度 $R^5$。核的绝对积分 $O(\log R)$，乘积上原有的 $(ab)^{-it}$ 只把两边频率同时平移。非主情形两边相乘得 $O(\sqrt R K^C)$。平凡情形先按卷积恒等式分开，$\rho_R dx$ 给出准确的 $\theta D_t(J)$，余下 $(h_RE)*E$ 两边都已中心化，同样得根号。端点可挪到半整数，离散乘积在每个整数处的质量至多一，含连续因子的卷积在段附近有界密度。故挪动费用 $O(1)$，截断核误差 $\min(1,O(1/(R^5|\log(x/y)|)))$ 对连续部分积分也只费 $O(1)$，这里 $y$ 是挪后的边界。素数项直接用同一引理。跨段把 $\sqrt R$ 几何求和得到 (4.1)。

模 $q>1$ 的主特征会删掉与 $q$ 不互素的点。每段所有正边际点的素因子 $r>R^\tau$，故删除量除以 $\varphi(q)$ 后至多
\[
 \sum_{r\mid q,\ r>R^\tau}\frac{2R}{r\varphi(q)}
 \ll R^{1-2\tau}\log(2q).
\]
这里 $\varphi(q)\ge r-1$。结合特征正交即得 (4.2)。未除以 $\varphi(q)$ 的非本原主特征不在 (4.1) 内。

## 5　单列边界为何要删

[推过，用 RH] 此例允许自由选 $U$，取题设完整矩形。若把 $qv$ 在中央范围外的格点清零，此例失效。令 $v$ 为不小于 $U$ 的最小素数，取 $3Uv/2\le N<3Uv/2+U$，则题设 $V=\{v\}$。固定 $1<\lambda<3/2$，取 $q\in[U,\min(1.1,\lambda)U)$ 的素数。当 $N$ 扫这段时，$N-qv$ 的长度 $U$ 区间互不重叠，都在 $\asymp U^2$。由 [X102 TRACE §4 式 (7)](../X102/TRACE.md) 的光滑 Selberg 均方，除 $O(\log^2 U)$ 个区间外各有 $\gg U/\log U$ 个素数。确实在区间内部平移长 $U/4$ 的窗，坏区间各耗 $\gg U^3$ 均方，总预算 $O(U^3\log^2 U)$。该式的零点证明仍适用此窗长，高次幂逐指数至多常数项。奇素数对应偶 $N$，故有某个 $N$ 满足 $\gg |Q|/L$ 条边，此时单列归一范数 $\gg\sqrt L/S_N$。纯有限图中只需放 $\lceil |Q|S_N/L\rceil$ 条边，一阶比例正确而范数约 $\sqrt{L/S_N}$。这些盒都已被 $|Q||V|<N/L^4$ 排除。

## 6　同一张无限表在预给中心整段零和

[推过，用 GRH] 任给偶数列 $N_{j+1}\ge4N_j$。存在一张 $B:\mathbb N\to\{0,1\}$，同时满足 (4.1)、(4.2)（把 $w$ 换成 $B$）和
\[
                B(x)B(N_j-x)=0\quad(1\le x<N_j,\ \forall j).
\]
这覆盖所有正整数对。先将 $w(1)$ 与 $w(N_j/2)$ 置零，前缀损失 $O(\log Y)$。

在正整数上，对每个 $j$ 连边 $x+y=N_j,\ x<y$。从小到大加入中心。第 $j$ 轮每个旧点 $x\le N_{j-1}$ 只接一个新叶子 $N_j-x>N_{j-1}$。其余新点两两成对或孤立。故每个连通分量都是树，且将来的边永远不合并两个已有分量。根按自身边际抽，沿树对每个孩子 $y$ 用单独随机数。父 $x$ 已选则不录，未选则以 $w(y)/(1-w(x))$ 录入。第 4 节保证该概率不超过一，归纳得每个点的预定边际。自反点已清零。

**所有读数同时保留。** 记 $F(Y)$ 为各分量在 $[1,Y]$ 内点数的平方和。若 $N_{j-1}<Y\le N_j$，旧分量至多翻倍，新分量至多两点，故
\[
 F(Y)\le4 F(N_{j-1})+2Y\ll Y\log(2Y).
\]
最后一步在各中心递推，利用 $N_j\ge4N_{j-1}$。分量之间独立。给定任一模长至多一的系数列，按分量对实虚部用 Hoeffding，偏差超 $T$ 的概率至多 $4\exp(-cT^2/F(Y))$。

取 $Y,H$ 为不小于二的二次幂，$q\le H,\, |t|\le H$。前缀内全部整数端点、特征和互素余类及间距 $Y^{-3}$ 的频率网总数 $O(Y^5H^3)$。取 $T=C_0\sqrt Y\log(2YH)$，$C_0$ 足够大即使两重并合失败概率之和小于一。频率插值费用至多 $O(Y^{-2}\log Y)$。任意区间内离散和只按整数端点分类，连续主项已由第 4 节处理。将 $Y$ 和 $\max(2,q,|t|)$ 各自上舍入到二次幂即得同一实现的全体断言。

若要正对照，沿树把每条边的联合录入概率改成 $\min(w(x),w(y))$，即按这张二元联合表的条件概率抽取孩子。分量独立性和读数不变。每条未截去的真双素边以概率 $1-\theta$ 出现。对每个 $N_j$ 的表示总数也可按分量用同样的 Hoeffding 界，误差 $O(\sqrt{N_j}\log N_j)$。第 3 节的平均论证允许预选真双素行数 $\gg S_{N_j}N_j/\log^2 N_j$ 的这样的列。两张表因此能在同一列上给出零和与主项级正和。

**任意素因子阈值的两表差。** 给定 $1/4<\tau<1/2$，将第 4 节的参数改为 $0\le h\le1$ 光滑、支于 $(\tau,1/2)$ 内、$c_h>0$，并取 $0<\theta<\min(c_h,1/2)$。素数边际 $1-\theta$ 大于半，合数边际至多 $\theta/c_h+o(1)<1$，其余公式、主项和误差不变。边 $(x,y)$ 在两种构造中分别指定联合录入概率
\[
 j_-=\max(0,w(x)+w(y)-1),\qquad j_+=\min(w(x),w(y)).
\]
给定父点录入与否，孩子概率分别为 $j_\pm/w(x)$ 和 $(w(y)-j_\pm)/(1-w(x))$，零概率条件略过。两个端点都落在可实现范围，故整棵树仍有对应的分布。每条未截去的真双素边给 $j_+-j_-=\theta$，其余边贡献非负。记 $G_A(m)=\sum_{1\le x<m}A(x)A(m-x)$。按上述全体并合抽出两张表，得到
\[
 G_{B_+}(N_j)-G_{B_-}(N_j)
 \ \ge\ \theta G_P(N_j)-O(\sqrt{N_j}\log N_j).
\]
选第 3 节给的中心列即有主项级差。此版不要求下端全空。

对这些表还可直接按支撑补第 4 节略去的主特征。固定 $q>1$，每个 $r\mid q$ 在 $[R,2R)$ 上只有 $r>R^\tau$ 时才造成删除，至多 $2R/r$ 项。因此全体 $q>1$、实 $t$、$J\subset[2,Y]$ 的未除 $\varphi(q)$ 主特征额外误差 $\ll Y^{1-\tau}\log(2q)$。若只问随 $q$ 的增长，固定 $0<\sigma<1$ 时还有
\[
 \sum_{(n,q)>1}B_\pm(n)n^{-\sigma}
 \ll_{\sigma,\tau}\sum_{r\mid q}r^{(1-\sigma)/\tau-1}.
\]
这是因 $r\mid n$ 且 $B_\pm(n)>0$ 迫 $n<2r^{1/\tau}$，逐个 $r$ 求和即可。

**素模上的增长指数可同时取到。** 可在以上两种构造中都把 $h$ 的支撑改为 $[\tau,\tau_1]$，其中 $\tau_1<1/2$，在两端光滑平坦，在开区间严格正。第 4 节只需非零处 $v>\tau$ 和上端远离半长，故仍有效。保持各自要求的 $c_h$，全空版把 $\tau_1$ 取得足够接近半长。并合抽样时将全部零类也相对边际作偏差控制，网的大小阶数不变。

取任意固定 $v\in(\tau,\tau_1)$，大素数 $r$，$R=2^{\lfloor(\log_2 r)/v\rfloor}$。则 $\log r/\log R\to v$。段中 $n=rb$、$b$ 素的每点原边际 $\gg_v1$。PNT 给这些点 $\gg R/(r\log R)$ 个，远多于中点清零的 $O(\log R)$ 和抽样偏差 $O(\sqrt R\log R)$。于是每张表对固定 $0<\sigma<1$ 都有
\[
 \sum_{r\mid n}B(n)n^{-\sigma}\gg_v
 \frac{R^{1-\sigma}}{r\log R}
 =r^{(1-\sigma)/v-1+o(1)} .
\]
令 $v\downarrow\tau$，结合上界，对于每个趋于无穷的素数模均为 $r^{(1-\sigma)/\tau-1+o(1)}$。以 $-\log(1-n^{-\sigma})$ 代替 $n^{-\sigma}$ 同阶。这里是正实轴读数，未引入复频率的下界。
