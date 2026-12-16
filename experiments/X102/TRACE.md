# X102 · 两条同向直线上发出的合数字串，一条总量上界

[B] [推过，用 Dirichlet GRH]。取 [KERNEL](KERNEL.md) 给出的因子函数。把斜率从粗整数缩到素数，把两斜率的距离缩到略大于对数平方，把逐对正部改成一个总和。不同斜率、不同区间、不同因子数的偏差可以互相抵消。连比较总量也能预先算好。

## 1　只提出一个未知数列

令 N 为偶数，$L=\log N$，$I=[1/3,2/3]$。记
$$
 \rho=\varphi(N)/N,\quad S_N=\rho^{-1}\prod_{\ell\nmid N}
     \left(1-\frac1{(\ell-1)^2}\right),\quad
 g_N=\frac{L^2}{|I|NS_N}\sum_{x\in NI}1_{\mathbb P}(x)1_{\mathbb P}(N-x).
$$
字母 $\ell$ 在素数乘积中只取素数。固定
$$
 \gamma=3/8,\quad H=\lceil L^2\log L\rceil,\quad z=\lceil L^{12}\rceil,\quad
 \mathcal P=\{e^{\sqrt L}<p\le N^\gamma:p\text{ 素},\ p\nmid N\}.
$$
取非负光滑函数 $\psi$ 支撑在 $[0,1]$，积分一，例如归一化的 $\exp(-1/(u(1-u)))$，区间外取零。令
$$
             \kappa(t)=\int_{\mathbb R}\psi(v)\psi(v+t)\,dv .
$$
另有完全确定的非负短筛权 V，见 §2。

每个平方自由且至少有 $k_0=4$ 个素因子的整数 y 作一次随机操作。随机均匀排列它的 k 枚素因子，写 $t_i=\log q_i/\log y$。输出一个 k 元正整数字串 $(d_1,\ldots,d_k)$ 的概率规定为
$$
                          \prod_i(t_i/\sqrt2)^{d_i}.
$$
剩下的概率没有输出。分配的总概率为 $\prod_i t_i/(\sqrt2-t_i)\le(k-1)^{-k}$，由 $1-t_i=\sum_{j\ne i}t_j$ 和均值不等式得到。其他整数均无输出。令 $K(y,y')$ 为两次独立试验均有输出且串相同的概率。按几何级数，它恰好等于 KERNEL (1)。两个输入的素因子数必须相同。$C=C_{k_0}$ 为 KERNEL (2) 的常数，$C_4\in[.0000034425428089369530,.0000034425428089369531]$。

取 $p,p'\in\mathcal P$ 成有序对，$0<|p-p'|<H$。在同一整数 b 上读
$$
     y=N-pb,\quad y'=N-p'b,\quad J=NI/p\cap NI/p'.
$$
只在 $b\in J$、$P^-(yy')>z$ 时计数，$P^-$ 表示最小素因子。定义
$$
 {\cal T}_N=\frac1{NH S_N^2}\sum_{p,p'}(\log p)(\log p')
   \kappa((p-p')/H)\sum_{\substack{b\in J\\P^-(yy')>z}}
       V(b)(\log y)(\log y')K(y,y').                                      \tag{1}
$$
所有权都非负，求和没有任何双素项。斜率 p 是 $N-y$ 的真因子，$b\gg N^{5/8}$。每个差 $\Delta=y'-y$ 都是 b 的倍数。观察 $y,y'$ 的操作相同，两条直线都递减。

**定理。** 采用 Dirichlet GRH，有
$$
                        \liminf_{2\mid N}{\cal T}_N\ge C/8 .
$$
所求的附加假设仅为另一向
$$
                 \boxed{\ \limsup_{2\mid N}{\cal T}_N\le C/8.\ }            \tag{T}
$$
则 $\liminf g_N\ge .899201495316$，用 [X93 PAIRGAIN](../X93/PAIRGAIN.md)。只用 [X89 DIRECT](../X89/DIRECT.md) 的版本给 $\liminf g_N\ge .020415992$。若 $k_0=3$，用相应 $K,C_3$ 取 (T)，则 $g_N\to1$。

以上推论沿任意趋于无穷的偶数子列都成立。因此固定 $a<.899201495316$，存在 $\epsilon_a>0$，所有充分大偶数逐个满足
$$
       {\cal T}_N\le C/8+\epsilon_a\quad\Longrightarrow\quad g_N\ge a .
                                                                        \tag{2}
$$
否则沿一列使超额趋零且 $g_N<a$ 的偶数使用定理即可。这里的容差是存在式。上界 (T) 和可计算的有效容差均待研究。

## 2　固定一次的短筛

令 $P=\operatorname{rad}(N)\prod_{\ell\le z,\ell\nmid N}\ell,\ \rho_P=\varphi(P)/P$。对 $j=1,\ldots,\lceil\log L\rceil$，令 $D_j=N^{1/(256j)}$。置
$$
 \mathcal D_j=\{d\le D_j:\mu^2(d)=1,\ (d,P)=1\},\quad
 C_j'=\sum_{d\in\mathcal D_j}1/\varphi(d),\qquad
 \lambda_{j,d}=\frac d{C_j'}\sum_{\substack{r\in\mathcal D_j\\d\mid r}}
                             \frac{\mu(r/d)\mu(r)}{\varphi(r)},
$$
$$
 V(b)=1_{(b,P)=1}\sum_j2^{-j}\frac{C_j'}{\rho_P L}
                          \left(\sum_{d\mid b}\lambda_{j,d}\right)^2 .       \tag{3}
$$
最后的和只取 $d\in\mathcal D_j$。这一写法消去各级筛权自身的平均质量。任意固定 $\delta>0$，所有 $(b,N)=1,\ P^-(b)>N^\delta$ 的 b 都满足 $V(b)\gg_\delta1$。确实取一个 $1/(256j)<\delta$ 的固定 j，此时内和为一。按 [SELBERG §3](SELBERG.md) 的调和和下界 $C'_j\ge\rho_P\log D_j$，与 P 的大小无关。

令 $m=[d,e]$ 表示最小公倍数。由 Selberg 反演，
$$
  \sum_{d,e}\lambda_{j,d}\lambda_{j,e}/m=1/C'_j,\qquad
  \sum_{d,e}|\lambda_{j,d}\lambda_{j,e}|/m\ll L^3 .
$$
第二式用 $|\lambda_{j,d}|\le d/\varphi(d)$ 的逐素数乘积。且 $C'_j\ll L,\ \rho_P^{-1}\ll\log L$，后者用 Mertens 及 $\sum_{\ell\mid N,\ell>z}1/\ell\ll L/z$。从而 $V(b)\le N^{o(1)}$。记 $s_L=\sum_{j\le\lceil\log L\rceil}2^{-j}=1-o(1)$。

## 3　把模型项、混合项全部算出

置
$$
 w(y)=\prod_{\ell\le z,\ \ell\nmid N}
           \frac{\ell}{\ell-1}1_{\ell\nmid y},\quad
 B_z(h)=\prod_{\ell\le z,\ \ell\nmid N}
        \left(\frac{\ell}{\ell-1}\right)^2
         \left(1-\frac{2-1_{\ell\mid h}}{\ell-1}\right).
$$
对任一 [PAIRS (1)](PAIRS.md) 的非负固定光滑紧内形状 G，记 $\mathcal G(y)=(\log y)G(y)$，积分常数为 $c_G$。令 $B=N/p,\ h=p'-p$。一致地有
$$
\begin{aligned}
 \sum_{b\in J}V(b)w(y)w(y')&=\frac{s_L|J|}{L}B_z(h)+O(BL^{-6}),\\
 \rho\sum_{b\in J}V(b)\mathcal G(y)w(y')&=
                         c_G\frac{s_L|J|}{L}B_z(h)+O_G(BL^{-6}),\\
 \sum_{b\in NI/p}V(b)&=s_L|NI/p|/L+O(BL^{-6}),\\
 \rho\sum_{b\in NI/p}V(b)\mathcal G(y)&\ll_G B/L .
\end{aligned}                                                            \tag{4}
$$

说明与 SELBERG (4)–(5) 的差别。现在先筛掉 b 的所有 $\le z$ 素因子，故第一行局部在 $\ell-1$ 个单位中剔除 $2-1_{\ell\mid h}$ 个。若 $\ell=3,\ 3\nmid Nh$，局部可以为零。在第二行，不妨先不排除 $(b,N)>1$，保留 $\ell\le z,\ell\nmid N$ 对 b 的要求。因为在 $\mathcal G$ 有值的行，任何公共素数都整除 y，故至少 $N^\tau$，其中 $\tau>0$ 由形状支撑给定。在 $m\mid b$ 时这至多损失 $O_G((B N^{-\tau}/m+1)L\log L)$。这里 $(m,N)=1$。

固定 m，$m\le N^{1/128}$。在单式估计中 $y\equiv N\bmod pm$，额外小模来自 $b\not\equiv0$ 和 $y'\not\equiv0$。对 $\ell\le z,\ell\nmid N$，给定 $y\ne0\bmod\ell$，b 还要避开零和 $y'=0$ 对应的新类，比例同为 $1-(2-1_{\ell\mid h})/(\ell-1)$。此处只有一份 $\ell/(\ell-1)$，另一份被 $\rho_P/\rho$ 抵消。第一、二行在 $m\mid b$ 的主项于是分别为
$$
       \frac{\rho_P |J|}{m}B_z(h),\qquad
       c_G\frac{\rho_P |J|}{m}B_z(h)\frac p{\varphi(p)}\frac m{\varphi(m)}.
$$
末两个因子的积为 $1+O(L/z)$。第三行只保留 b 的单位条件，第四行一端模型每个 $\ell$ 的因子为 $1-(\ell-1)^{-2}$。

两次小模容斥可按 PAIRS §3 截到 $2\lceil\log L\rceil+O(1)$ 的相邻奇偶阶，固定 m 的 Euler 尾任意省对数。排除 $(b,N)>1$ 在普通计数中可直接容斥，代价至多 $\tau(N)=N^{o(1)}$。混合项用 PAIRS (3)，其角色移线论证原样给到 $pmN^{o(1)}\le N^{.40}$，因为全误差 $N^{1/2+o(1)}$ 与模数无关，有主项时仍除以 $\varphi(pm)$。取整及全误差乘回两重除数和的总代价至多 $N^{1/2+1/128+o(1)}\ll B L^{-10}$。其余误差用上面的 $L^3$ 界，$B_z(h)\ll(\log L)^2$，$L/z\ll L^{-11}$ 足够。对 j 乘回 (3)，得到 (4)。这同样给出
$$
     \sum_{b\in NI/p} V(b)(\rho \mathcal G(y)-c_G w(y))^2\ll_G B,           \tag{5}
$$
由 $\mathcal G^2\ll_G L\mathcal G$ 及 $w\ll\log L$。

## 4　算出斜率对的参考总量

写 $B_\infty=\rho S_N=\prod_{\ell\nmid N}(1-(\ell-1)^{-2})$，有
$$
 \frac1{NH}\sum_{p,p'}(\log p)(\log p')\kappa((p-p')/H)
          \sum_{b\in J}V(b)w(y)w(y')
       = |I|\gamma B_\infty^2+o(1).                                     \tag{6}
$$

先按 (4) 第一行。其误差按每个 p 平凡计 $2H$ 个邻居即足够。$|J|=|I|N/p+O(NH/p^2)$，误差同样可忽略。下面说明局部乘积如何平均。

**固定模数上的两份斜率。** 固定 q，对每个单位类 a，在 $T\le x\le2T,\ T\ge e^{\sqrt L}/2,\ T\le N^\gamma$ 上用
$$
 \int_T^{2T}\left|
   \sum_{p\equiv a\bmod q}(\log p)\psi((p-x)/H)
             -\frac H{\varphi(q)}\right|^2dx\ll_{q,\psi} TH\log^2(2T).
                                                                        \tag{7}
$$
这是固定模数的光滑 Selberg 短区间均方。相关的方差问题见 [Goldston–Yıldırım](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/2A642B29431D84EB19FB1FD635998E51/S0008414X00019465a.pdf/primes-in-short-segments-of-arithmetic-progressions.pdf#page=1)。为明确使用 GRH 的强度，直接用显式公式说明 (7)。把素数换成 $\Lambda$ 时，高次幂的均方费用至多 $T^{1/2}H^3\log^{O(1)} T$。对固定模字符，主极点给所列主项。实部为 $1/2$、高度为 v 的零点项为
$$
             H x^{-1/2+iv}\int\psi(u)(1+Hu/x)^{-1/2+iv}\,du.
$$
将 x 积分上界光滑扩到 $[T/2,3T]$。积分因子及其前两阶 $x\partial_x$ 导数都 $\ll_A(1+|v|H/T)^{-A}$，由 u 分部积分。两个零点交叉项按 $\log x$ 分部，至多
$$
 C_A H^2(1+|v|H/T)^{-A}(1+|v'|H/T)^{-A}(1+|v-v'|)^{-2}.
$$
按单位高度零点数 $O_q(\log(2+|v|))$ 求和即得 (7)。平凡零点和有限坏欧拉因子贡献更小。

乘两个这样的和，以 $dx/x$ 积分再除 H，产生所需 $\kappa((p-p')/H)/p$，因 $|x-p|\le H$ 可把分母换成 p。整段两端各 H 长的裁剪误差忽略不计。$H/\log^2(2T)\to\infty$ 一致，故在 $(HL)^{-1}$ 归一化下，任意两个固定单位类的主项为 $\gamma/\varphi(q)^2$。对角贡献 $O(L/H)$。在一个固定素数 $\ell\nmid N$ 上，两个独立单位同类的概率为 $1/(\ell-1)$，所以 $B_z$ 中相应因子的平均为 $(1-(\ell-1)^{-2})^2$。

**截断的尾。** 对 $\ell>R\ge5$，不整除 h 的因子为 $1+O(1/\ell^2)$，整除 h 时为 $1+O(1/\ell)$。在每个二倍段 $T\le p<2T$，固定 $0<|h|\le H$ 的双素斜率个数由常规二元上界筛至多
$$
             \ll\frac T{\log^2 T}\prod_{\ell\mid h}(1+C_1/\ell).
$$
这与 [SELBERG §3](SELBERG.md) 使用的上界相同。乘回 $\log p\log p'$ 后，截尾的平均误差 $\ll \sum_{\ell>R}\ell^{-2}$，因为
$\prod_{\ell\mid h}(1+C_2/\ell)$ 平均有界，条件 $\ell\mid h$ 下的未归一平均再多 $O(1/\ell)$，展开平方自由除数和即得。先固定 R 再令其趋于无穷即可。所有子积的控制对 N 一致，(6) 得证。此处的 $|I|\gamma=1/8$。

## 5　总量之差为何不能为负

按 KERNEL (4) 记指标 $\alpha=(k,m)$，权 $\omega_\alpha=2^{-k-|m|}$，形状 $G_\alpha$。取有限多个指标，给各自的形状乘一个 $[0,1]$ 内的光滑紧内截断，所得记 $G_\alpha'$，相应常数 $c_\alpha'$。置
$$
 R_\alpha(p,b)=1_{pb\in NI}
  (\rho \log(N-pb)G_\alpha'(N-pb)-c_\alpha'w(N-pb)).
$$
区间外直接取零。写
$$
 {\cal E}_\alpha=\frac1{NH^2}\int_{\mathbb R}
    \sum_b V(b)\left|\sum_{p\in\mathcal P}(\log p)
                   \psi((p-x)/H)R_\alpha(p,b)\right|^2dx .
$$
非负是这里保留所有偏差抵消的理由。对角用 (5) 付款 $O_{G_\alpha'}(L^2/H)=o(1)$。非对角中的混合项由 (4) 恰好抵去两份模型主项，余下一份负号模型。有限多个双 G 项非负，其加权和不超过 K，因为截断只会减少取值且固定紧内支撑保证 $P^-(yy')>z$。用 (6) 得
$$
 0\le\sum_\alpha \omega_\alpha{\cal E}_\alpha
 \le B_\infty^2\left({\cal T}_N-\frac18\sum_\alpha
                            \omega_\alpha(c_\alpha')^2\right)+o(1).        \tag{8}
$$
$B_\infty$ 有绝对正下界。耗尽指标并撤掉截断，给出 $\liminf{\cal T}_N\ge C/8$。若 (T) 成立，(8) 同时控制任一保留坐标的平方费用，右端只需支付未保留的比较常数尾。

## 6　为何一个总量控制任意紧内形状

给定另一端 $\ell\ge3$ 枚素因子的光滑紧内形状 F。按 PAIRS §4 用最短片选素数 p，再分离出有限项 $u(\log p/L)v_b$。被选片可限制在 $(\delta,.35)$，其中 $\delta>0$ 由 F 固定，u 光滑。其余 b 为固定数目大素数之积，$P^-(b)>N^\delta$，$|v_b|\ll_F1$，每个二倍段 $[B,2B)$ 有 $\sum|v_b|^2\ll_F B/L$。与 N 共因子的项、重复大素数的项都可用固定幂节省删去。故 (3) 在所用 b 上有固定正下界。

把 $u(\log p/L)$ 写成 $(\log p)f(p)$，其中 $f(x)=u(\log x/L)/\log x$。在下式用卷积 $\int f(x)\psi((p-x)/H)dx/H$ 代替 $f(p)$，误差为 $O_F(H N^{-\delta}/L)$，总误差 $o(N/L)$。在 $(x,b)$ 上 Cauchy 给
$$
 \left|\sum_{p,b}u(\log p/L)v_bR_\alpha(p,b)\right|
  \ \le\ (N{\cal E}_\alpha)^{1/2}
    \left(\int |f(x)|^2\sum_{b\asymp N/x,V(b)>0}
                        \frac{|v_b|^2}{V(b)}\,dx\right)^{1/2}+o(N/L)
  \ \ll_F\ \frac NL\sqrt{{\cal E}_\alpha}+o(N/L).
$$
最后一步用 $|f|\ll_F1/L$、$O(L)$ 个二倍段和 b 上的二矩。常数与右端形状的截断无关。

因此沿 (T) 成立的偶数列，对任意固定 F 与 $\alpha$，先取其余指标充分多、截断充分小，用 (8) 控制上式，再按 KERNEL §§3–4 的 $\prod t_i$ 包络去掉 $\alpha$ 自身截断，得到 $[F,G_\alpha]\to c_Fc_\alpha$。左端小筛主项按 PAIRS §4 计算。每个紧内 G 除以 $\prod t_i$ 后可用对称多项式逼近，于是 $[F,G]\to c_F c_G$。若使用有限分离逼近 F，先把逼近固定，令 N 和右侧的指标、截断完成前述极限，再把 F 的逼近误差送零。最后按 PAIRS §4 使用高层归约，得到 §1 的各个结论。

(1) 的读取方式和一条逐中心卷积有不同的可攻击位置。在 $b,p,p'$ 确定后留下两枚斜率同向、间距至多 $bH$ 的合数。它们的联合上界仍未知。(8) 说明若某一层存在足以改变双素下界的系统偏差，整张表在这项固定总量中必留下正成本。
