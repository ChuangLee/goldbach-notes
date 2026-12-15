# [B] X51　负有理标记的独立复核与临界估计

[推过] 写 $z=-a/b$，$a,b$ 为互素正整数，$0\le\theta,\eta\le1$。固定大偶数 $N$，$n=N-p$，$N/3<p<N/2$，$p$ 素。两张无重数子表之差记为 $W$，可以允许非平方自由行。令 $L=\log N$，$T=N/L^2$，$S=S(N)$ 如 [X50 §1](../../X50/RESULTS.md)。已知
$$
 \sum_{d\mid n} W(n)=0\quad(d\le N^\theta),\qquad
 \sum_{d\mid n} z^{\omega(n)}W(n)=0\quad(d\le N^\eta).
 \tag{1}
$$
两式中都对窗口内 $n$ 求和。设 $H=a(1-\theta)+b(1-\eta)$。

* 当 $\theta,\eta<1$ 且 $H>1$，Jack 方案可在几乎所有偶数 $N$ 上构造 (1)，且两边素数行数差 $\gg_{a,b,\theta,\eta}ST$。可全部用平方自由行。
* 当 $H<1$，颜色卷积与光滑分割给 $O_{a,b,\theta,\eta}(ST/L)$ 误差。当 **$H=1$ 且 $a<2b$**，第 5 节对 $a<b$、第 6 节对 $b\le a<2b$ 给 $o(ST)$。这两个上界均对每个大偶数、所有子表一致，允许任意 $|W|\le1$。对临界参数 $a\ge2b$ 此处不下结论。$a=b=1$ 的旧线索见 §7。
* 端点须单列。任一读数给到指数 $1$ 即可由全体除数倍数关系倒演出 $W$，因为 $z\ne0$。即便 $H>1$，也不能因此声称有反例。
* 有限标签模型的不可行性在 $H=1$ 已由严格短锁给出，甚至允许不等标签权。这项结论不以实际匿名表能访问标签为前提。

[引用和逐式复算](jack-prior.json)。主文仅取 Jack 的经典内积、三角性和特殊值，另用 [置换复核](permutation-referee.md) 的解析输入。

## 1　有限模型，逐一检查两个理想

$m$ 个标签上的集合分拆记为 $\pi$。固定若干不交块作锁，余 $j$ 个标签时，普通扩展和要求为零的范围是 $j>r$，标记扩展和要求为零的范围是 $j>s$。标记每个扩展的系数为 $z^{|\pi|}$。假设 $r,s\ge0$。若只关心单块权非零，无损地对标签取均匀重排，因为所有锁都在要求内。重排后权只依块大小多重集。用幂和变量 $p_i$，令 $P_i=-(i-1)!p_i$，齐次次数为 $i$。把同形权写成齐次次数 $m$ 上的线性泛函
$$
  w(\pi)=\ell\left(\prod_{B\in\pi}P_{|B|}\right).
$$
普通及标记的残余完整分拆多项式的指数生成函数为
$$
 \exp\left(\sum_{i\ge1}P_i u^i/i!\right)
   =\exp\left(-\sum_{i\ge1}p_i u^i/i\right)
   =\sum_{i\ge0}(-1)^i e_i u^i,
$$
$$
 \exp\left(z\sum_{i\ge1}P_i u^i/i!\right)
  =\exp\left(\sum_{i\ge1}\frac{p_i u^i}{i\alpha}\right)
  =\sum_{i\ge0}g_i^{(\alpha)}u^i,\qquad \alpha=b/a.
$$
锁内已有的 $z^{\#\mathrm{锁块}}$ 只乘一个非零常数。每一种锁形给低次数单项式，随锁形遍历所需全部次数的基。因此两类约束恰是 $\ell$ 湮灭
$$
 (e_j:j>r)_m+(g_j^{(\alpha)}:j>s)_m.                       \tag{2}
$$

取 [Stanley 1989，式 (3) 和定理 1.1，印页 77](https://math.mit.edu/~rstan/pubs/pubfiles/73.pdf#page=2) 的内积
$\langle p_\lambda,p_\mu\rangle_\alpha=1_{\lambda=\mu}z_\lambda\alpha^{\ell(\lambda)}$，
此处 $z_\lambda=\prod_i i^{m_i}m_i!$ 与标记常数 $z$ 无关。$\alpha>0$ 时内积正定。第一理想是限到 $r$ 个变量的核，由 $\ell(\lambda)>r$ 的单项对称函数 $m_\lambda$ 张成。Jack 三角性使之也由同一标签的 $J_\lambda^{(\alpha)}$ 张成，因 $\mu\le\lambda$ 的支配序蕴含 $\ell(\mu)\ge\ell(\lambda)$。第二理想由 $\lambda_1>s$ 的乘积 $g_\lambda$ 张成。由再生核
$$
 \exp\left(\sum_{i\ge1}p_i(X)p_i(Y)/(i\alpha)\right)
 =\sum_\lambda g_\lambda(X)m_\lambda(Y)
$$
知 $g_\lambda$ 与 $m_\lambda$ 对偶。第二理想正交补即 $\lambda_1\le s$ 的 $m_\lambda$ 之张成空间，依三角性也可换成同指标的 Jack 基。两者相交，恰好保留 $\ell(\lambda)\le r,\lambda_1\le s$ 的 Jack 基。这里 $r$ 限行数，$s$ 限列数。正有理参数也可直接按支配序的一个线性延拓作有理 Gram–Schmidt，正定性保证分母非零，所用的单首项归一化不影响零点。

## 2　单块检出、均匀标签和不均匀标签

[Stanley 定理 5.4，印页 93](https://math.mit.edu/~rstan/pubs/pubfiles/73.pdf#page=18) 给
$$
 J_\lambda^{(\alpha)}(1^u)=\prod_{(i,j)\in\lambda}
                      (u-(i-1)+\alpha(j-1)).
$$
在幂和展开中令每个 $p_i=u$，一次项仅来自 $p_m$。故 $\langle J_\lambda,p_m\rangle_\alpha$ 非零当且仅当除左上角外没有 $(i-1)=\alpha(j-1)$。$\alpha=b/a$ 既约，首个禁格为第 $b+1$ 行、第 $a+1$ 列。若任何更远的共线格出现，该格也已出现。此幂和选择规则亦见 [Ha 1994，式 (11)–(13)](https://arxiv.org/pdf/cond-mat/9405063#page=6)，取其 $\lambda=a/b$。应按式 (12) 的逐格乘积判零，不能把紧随其后的物理叙述读成全图的总行数或总列数各自受限。

在 $r$ 行 $s$ 列内删去禁格及其东南的所有格，最大可用面积为
$$
  rs-(r-b)_+(s-a)_+.                                         \tag{3}
$$
逐次删去外角可达其下每个正次数。故存在一组满足全部条件且 $w_*\ne0$ 的权，当且仅当 $m$ 不超过 (3)。必要性使用全部正交补，充分性只需其中一个指标。单块权为 $-(m-1)!\ell(p_m)$。有理权乘共同分母可取整数。

当 $H>1$ 且 $\theta,\eta<1$，取充分大的固定 $m$，
$$
 r=m-\lfloor m\theta\rfloor-1,\qquad
 s=m-\lfloor m\eta\rfloor-1.
$$
此时 $r\ge b,s\ge a$，面积等于 $ar+bs-ab=mH-O_{a,b}(1)>m$。标签指数在 $1/m$ 附近留固定开盒。任意对应 $\lfloor m\theta\rfloor+1$ 个或更多标签的已锁素数积都超过 $N^\theta$，标记侧同理。特别是 $m\theta$ 为整数时，要对覆盖恰好 $m\theta$ 个标签的锁也给足相消。对保留权非零的分拆用 [克隆规则和短格装填](simultaneous-prior.md)，各锁扩展的计数共同乘 $M^{j-1}$，标记端因同一分拆的所有行都有恰好 $|\pi|$ 枚素因子而完整保留系数。装填所需的支持互异、锁行后投影互异、模小素数可同时避零在删掉零权分拆后仍保持。结论对任意固定 $A>0$ 允许 $O_A(X/\log^A X)$ 个 $[X,2X]$ 中的例外目标。标记 $|z|^{\omega(n)}$ 在这些固定 $m$ 的行上有界，所以任意商区间的加强亦保持。

**另一方向的纯组合证明。** 允许每个标签具任意正质量，总和为 $1$。普通或标记的锁只需覆盖质量严格小于 $\theta$ 或 $\eta$ 即须相消。给整块独立着 $k=a+b$ 色，颜色权
$$
 c_1=\cdots=c_a=1,\qquad c_{a+1}=\cdots=c_k=z .
$$
令 $t_i$ 为第 $i$ 色总质量，$\theta_i$ 为该色相应的 $\theta$ 或 $\eta$，$\rho_i=1-\theta_i$。因 $\sum c_i=0$，对每个分拆有
$$
 \sum_{\rm 着色}(t_1-\rho_1)\prod_{B\in\pi}c_{\mathrm{色}(B)}
   =1_{|\pi|=1}.
$$
若 $H=\sum_i\rho_i\le1$，左端每个非零项至少有一个 $t_i>\rho_i$，因为全相等时 $t_1-\rho_1=0$。先按标签的着色分组，取最先满足此不等式的颜色 $i$。固定其他颜色的块分拆，其合并为质量 $1-t_i<\theta_i$ 的锁。其余全部补全恰给普通或标记扩展和，故 $w_*=0$。这也给出不使用 Jack 的必要性，且适用不对称权。


## 3　整数上的可读光滑项

保留 $k,c_i,\rho_i$ 的记号。在 $H=1$ 排除一侧读到 $N$ 的平凡情形后，所有 $\rho_i$ 严格正，令 $\rho_*=\min_i\rho_i$。每个不同素数的完整幂 $q^e\Vert n$ 只交给一种颜色。以 $d_i$ 为第 $i$ 色各幂之积，$t_i=\log d_i/L$，$u(q^e)=\log(q^e)/L$。因此 $\prod d_i=n$ 且两两互素。记
$$
 \mathcal C_n(F)=\sum_{\rm 着色}\left(\prod_i c_i^{\omega(d_i)}\right)
                       F(t_1,\ldots,t_k),\qquad
 \lambda_n=\log n/L.
$$
逐个素数幂对 $t_1$ 的贡献展开，其余因子各给 $\sum_i c_i=0$。于是
$$
 \mathcal C_n(t_1-\rho_1)=\lambda_n 1_{\omega(n)=1}.           \tag{4}
$$
高次素数幂只有 $O(\sqrt N L)$ 行，素数行总数 $\ll ST$ 由双素数上筛给出。故以 (4) 替代素数指标的总绝对误差为 $O(ST/L)$。

以下各处先固定 $0<h<\rho_*/(100k)$，再让 $N\to\infty$。$\sum_i t_i=\lambda_n=1+O(1/L)$。取光滑函数 $\chi$，在单位无穷范数球内等于一，在半径二之外等于零。若 $H=1$，留下中心项
$$
 G_h(\mathbf t)=(t_1-\rho_1)\chi((\mathbf t-\rho)/h)
               =h\Phi((\mathbf t-\rho)/h),\quad \Phi(v)=v_1\chi(v).
$$
若 $H<1$ 则 $G_h=0$，只需取 $h$ 也小于 $(1-H)/(100k)$。剩下的 $t_1-\rho_1-G_h$ 在 $[0,1]^k$ 和 $|\sum t_i-1|\le h/4$ 的交内，非零处必有 $t_i>\rho_i+h/(3k)$。用有限光滑分割将其写成 $\sum_i F_i$，各 $F_i$ 光滑紧支，支于 $t_i>\rho_i+h/(4k)$。可先用一维平滑跃迁函数作用于每个 $t_i-\rho_i$，除以它们的和，在余项恒零的邻域略去分母，再在整个小带外截断。

在 $F_i$ 中以 $1-\sum_{j\ne i}t_j$ 代第 $i$ 自变量得到 $\widehat F_i$，这一项只用 $d=\prod_{j\ne i}d_j\le N^{\theta_i-h/(4k)}$。固定其他各色互素分拆，由 $\gcd(d,n/d)=1$，
$$
 c_i^{\omega(n/d)}=c_i^{-\omega(d)}c_i^{\omega(n)}.
$$
因此先把 $\gcd(d,n/d)=1$ 的指标写成 $\sum_{e\mid d,\ e\mid n/d}\mu(e)$，用右侧表达乘这个指标。每个 $e\le N^{h/(4k)}$ 都只要 (1) 的模数 $de$。其余项意味着 $e^2\mid n$，逐行所有外系数、分拆数和除数数目的乘积至多 $\tau(n)^{O_{a,b}(1)}=N^{o(1)}$。故全部遗漏 $\ll N^{1-h/(4k)+o(1)}$。平方自由表没有该遗漏。

代值误差 $F_i-\widehat F_i=(\lambda_n-1)R_i(\mathbf t)$，其中 $R_i$ 用沿第 $i$ 坐标的导数积分给出，在 $[0,1]^k$ 上可取固定光滑紧支延拓。对每个固定光滑紧支 $R$ 有
$$
 \sum_{n\ {\rm 真实行}}|\mathcal C_n(R)|\ll_R ST.             \tag{5}
$$
下节给出证明。于是全部代值误差在 $H=1$ 为 $O_h(ST/L)$，在 $H<1$ 取固定 $h$ 即得所述上界。全程没有对 (1) 增加商区间或额外对数加权的假设。

## 4　小素数幂端的 Fourier 控制

写 $e(x)=\exp(2\pi i x)$，$\xi\in\mathbb R^k$，$K=1+\|\xi\|_\infty$。因 $\sum c_i=0$，
$$
 \left|\sum_i c_i e(\xi_i u/h)\right|
 \le C_{a,b}\min(1,Ku/h).
$$
设 $U_h(n)=\sum_{q^e\Vert n,\ u(q^e)\le h}u(q^e)$。对 $0<h\le1$、$N$ 足够大，有仅依颜色权的 $C$ 使
$$
 \sum_{n\ {\rm 真实行}} \exp(U_h(n)/h)
                 \prod_{q^e\Vert n} C_{a,b}\min(1,Ku(q^e)/h)
       \ll ST (K/h)^C .                                       \tag{6}
$$

这里直接沿 [rankin-check §1](rankin-check.md) 证明。以 $Q=P^+(n)$、$v=n/Q$，按二倍数 $j\le L/\log Q<2j$ 分层。对固定 $v$，由 [X50 §4](../../X50/RESULTS.md) 的两线性式上筛，
$$
 \#\{Q:\ Q,N-vQ\ {\rm 素},\ N/2<vQ<2N/3\}
 \ll\frac{SN}{\varphi(v)\log^2(2N/v)}.                       \tag{7}
$$
这里 $N-vQ>N/3$，所以它不整除 $N$，$\gcd(v,N)=1$。$v$ 为奇数。对 $Q,N-vQ$ 的坏根数在奇素数不整除 $vN$ 时为二，否则为一，$2$ 处为一。局部因子由 $S\,v/\varphi(v)$ 的常倍控制，极短段直接用总长度即可。原上筛见 [Ford 讲义定理 2.5](https://ford126.web.illinois.edu/sieve2023.pdf#page=19)。在第 $j$ 层 (7) 右侧 $\ll ST j^2/\varphi(v)$。删掉一枚 $Q$ 后若它仍在 $v$ 中，指数从 $e+1$ 到 $e$，用 $e+1\le2e$；每个小幂的指数倾斜至多 $\exp(1)$。故左端被估权至多为常数乘 $\prod_{q^e\Vert v} C'\min(1,Ku(q^e)/h)$。

取 $\sigma=j/(8L)$，由 $v>N/(2Q)$ 得 $1\ll v^\sigma\exp(-j/8)$，并且 $P^+(v)\le N^{1/j}$。放开 $v$ 的大小后，Euler 积的对数至多
$$
 C'\sum_{q\le N^{1/j}}\sum_{e\ge1}
 \frac{q^{e\sigma}}{\varphi(q^e)}\min(1,Ke\log q/(hL))
   \ll_{a,b} 1+\log(K/h).
$$
确实，$\sigma\le 1/(8\log3)<1/4$，高次幂和有界。一次项中 $q^\sigma\le\exp(1/8)$，在 $N^{h/K}$ 处分开用素数 Mertens 两式；若切点小于 $2$，则 $\log L\le\log(K/h)+O(1)$。求和 $\sum_j j^2\exp(-j/8)$ 即证 (6)。取 $h=1$，将 $R$ Fourier 反演，固定频率下各素数幂的颜色因子独立，$\widehat R$ 快速衰减，得到 (5)。

## 5　临界处 $b>a$ 的中心估计

目标是
$$
 \limsup_{N\to\infty,\ 2\mid N}(ST)^{-1}
 \sum_{n\ {\rm 真实行}}|\mathcal C_n(G_h)|
 \ll h^{b-a}(1+\log(1/h)).                                    \tag{8}
$$
称 $u(q^e)>h$ 的完整幂为大幂。若大幂中有 $e\ge2$，其行总数至多
$N\sum_{q^e>N^h,e\ge2}q^{-e}\ll_h N^{1-h/2}\log N$。可按幂指数求和，或对 $q>N^{h/2}$ 直接求平方尾，对较小 $q$ 从首个超过 $N^h$ 的幂开始求几何级数。每行代价至多 $\max(1,2a)^{\omega(n)}=N^{o(1)}$，固定 $h$ 时可舍。对 $U_h\ge\rho_*/4$ 的行，将 $G_h$ 作缩放 Fourier 反演，用 (6) 得归一化代价 $\ll h^{1-C}\exp(-\rho_*/(4h))$。以下只剩每枚大幂均为一次素数，且 $U_h<\rho_*/4$ 的情形。

按 $J\ge0$ 整数分 $Jh\le U_h<(J+1)h$。对每个 $n$ 先把所有大素数着色，令 $\mathcal P_i$ 是分给色 $i$ 的大素数集合，$T_i=\sum_{q\in\mathcal P_i}u(q)$。中心支撑要求
$$
  \rho_i-(J+3)h\le T_i\le\rho_i+2h,\qquad T_i\ge\rho_*/2 .   \tag{9}
$$
若 (9) 不成立，无论小幂如何分派都没有贡献。保留这条必要条件，对小幂着色的和才作 Fourier 反演。由第 4 节的消去，绝对代价至多
$$
 h\prod_i |c_i|^{|\mathcal P_i|}
       \int_{\mathbb R^k}|\widehat\Phi(\xi)|
       \prod_{q^e\Vert n,\ u(q^e)\le h}
              C_{a,b}\min(1,Ku(q^e)/h)\,d\xi .                \tag{10}
$$
此步允许舍弃不可行的大素数分配，保留的小幂着色在积分内全部求和。若在积分前把小幂的符号逐项放掉，会损失关键节省。

由 (9) 可插入上界
$$
 1\le C_\rho |\mathcal P_1|\sum_{p_1\in\mathcal P_1} u(p_1)^2
                 \prod_{i=2}^k\sum_{p_i\in\mathcal P_i}u(p_i).
                                                                    \tag{11}
$$
第一色使用 Cauchy，其余使用 $T_i$ 下界。展开 (11)，各色指定一枚素数 $p_i$。固定全部其余因子 $v=n/p_1$，先用 (7)。次数平方正好抵消分母，
$$
 \sum_{p_1:\ p_1,\ N-vp_1\ {\rm 素},\ N/2<vp_1<2N/3}
             u(p_1)^2\ll ST/\varphi(v).
$$
这里 $p_1$ 不必是最大素因子，且 $|\mathcal P_1|$ 等于一加其余第一色大素数的个数。余下可去掉不同组素数之间的不等限制来上估，先用唯一分解把 $1/\varphi(v)$ 拆成各独立因子的积。

对 $i=2,\dots,k$，固定所有未指定的大素数后，(9) 使 $u(p_i)$ 落入一个长至多 $(J+5)h$ 的区间 $I_i$。由于
$$
 \sum_{p>N^h,\ p\le N,\ u(p)\in I_i}
          \frac{u(p)}{\varphi(p)}
       \ll |I_i|+1/L\ll(J+5)h ,
$$
这些指定素数合计给 $O_{a,b}(((J+5)h)^{k-1})$。该和只需 $\sum_{p\le y}\log p/(p-1)=\log y+O(1)$。所有未指定的大素数及其颜色给
$$
 \prod_{N^h<p\le N}\left(1+\frac{\sum_i|c_i|}{p-1}\right)
       \ll h^{-2a}.
$$
$|\mathcal P_1|$ 的额外乘数通过展开再指定至多一个未指定素数，至多多付 $O(1+\log(1/h))$。

最后小幂用 $1_{U_h\ge Jh}\le \exp(-J)\exp(U_h/h)$。其 Euler 积受
$$
 \prod_{q\le N^h}\left(
 1+\sum_{\substack{e\ge1\\ q^e\le N^h}}
 \frac{\exp(u(q^e)/h)C_{a,b}\min(1,Ku(q^e)/h)}{\varphi(q^e)}
                  \right)
    \ll_{a,b} (1+K)^C
$$
控制。同 (6)，一次项只在 $N^{h/K}$ 和 $N^h$ 之间产生对数，故没有 $h^{-C}$。所有对 $\xi$ 的损失被 $\widehat\Phi$ 的快速衰减吸收。综上 (10)–(11) 的归一化代价至多
$$
 C h\sum_{J\ge0}\exp(-J)((J+5)h)^{k-1}
        h^{-2a}(1+\log(1/h))
 \ll h^{b-a}(1+\log(1/h)).
$$
得到 (8)。先 $N\to\infty$，后 $h\downarrow0$，连同第 3 节得临界 $b>a$ 时的 $o(ST)$。若 $b\le a$，当前大素数取绝对值的预算已经没有正幂余量。第 6 节改用二次矩。

同一论证允许两类相等只在各自指数之下的每个固定严格次幂上成立，因为每个固定 $h$ 的读数都可额外截 $e\le N^{h/(8k)}$，留出严格余量。

## 6　临界加强到 $b\le a<2b$

仍假设 $H=1$ 和 $\rho_*>0$。此节保留不同颜色在小幂端同一频率上的交叉项。令
$$
 \tau=\sqrt{a^2+a},\qquad \Delta=a/2+b-\tau.
$$
当 $b\le a<2b$，由 $2b\ge a+1$ 及 $\sqrt{a^2+a}<a+1/2$ 知 $\Delta>0$。下证
$$
 \limsup_{N\to\infty,\ 2\mid N}(ST)^{-1}
  \sum_{n\ {\rm 真实行}}|\mathcal C_n(G_h)|
       \ll h^\Delta (1+\log(1/h))^{O_{a,b}(1)} .               \tag{12}
$$
以 $a=b=1$ 为例，$\Delta=3/2-\sqrt2$。这个指数也见于 [Aquila，定理 6](https://hexagonmath.org/pdf/2611.01251v1#page=9)，其输入是有界比较权与区间读数。本节借用小部件平移后估计二次矩的思路，直接在真实反射整数上给出多色证明。

### 6.1　先积分 $k-1$ 个可平移的坐标

用 (5) 及第 3 节的导数积分，把 $G_h$ 第一坐标改为 $1-\sum_{i=2}^k t_i$。固定 $h$ 时总绝对误差 $O_h(ST/L)$。因 $\sum\rho_i=1$，改后写成
$$
 h\Psi((\mathbf t'-\rho')/h),\qquad
 \mathbf t'=(t_2,\ldots,t_k),\quad \rho'=(\rho_2,\ldots,\rho_k),
$$
$\Psi$ 是 $\mathbb R^{k-1}$ 上一个固定光滑紧支函数。取
$y=(\log(1/h))^{-2}$，限 $h$ 足够小，使 $h<y<\rho_*/10$。本节以 $y$ 分大小幂。照第 5 节舍去大幂中的高次项。小幂总重 $U_y\ge\rho_*/4$ 的行用 (6)，把其中的分界换成 $y$、频率放大 $y/h$ 倍，归一化代价 $\ll h^{-C}\exp(-\rho_*/(4y))$，小于任意固定 $h$ 的正幂。

剩下的行若有贡献，则每色的大素数总重 $\ge\rho_*/2$，包括第一色，因为原 $\lambda_n=1+O(1/L)$。以 $g$ 表示全部小幂乘积。对其着色定义
$$
 K_g(v)=\sum_{\text{小幂着色}}\left(\prod_i c_i^{\omega(g_i)}\right)
           h\Psi((v+(\log g_i/L)_{i=2}^k-\rho')/h).
$$
注意 $K_g$ 只依各小幂和它们的着色和。固定所有大素数的着色，可在其余 $k-1$ 色的大素数总重处直接取 $|K_g|$。先用 (11) 和 (7) 消去第一色指定的大素数 $p_1$。其余各色各指定一个 $p_i>N^y$，此时它们的总贡献由平移积分
$$
 \int_{[y,1]^{k-1}}\!\! |K_g(v+x)|\prod_{i=2}^k d\nu_N(x_i),
 \qquad
 \nu_N=\sum_{N^y<p\le N}\frac{u(p)}{p-1}\delta_{u(p)}
$$
控制，$v$ 吸收未指定大素数的总重。因取绝对值，指定素数可放开互异和剩余乘积条件。原本只保留可行的大素数分配，放开后对新的自变量也使用同一个非负被积函数。

**从离散积分转到连续积分。** $\nu_N$ 在 $[y,1]$ 的任一区间上与长度之差 $O(1/L)$。逐坐标分部求和，再用 Cauchy，以上积分至多
$$
 \|K_g\|_{L^2(\mathbb R^{k-1})}
 + O_k\left((\|K_g\|_\infty+\|\nabla K_g\|_\infty)/L\right).
$$
平移 $v$ 不影响此式。即使 $K_g$ 有零点，绝对值的 Lipschitz 界仍成立。总误差中不能使用粗界 $(2a)^{\omega(g)}$。对 $K_g$ 及一阶导数先作 Fourier 反演，设 $\xi_1=0$，
$$
 R_\xi(v)=\sum_{i=1}^k c_i e(\xi_i v),\qquad
 |R_\xi(v)|\ll_{a,b}\min(1,(1+\|\xi\|)v).
$$
取 $g$ 遍历每个完整幂都 $\le N^y$ 的全部正整数，包括 $1$，可不限制 $g$ 总大小。Euler 积给
$$
 \sum_g \frac{\prod_{q^e\Vert g}|R_\xi(u(q^e)/h)|}{\varphi(g)}
       \ll_{a,b} ((1+\|\xi\|)/h)^C
$$
如 (6) 的乘积估计。$\widehat\Psi$ 快速衰减，故这些导数上确界按 $1/\varphi(g)$ 求和只损 $O_h(1)$。未指定的大素数按第 5 节求和至多损 $O(y^{-2a}(1+\log(1/y)))$，于是固定 $h$ 的离散误差在极限内为零。剩下只需证明
$$
 \limsup_{N\to\infty}\sum_g\frac{\|K_g\|_2}{\varphi(g)}
       \ll h^\Delta .                                         \tag{13}
$$

### 6.2　二次矩与频率碰撞

用 $d=k-1$ 表示平移维数。Parseval 给
$$
 \|K_g\|_2^2
  =h^{d+2}\int_{\mathbb R^d}|\widehat\Psi(\xi)|^2
                   \prod_{q^e\Vert g}|R_\xi(u(q^e)/h)|^2\,d\xi .
$$
将频率按 $K\le1+\|\xi\|_\infty<2K$，$K=1,2,4,\ldots$ 分带。先用各带二次积分的平方根之和上界总平方根。为每一带另取正的乘性权 $\Gamma_K(g)=\prod_{q^e\Vert g}\gamma_K(u(q^e))$，其中
$$
 \gamma_K(u)=
 \begin{cases}
  \min(1,Ku/h),&u\le h,\\
  \tau,&h<u\le y .
 \end{cases}
$$
对 $g$ 作加权 Cauchy。去掉公因子 $h^{(d+2)/2}$ 后，该带代价至多
$$
 \left(\sum_g\frac{\Gamma_K(g)}{\varphi(g)}\right)^{1/2}
 \left(\int_{\rm 带}|\widehat\Psi(\xi)|^2
       \sum_g\frac{\prod_{q^e\Vert g}|R_\xi(u(q^e)/h)|^2}
                     {\Gamma_K(g)\varphi(g)}\,d\xi\right)^{1/2}.  \tag{14}
$$
第一积 $\sum_g\Gamma_K(g)/\varphi(g)\ll K^C h^{-\tau}$。第二个 Euler 积中 $u\le h$ 的局部量 $\ll\min(1,Ku/h)$，故合计 $\ll K^C$。两积的 $e\ge2$ 部分均只付固定常数。其余二矩项取对数后至多
$$
 \frac1\tau\sum_{N^h<q\le N^y}\frac{|R_\xi(u(q)/h)|^2}{q-1}.
$$
固定 $K,h$ 时，该和随 $N\to\infty$ 一致趋于
$\tau^{-1}\int_1^{y/h}|R_\xi(v)|^2\,dv/v$，用 Mertens 后在有界区间上一致分部求和即可。可先截有限频带后取极限。尾部以 $|R_\xi|\le2a$ 放掉上述中段，(14) 只付 $h^{-O(1)}K^{O(1)}\sup_{\rm 带}|\widehat\Psi|$，所以固定 $h$ 时尾部对 $N$ 一致可舍。

令 $D=\sum_i c_i^2=a+a^2/b$。任意实 $\xi$ 与 $U\ge1$ 满足
$$
 -C\le\int_1^U\cos(2\pi\xi v)\frac{dv}{v}
   \le C+\log^+\min(U,1/|\xi|).
$$
在 $v\le1/|\xi|$ 用 $\cos(2\pi\xi v)=1+O(\xi^2v^2)$，随后分部积分即得，$\xi=0$ 以极限理解。异号交叉项只损常数，同号组必须保留近碰撞。把 $x$ 的截断距离记作 $d_h(x)=\max(h,\min(1,|x|))$。故 (14) 的第二积在取极限后至多
$$
 C K^C h^{-D/\tau}
   \prod_{1\le i<j\le a} d_h(\xi_i-\xi_j)^{-2/\tau}
   \prod_{a<i<j\le k} d_h(\xi_i-\xi_j)^{-2a^2/(b^2\tau)}.     \tag{15}
$$
这里的第二积专指积分号内 $g$ 的 Euler 积。

对一组 $l$ 个频率排序，记相邻间隙为 $v_1,\dots,v_{l-1}$。每对 $i<j$ 有
$d_h(\xi_j-\xi_i)\ge(d_h(v_i)d_h(v_{j-1}))^{1/2}$。故若每一对的负指数为 $c$，所有对的乘积由 $\prod_{i<l}d_h(v_i)^{-lc/2}$ 上界。计数原因是第 $i$ 个间隙分别作为左端和右端出现 $l-i$ 与 $i$ 次。正组有一个频率固定为零，排序后其位置给定时全部其余变量与间隙的 Jacobian 为一。负组多积一个起点，只损 $O(K)$。两组排序方式数固定。

正组每个间隙指数 $a/\tau<1$，积分只损 $K$ 的固定幂。若 $a>b$，则 $a^2/(b\tau)>1$，因 $b\le a-1$ 且 $\tau<a+1/2$。负组的 $b-1$ 个间隙各损 $O(K h^{1-a^2/(b\tau)})$。若 $a=b=1$，两个组都没有间隙。综上 (15) 在带上的积分至多
$$
 K^{O(1)} h^{-D/\tau-(b-1)(a^2/(b\tau)-1)} .
$$
把这个式子、第一积以及 $h^{(d+2)/2}$ 代回 (14)，利用 Fourier 衰减求和全部频带。最终 $h$ 次数为
$$
 \frac{k+1-\tau-D/\tau-(b-1)(a^2/(b\tau)-1)}2
   =\frac a2+b-\sqrt{a^2+a} .
$$
这证明 (13)，继而证明 (12)。取极限次序为先 $N\to\infty$ 再 $h\downarrow0$。当 $a\ge2b$，上述碰撞积分给的次数不再为正，本稿保留这一范围为开放项。


## 7　前例位置和审稿判断

* [Ford 2005，印页 1665–1666](https://ford126.web.illinois.edu/wwwpapers/asymsieve.pdf#page=3) 已提出 Hooley 的扭转条件，将普通分布指数与 $\mu(n)$ 加权指数之和同 $1$ 比较。同页所说定理 1 例子的全局偏差和后面的扭转条件若包含 $d=1$ 就有冲突。不能凭这一句把旧反例算作全部模数的构造。[Murty–Vatwani 2017，式 (1.4)、定理 1.1](https://mrammurty-ai.github.io/TwinPrimes-Parity.pdf#page=4) 取固定偶位移，普通水平 $x^\theta(\log x)^C$ 配 Möbius 扭转水平 $x^{1-\theta}$，给素数对问题的条件归约。这两处已覆盖互补指数的动机。
* [Aquila，Hexagon 2611.01251v1](https://hexagonmath.org/pdf/2611.01251v1#page=1) 是最接近的反例与正向前例。其反射比较权以 $w=\exp(\sqrt{\log N})$ 预筛 $N-n$，见 pp.1–2，并不要求 $N-n$ 本身为素数。式 (4) 用任意区间最大误差按模数求和，定理 6 对 $\gamma>1/2$ 的普通与互补附近扭转指数给定量界。[pp.11–12](https://hexagonmath.org/pdf/2611.01251v1#page=11) 另述任固定 $0<\gamma<1$、有限相对上界、普通与扭转读数达到 $\gamma,1-\gamma$ 的一切严格次幂时的平坦序列渐近，以及低于此线的高度二平坦反例。故 $z=-1$ 的指数线本身有明确前例。[Reichardt 2612.01296v1 §5](https://hexagonmath.org/pdf/2612.01296v1#page=4) 区分全体普通严格次幂和单个固定普通指数，命题 B 取前一种。这里仅比较实际阅读到的预印本文字，解析证明未把其主定理作为输入。
* [Sergeev–Veselov 定理 2](https://arxiv.org/pdf/math-ph/0307036#page=15) 给超 Jack 特化核的钩形禁格。[Atai–Hallnäs–Langmann 式 (4)–(5)](https://arxiv.org/pdf/1802.02016#page=2) 在该钩中另要求包含指定矩形以使某个范数正。本稿用矩形上界和单幂和投影，判零直接来自 Stanley、Ha。组合部分由旧 Jack 公式短推。新颖性评估应落在读数到两个理想的对应、在真实反射素数上按整数无重数精确实现、以及临界多色估计这三处。
* 对实际研究系统，给定 $\theta,\eta$ 后可以先由 (3) 在小 $m$ 判定是否值得搜索权，再只对可见单块的一枚 Jack 基求解整数分拆系数。重排平均之前，先检查锁定后观察是否只依该分拆和锁块。若读数可定位已锁克隆以外的具体素数值，或观察跨行共享结构，便需重建状态空间。
