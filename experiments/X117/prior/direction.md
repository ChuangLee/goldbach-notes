# X117 · 在双覆盖上数闭点，短支撑时系数预算减半

[推过] 只用一个数域。沿用 [主稿](../HEIGHT.md) 的 \(z=\log L,\ D=(L/z)^{1/3},\ H=Dz,\ V=DH\)。以下高度 \(h\) 是绝对对数 Weil 高度，整数本原向量的乘法高度是最大坐标的绝对值。所有未标下标的常数都是绝对常数。

## 结论

令 \(P(T)=\pm\prod_{i=1}^t(a_i-b_iT)\)，其中 \(t\ge1,\ b_i>0,\ (a_i,b_i)=1\)，分歧值 \(\xi_i=a_i/b_i\) 两两不同，行高至多 \(U\ge1\)。记 \(M=e^v,\ \ell=\log(2U)\)。数本原不可约整数多项式 \(f\)，次数 \(d\ge1\)，高度至多 \(M\)，且对一根 \(\alpha\) 有 \(P(\alpha)\in\mathbb Q(\alpha)^{\times2}\)。固定 \(C\ge1\)，一致地有
\[
 \boxed{\quad \# f\ \le\ \exp\big((d+1)v/2+O_C(\epsilon L)+o_C(L)\big)\quad}
 \tag{S}
\]
其中 \(d,t\le CD,\ 0\le v\le CV,\ U\le e^{\epsilon H},\ 0<\epsilon\le1\)。固定 \(t\) 且 \(U\le e^{CH}\) 时误差共为 \(o_{C,t}(L)\)。允许枚举全部这些支撑，额外成本至多 \(\exp(O(t\ell+\log(2+D)))\)。范围是实际系数的高度盒。若允许互为负号的行，须先删去成对的因子并保留总符号，删空后 (S) 可失效。

考虑光滑射影曲线 \(\mathcal C:y^2=P(T)\)，记双覆盖为 \(\pi\)，对合为 \(\iota\)，亏格 \(g=\lfloor(t-1)/2\rfloor\)。取有理分歧点 \(O\)。一根的平方根给出一个有理有效除子 \(E\)，由其上 \(d\) 个共轭点组成，投影的本原二元型即 \(\pm f\) 的齐次化。以下允许所有有理有效 \(d\) 次除子，含重数和无穷远点。记投影 \(\pi_*E\) 的本原二元型为 \(F_E\)，高度为 \(H_E\)。只数 \(H_E\le M\) 的除子。

两步的成本分别为
\[
 \begin{aligned}
 \log\#\{[E-dO]\}
 &\ll t^2\ell\left(1+\frac{\log(2+d+t+v+\ell)}{\log(2+t\ell)}\right), \tag{1}\\
 \log\#\{E\ \text{在指定类中}\}
 &\le (d+1)v/2+
 O\left(d^2+(d+t\ell)\log(2+d+t+\ell)\right).                 \tag{2}
 \end{aligned}
\]
空集合处直接忽略。第一步用分量二下降和一个好素数。第二步把同类除子表示为同一空间中的函数，按各处两张覆盖上的大小分组。\(g=0\) 时只有一类，直接去第二步。

## 一、类数。先让每个素数只管碰到的分支

以下设 \(g\ge1\)。换到奇次模型
\[
 Y^2=A\prod_{i=1}^{2g+1}(x-\beta_i),\qquad h(A)\ll t\ell,\quad h(\beta_i)\ll\ell .
\]
奇次原式取 \(O\) 在无穷远。偶次取 \(O\) 在 \(\xi_1\)，令 \(x=1/(T-\xi_1),\ Y=yx^{t/2}\)，则
\(A=\pm(-b_1)\prod_{j>1}(a_j-b_j\xi_1),\ \beta_{j-1}=b_j/(a_j-b_j\xi_1)\)。这一步把和 \(O\) 碰撞及 \(O\) 的分母计入所示高度。

记 \(J=\operatorname{Jac}(\mathcal C)\)，\(W_i\) 在 \(\beta_i\) 上。由 \(x-\beta_i\) 的除子 \(2W_i-2O\)，有注入
\[
 J(\mathbb Q)/2J(\mathbb Q)\ \longrightarrow\
 (\mathbb Q^\times/\mathbb Q^{\times2})^{2g+1},
 \qquad [B]\longmapsto ((x-\beta_i)(B))_i .
\]
取避开分歧的有理零次除子 \(B\)，函数在除子上的值按重数相乘。此即 Kummer 映射与 \([W_i-O]\) 的 Weil 配对。直接看，取 \(2B'=B+\operatorname{div}h\)，则 \((x-\beta_i)(B')/h(W_i-O)\) 由互反律是第 \(i\) 项的平方根。对 Galois 元素取比值即上述配对或其倒数。移动除子使支撑不交即可。各 \([W_i-O]\) 生成 \(J[2]\)，配对非退化给注入。奇次下降的历史见 [Poonen–Schaefer，引言](https://math.mit.edu/~poonen/papers/descent.pdf#page=2)。

第 \(i\) 项的奇赋值素数只能来自 \(2,A\) 的分子分母、全部 \(\beta_j\) 的分母和各个 \(\beta_i-\beta_j\ (j\ne i)\) 的分子。在其余素数的任意有限局部扩张里，\(v_p(x)<0\) 时 \(2v_p(Y)=(2g+1)v_p(x)\)。若 \(x\) 整且 \(v_p(x-\beta_i)>0\)，则 \(2v_p(Y)=v_p(x-\beta_i)\)。这里用整数值赋值，取范数保持偶性。故每一项需考虑的素数乘积对数为 \(O(t\ell)\)，由前 \(s\) 个素数乘积至少是 \(s!\) 得
\[
 \log |J(\mathbb Q)/2^kJ(\mathbb Q)|
 \ll k\,t^2\ell/\log(2+t\ell).                              \tag{3}
\]
把所有坏素数同时交给所有坐标会多一个 \(t\)。

## 二、半特征 theta 的高度

写 \(W=g^2\ell\)，\(j(Q)=[Q-O]\)，\(\Theta=W_{g-1}\) 取基点 \(O\)。记 \(r(P)\) 为 \(P\in J\) 的 Mumford 次数。即唯一表示 \(P=[B-rO]\) 中 \(B\) 有效，避开 \(O\)，不含共轭对且 \(r\le g\)。分歧点至多一次。于是 \(P\in\Theta\) 恰当 \(r(P)<g\)。此描述在好约化纤维上同样成立，见 [Laga–Thorne 引理 3.2](https://arxiv.org/pdf/2507.06865#page=19)。

用全部 \(4^g\) 个半特征的 theta 函数 \(\vartheta_A\)，按使其零除子为 \(\Theta_A=\Theta+A\) 的二挠点 \(A\) 编号，含 Riemann 常数的公共平移。写 \(h_\vartheta(P)\) 为这些值的射影高度。换复提升或平移二挠点只改变公共因子、根单位和排列。以下说明代数性和所需的一致常数。

二挠点用有限分歧点子集表示，允许取补集，唯一小代表的大小为 \(r\le g\)。[Bernatska §2.4 及 §2.6 式 (13)](https://arxiv.org/pdf/1904.09333#page=5) 给出
\[
 \operatorname{ord}_0\vartheta_A=\left\lfloor (g+1-r(A))/2\right\rfloor,
 \qquad \vartheta_A(0)^4\ \doteq\
 \Delta(I)\Delta(I^c)\quad (|I|=g).
\]
右式省略独立于 \(I\) 的公共因子及根单位，\(\Delta\) 是相应的 Vandermonde 积。所有非零常数之比都代数。令 \(M_w,m_w\) 是在各处同一组代数齐次坐标中，原点非零坐标的最大、最小绝对值。绝对高度的归一局部权记作 \(n_w\)。把每一对分歧差的正、负对数各付一次，得
\[
 h_\vartheta(0)\le\sum_w n_w\log(M_w/m_w)\ll W.              \tag{4}
\]
每个二挠点都是两个 \(r=g\) 的二挠点之和。事实上，给定子集可先取补集使大小 \(2a\) 为偶，再分成两份各 \(a\) 个，各补同样的 \(g-a\) 个外部点即可。因此任意两个 \(\Theta_A,\Theta_B\) 都有共同避开的二挠点。函数 \((\vartheta_A/\vartheta_B)^2\) 周期不变，除子为 \(2\Theta_A-2\Theta_B\)，在共同避开的二挠点上的取值由 (4) 前的公式给出。故该函数在 \(\overline{\mathbb Q}\) 上有定义，因其除子代数且取值定标。每个代数点处的射影 theta 向量也代数。其坐标不全零可直接把约化表示补互异的新分歧点到 \(g\) 项。

[Riemann 四 theta 恒等式，DLMF 21.6.7](https://dlmf.nist.gov/21.6.E7) 给出
\[
 \begin{split}
 h_\vartheta(P+Q)+h_\vartheta(P-Q)&\le2h_\vartheta(P)+2h_\vartheta(Q)+O(W),\\
 4h_\vartheta(P)&\le h_\vartheta(2P)+3h_\vartheta(0)+O(g).
 \end{split}                                               \tag{5}
\]
第一式用四个自变量 \(P,Q,P,Q\)，左边为 \(P+Q,0,P-Q,0\)。取全部特征和为零的左端乘积，此条件保证 Hadamard 变换再除以 2 仍为半特征。变换右端是至多 \(4^g\) 个乘积的线性组合，公分母 \(2^g\) 可消，各系数为根单位。所有等式的射影公共因子一致。在每一处任选使 \(P\pm Q\) 坐标各自最大的特征，另两项可补成非零原点坐标，损失由 (4) 控制。第二式用 \(2P,0,0,0\)，取左边四项同一特征，得到全体坐标四次幂。

还需单点起始界
\[
 h_\vartheta(j(Q))\ll W+g\,h(x(Q)).                         \tag{6}
\]
限制到曲线，若 \(r(A)\le g-2\)，该截面恒为零。若 \(r(A)=g-1\)，零点为对应 \(g-1\) 个分歧点及 \(O\)。若 \(r(A)=g\)，零点为对应 \(g\) 个分歧点。所列点由约化表示直接验证，次数由 \(j^*\Theta\) 的度为 \(g\) 给满，见 [Bobenko 讲义定理 7.3](https://page.math.tu-berlin.de/~bobenko/Lehre/Skripte/RS.pdf#page=74)。因每个分歧点投影的重数是 2，非零截面平方的比等于相应 \(g\) 个一次式齐次乘积的比乘常数。选两组以外的分歧点定标，那里是二挠点。所有这些常数的局部对数统一受 (4) 的局部比值、分歧差与其倒数控制。各处取最大再求和仍为 \(O(W)\)，因为每个比式内任一分歧差的重数有绝对上界。齐次乘积代入 \(x(Q)\) 给 (6)。

## 三、一个好素数区分整个小高度集合

每个 \(H_E\le M\) 的除子给 \(q=[E-dO]\)。任一组成点的 \(T\) 高度至多 \(v+\log(d+1)\)，由 Mahler 测度即得。换到 \(x\) 多付 \(O(\ell)\)。由 (5)、(6)，把至多 \(4gd\) 个带符号的点以平衡二叉树相加，得到
\[
 h_\vartheta(n(q-q'))\le (2+d+t+v+\ell)^{O(1)}
 \qquad (1\le n\le 2g).
\]
选 \(k\ll\log(2+d+t+v+\ell)\) 足够大。若 \(q-q'=2^kR\)，对 \(nR\) 使用 (5) 第二式 \(k\) 次就有
\[
                  h_\vartheta(nR)\ll W\qquad(1\le n\le2g). \tag{7}
\]
这一步无需给任一单点的规范高度设下限。

取一个 \(\log p\asymp K g\ell\) 的奇素数，\(K\) 为充分大的绝对常数。上面的 \(A,\beta_i\) 与分歧差的各个非零分子分母小于 \(p\)，应用 Bertrand 即可。曲线与 Jacobian 都有好约化。以下证明 **满足 (7) 且 \(R\bmod p=0\) 的点只有原点**。

若 \(R\ne0\)，总能取 \(1\le n\le2g\) 使 \(T=nR\) 的 Mumford 次数 \(s\ge g/2\)。若起初不足，把约化表示倍增，去掉分歧点贡献。剩余度不超过 \(g\)，直接重复到次数落在 \([g/2,g]\)，全程没有共轭对。若倍增即空，则 \(R\) 是二挠点，奇好素数约化在二挠上单射，与假设冲突。

取二挠点 \(A_0\)，由 \(g-s\) 个没有用过的有限分歧点组成，使 \(r(T+A_0)=g\)。再取 \(r(B_0)=g\)。于是 \(\vartheta_{A_0}(T)\ne0\)，而 \(\vartheta_{A_0}\) 在原点消失阶至少 \(s/2\)。考虑
\[
             \psi=(\vartheta_{A_0}/\vartheta_{B_0})^2 .
\]
在 \(p\) 上任一处，取含定义数据的局部整数环。光滑 Jacobian 模型上，\(\psi\) 的除子除去两个水平闭包的带重差，垂直部分只能是整条特殊纤维的倍数。选共同避开两者的二挠点。它在特殊纤维仍避开，因分歧点仍互异且约化次数仍为 \(g\)，\(\Theta\) 的闭包包含于相对对称幂的 Abel 像。由 Thomae 公式该处的值是单位，垂直倍数为零。同理 \(B_0\) 保证分母在原点邻域可逆。好约化下局部交数与 theta 除子的关系另见 [Laga–Thorne 定理 5.3 证明](https://arxiv.org/pdf/2507.06865#page=46)。

故 \(\psi\) 在零截面附近能展开为整系数幂级数，形式参数可取定义在 \(\mathbb Z_p\) 上的参数。总次小于 \(s\) 的项在特征零上消失，因而整系数中也消失。代入 \(T\equiv0\bmod p\) 后，每个参数都在 \(p\mathbb Z_p\) 内。在 \(p\) 上每一处均有
\[
           |\psi(T)|_w\le p^{-s},\qquad
           s\log p\le h(\psi(T))\le2h_\vartheta(T)\ll W .
\]
这与 \(s\ge g/2\) 和 \(K\) 的选择矛盾。

每个模 \(2^kJ(\mathbb Q)\) 的类内选一个 \(q_0\)。对各点任选 \(q=q_0+2^k R_q\)。上段说明 \(R_q\bmod p\) 在该类内区分所有 \(q\)。约化代表的投影为次数至多 \(g\) 的首一多项式，每个根至多两种提升，故 \(\#J(\mathbb F_p)\le\sum_{j=0}^g(2p)^j=\exp(O(W))\)。合并 (3) 即 (1)。

**固定亏格的备用读法。** 给 \(R\) 补分歧二挠至 Mumford 次数为 \(g\) 的点 \(T\)，写首一投影 \(u_T\)。对 \(A_i=[W_i-O]\)，在 \(J\) 上有
\[
 u_T(\beta_i)=c_i(\vartheta_{A_i}(T)/\vartheta_0(T))^2.
\]
沿 \(\mathcal C^{(g)}\to J\) 计算，左端零除子、极除子分别是含 \(W_i\)、含 \(O\) 的轨迹各重 2，含共轭对的例外集像余维至少 2。用共同非零的二挠点定标，\(c_i\) 的局部大小由分歧差及 (4) 控制。任选 \(g+1\) 点插值，逆 Vandermonde 分母也是分歧差的乘积，给 \(h(u_T)\le2h_\vartheta(T)+O(W)\)。若只用 (7) 和这个高度的 Northcott 计数，会花 \(\exp(O(gW))\)。上述高阶消失把它改成 \(\exp(O(W))\)，允许 \(t\) 随 \(d\) 增长。

## 四、固定除子类里的函数

回到原变量 \(T\)。固定一类，在该类的所有有理有效 \(d\) 次除子中取投影高度最小者 \(E_0\)，记 \(H_0=H_{E_0}\)。令 \(F=\pi^*\infty\)。因 \(E+\iota E_0\sim dF\)，所有除子由同一有理线性空间
\[
 \mathcal V=H^0(\mathcal C,\mathcal O(dF-\iota E_0)),\qquad
 \dim\mathcal V\le d+1
\]
中的函数表示。非零 \(h\in\mathcal V\) 给出 \(E=(h)+dF-\iota E_0\)。反之取有理函数的本原整数坐标。仿射光滑和对合分解给
\[
 h=u(T)+w(T)y,\qquad
 \deg u\le d,\quad\deg w\le d-\lceil t/2\rceil,\qquad
 G_h=u^2-Pw^2=c_h F_EF_{E_0}.                              \tag{8}
\]
末式按 \(2d\) 次齐次化，来自范数的除子。若 \(u,w\) 是整系数，则 \(c_h\) 为非零整数，因右边两个本原型之积本原。

先给所有本原 \(h\) 分组，使得同组满足下列两条。

1. \(|c_h|=c\) 固定，若 \(h\ne h'\)，则 \(c\mid c_{h-h'}\)。
2. 在每个 \(2d+1\) 次单位根 \(\zeta\) 上分别有上限
\[
 |u(\zeta)\pm w(\zeta)\sqrt{P(\zeta)}|\le B_{\zeta,\pm},
 \qquad B_{\zeta,+}B_{\zeta,-}\le4(d+1)^2cMH_0.
\]

### 有限处

用系数 Gauss 范数 \(\|\cdot\|_p\)，取 \(\xi=\xi_1\)，令
\[
 D_p=\max(1,|\xi|_p,\max_{i>1}|\xi-\xi_i|_p^{-1}).
\]
只有分母和涉及第一行的行列式可能贡献，故 \(\sum_p\log D_p\ll t\ell\)。对本原 \(h\) 有
\[
              |c_h|_p=\|G_h\|_p\ge D_p^{-O(d+t)}.           \tag{9}
\]
确实，以 \(\xi\) 为中心取半径 \(\rho<D_p^{-1}\)，令 \(\log_p\rho\) 无理。平移后用 \(\max_j |a_j|_p\rho^j\) 作范数，每个非零有理多项式有唯一主项。\(P\) 的主项次数是 1，故 \(u^2\) 与 \(Pw^2\) 主项次数奇偶不同，范数取大者。原系数范数换为此范数或换回，对次数 \(m\) 的损失至多 \((D_p/\rho)^m\)。用 \(\|P\|_p=\max(\|u\|_p,\|w\|_p)=1\)，再令 \(\rho\uparrow D_p^{-1}\)，即得 (9)。

在 \(\mathbb Q_p(T)\) 的原 Gauss 赋值上固定到二次扩张的一种延拓。记录 \(u\pm w\sqrt P\) 的两个赋值，均为非负半整数，和是 \(v_p(c_h)\)。同组相减后两个赋值分别不减，得到第 1 条。由 (9)，有限处总组数的对数
\[
              \ll t\ell\log(2+(d+t)t\ell).
\]

### 无穷处

记 \(A_*=(d+1)\sqrt{cMH_0}\)，则 \(\|G_h\|_\infty\le A_*^2\)，在单位圆上 \(|G_h|\le A_*^2\)。需要下述宽松界
\[
 \max_{|T|=1}|u(T)\pm w(T)\sqrt{P(T)}|
 \le A_* e^{B_*},\qquad B_*=O((d+t)(\ell+\log(d+2))).       \tag{10}
\]
当 \(w\ne0\)，取 \(r=1/(8U^2)\)。在 \(r\le|T-\xi|\le2r\) 选一圆，使到 \(w\) 各根的距离至少 \(r/(4(d+1))\)，按径向排除即可。该圆只围一个分歧点。圆上 \(|P|\ge e^{-O(t\ell)}\)。由根分解，每个根 \(\lambda\) 的因子 \(|T-\lambda|/\max(1,|\lambda|)\) 至少为 \(e^{-O(\ell+\log(d+2))}\)。乘以 Mahler 测度得
\[
        |w(T)|\ge\|w\|_\infty e^{-O(d(\ell+\log(d+2)))} .
\]
若整圆上 \(|G_h|<|Pw^2|\)，Rouché 定理将使 \(u^2\) 和 \(Pw^2\) 有相同的内部零点总重数，前者偶、后者奇。故某点满足相反弱不等式。圆上 \(|G_h|\le e^{O(d\ell)}A_*^2\)，于是得到 \(w\) 的系数界，再由 \(u^2=G_h+Pw^2\) 在单位圆上得 (10)。\(w=0\) 时直接成立。

在各根每片上把绝对值用二进区间分组，最小一档包含 \([0,A_* e^{-B_*}]\)，上限用相应区间右端。两片的积是 \(|G_h(\zeta)|\)，故满足第 2 条，组数对数 \(\ll d\log(2+d+t+\ell)\)。这里 (10) 的损失只进入组数的对数中。

### 同组打包

在 \(\mathcal V_{\mathbb R}\) 上用各片值除以上限后取绝对值的最大者为范数。若为零，则 \(G_h\) 在 \(2d+1\) 个点消失，故恒零，由 \(P\) 非平方得 \(h=0\)。组内点在单位球中。若两点距离为 \(\delta\)，由第 2 条和逆离散 Fourier 变换，
\[
                   \|G_{h-h'}\|_\infty\le 4\delta^2 A_*^2 .
\]
另一方面，若 \(h\ne h'\)，(8) 对其差仍成立。新余因子对应同一类中的有效除子，因此高度至少 \(H_0\)。Mahler 测度的乘法性及第 1 条给
\[
               \|G_{h-h'}\|_\infty\ge
               c\,2^{-2d}(2d+1)^{-1} H_0^2 .
\]
即 \(\delta\ge e^{-O(d)}\sqrt{H_0/M}\)。在维数至多 \(d+1\) 的实范数球内作体积打包，每组至多 \(\exp(O(d^2))(M/H_0)^{(d+1)/2}\) 点。并组得到 (2)。若 \(d\ge2g-1\)，Riemann–Roch 还允许把主项中的 \(d+1\) 换成 \(d+1-g\)。

## 五、核算和前例

由 \(D^2H=L\)，(2) 的误差为 \(o_C(L)\)。在 (1) 中若 \(t\ell\ge L^{1/4}\)，两个对数之比有界，\(t^2\ell=O_C(\epsilon L)+o_C(L)\)。若 \(t\ell<L^{1/4}\)，直接用 \(O_C(DL^{1/4}z)=o_C(L)\)。固定 \(t\) 时即使 \(U\le e^{CH}\)，(1) 也只需 \(o_{C,t}(L)\)。这给 (S)。

最直接的通用基线是 \(\mathcal C^{(d)}\to(\mathbb P^1)^{(d)}=\mathbb P^d\) 的次数 \(2^d\) 有限覆盖。[Buggenhout 等，定理 1.1](https://arxiv.org/pdf/2506.13471#page=4) 对 \(d\ge3\) 给 \(O_{\pi,d}(M^d)\)。主指数省 1，常数依赖覆盖。[Holmes 定理 37](https://arxiv.org/pdf/1207.5948#page=22) 控制约化投影高度，[Laga–Thorne 定理 5.4](https://arxiv.org/pdf/2507.06865#page=47) 给出奇次首一整模型的局部高度比较。这里直接在有理分歧坐标上工作，利用一次小倍数把消失阶提升至亏格量级。计数范围是两侧分别真正成平方的关系。单独要求范数是平方时，没有产生 \(\mathcal C\) 上有理闭点的这一步。

## 六、主判据。每多两个分歧点，再省半个系数

回到实际的不可约 \(f\)。保留含有至少一个真实升点除子 \(E\) 的类。它的 \(d\) 个投影有限、互异且避开分歧。全纯微分恰是 \(\deg R\le g-1\) 的 \(R(T)\,dT/y\)，在这些点取值的秩为 \(\min(d,g)\)。因此
\[
 \ell_{\mathcal C}(K_{\mathcal C}-E)=\max(g-d,0),\qquad
 \dim\mathcal V=\ell_{\mathcal C}(E)=1+\max(d-g,0).
\]
此处 \(\ell_{\mathcal C}\) 是 Riemann–Roch 空间维数。取最小高度的 \(E_0\) 仍可使用整个类。若 \(d\le g\)，线性系为单点，该类只有这个有效除子。若 \(d>g\)，第四节只需在 \(1+d-g\) 维打包。故固定 \(C,A\)，在 \(d\le CD,\ t\le AD,\ v\le CV,\ U\le e^{\epsilon H}\) 下，吸收至多 \(v/2=O_C(V)=o_C(L)\) 的余项后得到
\[
 \boxed{\quad
   \log\max(1,\# f)\le
   \tfrac12\max(d-g,0)\,v+O_{C,A}(\epsilon L)+o_{C,A}(L),
   \qquad g=\lfloor(t-1)/2\rfloor .
 \quad}                                                     \tag{S+}
\]
两侧次数分别为 \(d,e\) 时，先固定支撑再分别套 (S+)，主项直接成为
\(\big((d-g)_+v_f+(e-g)_+v_g\big)/2\)。支撑枚举仍只需 \(\exp(o_{C,A}(L))\)。当 \(t\ge2\max(d,e)+1\)，两侧的系数高度都从主项消失。
