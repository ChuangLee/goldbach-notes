# X100 · 完全分歧的单标记与最少列数

[B] [证过] 2026-12-16。普通关系的取得独立于本页。源自 [Cogentic，§7 第 31–37 页](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/deterministic_factoring_l34/paper.pdf#page=31) 的赋值、单位和局部化步骤。这里直接把有限坐标和实坐标放进同一个格，求解时允许秩不足，也给所需标记数一个下界。

## 1　给定普通列时的代数出口

令 \(f_1,f_2\in\mathbb Z[X]\) 为本原不可约、全实、同次 \(d\ge2\) 的多项式，首项都是 \(c_d\)，\(N\) 与 \(c_d m\ell\) 互素。两多项式在 \(m\) 处为 \(N\) 的倍数，素数 \(\ell\nmid c_d\) 满足

\[
     f_1(0)=\ell,\qquad f_1(X)\equiv c_d X^d\bmod\ell,
     \qquad f_2(0)=1 .
\]

写 \(K_i=\mathbb Q(\theta_i)\)，\(f_i(\theta_i)=0\)。在第一场取任意 \(\mathfrak p\mid\ell\)。因 \(c_d\) 是局部单位，\(\theta_1\) 局部整且模 \(\mathfrak p\) 为零。方程中常数项的赋值为 \(e_{\mathfrak p}\)，非恒低次项的赋值均更高，故 \(d v_{\mathfrak p}(\theta_1)=e_{\mathfrak p}\)。由 \(\sum e_{\mathfrak p} f_{\mathfrak p}=d\) 知仅有一处 \(P\)，且 \(e_P=d,f_P=1,v_P(\theta_1)=1\)，\(\ell\mathcal O_{K_1}=P^d\)。全分歧的这一处单列处理，不能套普通简单根规则。

普通标记为原始对 \(v=(a,b')\)，整数标记取 \(b'=1\)。要求 \(\gcd(a-b'm,N)=1\)。令 \(F_i(v)=b'^d f_i(a/b')\)。其绝对值平方自由，素因子属于一组与 \(c_dN\ell\) 互素的普通素数 \(J\)，碰到的根 \(a/b'\bmod p\) 均为简单根。条件 \(p\mid F_i(v)\) 保证 \(p\nmid b'\)。两场分列记录根，即使根在两场相同亦可记录，沿用原剥离法时只须留其干净子集。以 \(V(v)\) 表示两场全部普通理想行指标。另设 \(o=(0,1)\) 为唯一锚点，\(V(o)=0\)。第二场只要求所用标记均无 \(\ell\) 因子。

令 \(H\) 为与全一向量正交的 \(d-1\) 个标准正交行组成的 Helmert 矩阵。写

\[
 u(v)=\big(H(\log|a-b'\theta_{1,j}|)_j,\ H(\log|a-b'\theta_{2,j}|)_j\big),\qquad
 z(v)=(1,V(v),u(v)).
\]

在全实嵌入下取对数，整体减去 \(\log A\) 对 \(u\) 无影响。**单锚条件**为

\[
             z(o)\in\operatorname{span}_{\mathbb R}\{z(v):v\text{ 普通}\}. \tag{1}
\]

普通列在保留的干净行及所有实坐标上满行秩时 (1) 自动成立，前提是保留列在其余行均为零。只证明普通列的有限行满秩不能推出 (1)。

取加法群
\[
               \Gamma=\sum_{v\ {\rm 普通}}\mathbb Z z(v)+\mathbb Z\,d z(o).
\]
每个非零元长度至少 \(1/3\)。若前面的整数坐标有非零项，长度至少 1。否则写整数系数为 \(c_v\)，其中 \(c_o\) 是 \(d\) 的倍数。由 [引理 7.3(1)–(3)](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/deterministic_factoring_l34/paper.pdf#page=31)，每个素理想的原始赋值拆为极点偏移 \(\min(0,v_{\mathfrak q}(\theta_i))\) 和非负整数权。前者被 \(\sum c_v=0\) 消除，普通权被 \(V\) 消除，锚点只剩第一场 \(P\) 处的 \(c_o\)。因此

\[
 \gamma_1=\ell^{-c_o/d}\prod_v(a_v-b'_v\theta_1)^{c_v},\qquad
 \gamma_2=\prod_v(a_v-b'_v\theta_2)^{c_v}
\]
都是代数整数单位，\(\sum c_vu(v)\) 是其射影对数，乘入的有理数被 \(H\) 消去。非 \(\pm1\) 的全实单位 \(\gamma\) 满足 \(|\operatorname{Norm}(\gamma^2-1)|\ge1\)，至少一处 \(|\sigma\gamma|^2\ge2\)。单位的对数和为零，所以 \(H\) 保持其长度，至少 \((\log2)/2>1/3\)。这证明了所称间距。

在 (1) 下，取 \(r\) 个普通列 \(x_j=z(v_j)\) 作为普通实张成空间的基，令 \(R\ge1\) 控制这些列和 \(d z(o)\) 的长度。格 \(\Gamma\) 在这个 \(r\) 维空间的余体积至少 \((3\sqrt r)^{-r}\)，因为边长 \(1/(3\sqrt r)\) 的开立方体模该格单射。基列生成的子格余体积至多 \(R^r\)。由格指数，唯一表示

\[
            d z(o)=\sum_{j=1}^r x_j\alpha_j
\]
的系数全是有理数，公分母 \(Q=\mathrm{lcm}_j\operatorname{den}(\alpha_j)\) 满足
\[
               Q\le (3\sqrt r R)^r .                               \tag{2}
\]
取 \(c_o=-dQ,\ c_{v_j}=Q\alpha_j\)。现在 \(\gamma_1,\gamma_2\) 的射影对数均为零，故皆为 \(\pm1\)。在 \(\mathbb Z[c_d^{-1}][\theta_i]\) 中用 \(\theta_i\mapsto m\bmod N\)，只对映为单位的分母局部化。这一步不需要 \(\mathcal O_{K_i}=\mathbb Z[\theta_i]\)。两式像相除再平方得

\[
                        \boxed{\ell^{2Q}=1\bmod N.}                   \tag{3}
\]

反之，若同一组整数指数能用锚点的非零整数倍、补一个 \(\ell\) 的整数幂、消除极点总和及全部普通权，并使两个单位皆为 \(\pm1\)，必有 (1)。这里的最小条件指这种消元机制。若改用原 [引理 7.4–7.5](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/deterministic_factoring_l34/paper.pdf#page=33) 的满秩版本，用额外一行只在 \(o\) 列填 1，把目标设成 \(d e_{\rm ram}\) 即可。先从 \(J\) 去掉 \(\ell\)，不要把分歧根送进重根删除步骤。此次求解只需 \(\log\ell\) 位开销。

## 2　确定性取秩、恢复分母与费用

以下给出一个独立于满秩假设的解法。记总实与有限维数为 \(h\)，把 \(R\) 向上取到整数。用 \(x_j\) 的 Gram 行列式测试独立性，逐列贪心，也测试 \(d z(o)\) 是否增加秩。对每个独立子族，格间距同上，Gram 行列式至少 \(\delta=(9h)^{-h}\)。相关时恰为零。

设 \(B_0=(3hR)^h,\ M=(hR^2)^h,\ C=h!\,h(4R^2)^{h-1}3R\)。把每个向量逼近至二范数误差
\[
        \epsilon\le \min(1,\delta^2/(100 C M B_0^2)).
\]
任一内积误差至多 \(3R\epsilon\)，行列式按排列展开，每项逐因子作差，误差至多 \(C\epsilon\)，故用 \(\delta/2\) 判别即可。系数 \(\alpha_j\) 用 Gram 方程作 Cramer 商，分母至少 \(\delta\)，分子绝对值至多 \(M\)，商误差至多 \(4MC\epsilon/\delta^2<1/(4B_0^2)\)。连分数恢复唯一分母至多 \(B_0\) 的有理数。最后验证 (3)。若 (1) 不成立可返回失败。

对整数标记 \(0\le a\le A\) 和系数位长 \(L_0\)，根绝对值至多 \(1+2^{L_0}\)。由 \(|f_i(a)|\ge1\) 得
\[
 |a-\theta_{i,j}|\ge 2^{-L_0}(A+1+2^{L_0})^{1-d}.
\]
齐次标记用非零整数 \(|F_i(v)|\) 同理。故实根隔离、二分、开方和对数按 [引理 7.5 的第 3 步](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/deterministic_factoring_l34/paper.pdf#page=36) 只要多项式位精度。可取 \(R\) 为次数、系数位长和标记位长的某个多项式，有限行中每列非零数由其两范数的总位长控制。恢复时间为列表总长及输入参数的多项式。根靠近零时只需扩大求解阶段的工作位长，真实秩证明中对两根的差商变换无须放入求解器。

## 3　已知关系支持数的下界

若某次成功仅使用 \(t\) 个普通列，取其独立子族，(2)–(3) 给
\[
              \operatorname{ord}_N(\ell)\le 2(3\sqrt t R)^t.          \tag{4}
\]
当次数、系数和标记的位长、次数本身均为 \(\mathrm{poly}(b)\)，\(b\) 为 \(N\) 的位数，且 \(t\le b\) 时，右侧为 \(\exp(O(t\log b))\)。这是同时对有限和实坐标取格体积的好处。

任取 \(0<\sigma<1/2\)。对每个尺度 \(X\)，预先给 \(\le X^{o(1)}\) 个整数底 \(\ell\ge2\)，每个位长均为 \(X^{o(1)}\)。记 \(Y=X^{1/2-\sigma}\)。每个 \([X,2X]\) 内的素数 \(p\)，若 \(p\nmid\ell\) 且 \(\operatorname{ord}_p(\ell)\le Y\)，则
\[
                p\mid\prod_{j\le Y}(\ell^j-1).
\]
连同 \(p\mid\ell\) 的例外，所有底合计至多 \(O(X^{1-2\sigma+o(1)}/\log X)\) 个例外素数，直接比较对数即可。因此对比例 \(1-o(1)\) 的同阶双素数乘积 \(N=pq\)，以上每个底都有 \(\operatorname{ord}_N(\ell)>Y\)。即使算法看过 \(N\) 再从这张表挑底，(4) 也要求
\[
                     t=\Omega(b/\log b).
\]
例如这覆盖预选的 \(\exp(O(H z^{1/6}))\) 个候选底。若允许依赖 \(N\) 任意造底，如 \(\ell=N-1\)，则阶本身很小，不在此量词内。该界排除了固定个数的显式单位关系方案，仍允许多项式列数。


## 4　把锚点钉在原点

[推过] 基多项式的代数构造。对照 [Cogentic 引理 8.1](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/deterministic_factoring_l34/paper.pdf#page=37) 和 [植入一个普通光滑标记](https://github.com/gldanoob/int-fac/blob/main/research/cogentic-planted-mark-separation.md)。本节讨论 \(\ell>A+1\)，不要求其位数与普通素数带相同。

令 \(P_0\) 为至 \(d\) 的素数积，\(C=P_0\ell\)，假设 \(N\) 与 \(C\) 互素。取 \(m=\lceil N^{1/d}\rceil\)，若 \(\ell\mid m\) 则加一。检查 \(\gcd(m,N)\)，非平凡时直接分出因子。只须 \(m\) 与 \(N,\ell\) 互素，允许 \(m\) 含小素数。设 \(4dA\le m\) 且 \(d/m=o(1)\)。取奇正整数 \(c_d\)，其素因子集合恰为 \(P_0/2\) 的素因子集合。令两个首一实目标 \(P_i^*(t)\) 均有简单根 0，其余 \(d-1\) 根在 \((0,1/2]\)，在两场合并后间距以及与零的间距均 \(\gg1/d\)。可取原网格各自首根改为 0。

* 固定常数项分别为 \(\ell,1\)。模 2 在两场都取首一不可约 \(d\) 次多项式，其常数必为 1。对 \(P_0/2\) 中每个奇素数使所有非常数项为零，故对整数输入取非零常数。模 \(\ell\) 取第一场 \(c_dX^d\)，第二场 \(c_d X^d+\lambda X+1\)。在 \(1,\ldots,A,m\) 避开零点至多排除 \(A+1\) 个 \(\lambda\)，可试前 \(A+2\) 个候选。
* 对 \(1\le j<d\) 取上述 CRT 剩余类内最靠近 \(c_d A^{d-j}[t^j]P_i^*(t)\) 的整数，得到 \(f_i^{\rm pre}\)。求 \(k_iN\equiv f_i^{\rm pre}(m)\bmod mC\)，在该类取最接近 \(f_i^{\rm pre}(m)/N\) 的 \(k_i\)。有 \(|\Delta_i|\le N/2\)，其中 \(\Delta_i=(k_iN-f_i^{\rm pre}(m))/(mC)\)。不要求 \(m\) 与 \(C\) 互素。
* 将 \(|\Delta_i|\) 作基 \(m\) 展开，停在 \(m^{d-2}\) 并把符号放回每位。所得 \(D_i(X)\) 满足 \(D_i(m)=\Delta_i\)，低位不超过 \(m-1\)，最高位不超过 \(m^2/2\)。于是
\[
 f_i^{(0)}=f_i^{\rm pre}+CX D_i(X),\qquad
 f_i=f_i^{(0)}+CX(X-m)G_i(X),\quad\deg G_i\le d-3.
\]
这一步须为最高位留 \(O(Cm^2)\) 的误差，不可直接沿用原 \(O(Cm)\)。两场首项和锚点均保持，\(f_i(m)=k_iN,\ (k_i,C)=1\)。常数项与首项互素保证本原，模 2 保证不可约。若 \(c_d\gg Cm^2\)，\(m^d/N=1+o(1)\)，则由目标根有 \(f_i^{\rm pre}(m)/(c_d m^d)\in[7/8-o(1),1+o(1)]\)，所以 \(1\le k_i<2c_d\)。

实根检查可直接在 \(|t|\le1\) 上用
\[
 \left|\frac{f_i(At)}{c_d A^d}-P_i^*(t)\right|
 \le \frac{\ell+2dCm^2 A^{d-1}+CA(m+A)\sum_j |[X^j]G_i|A^j}{c_d A^d}.
\]
若右侧 \(\le K_1^{-1}\)，且 \(\log K_1/d\to\infty\)，每个目标根左右 \(K_1^{-0.95}\) 处有相反符号。因间距 \(\gg1/d\)，其余 \(d-1\) 个距离的乘积按排序至少 \(e^{-O(d)}\)，目标绝对值严格超过误差。两场真零附近的根 \(\alpha,\beta\) 按 \(A\) 缩放后均不为零，且因不可约和常数项不同而互异。在 \(t\ge w\gg K_1^{-0.95}\) 上有一致估计
\[
 \frac{w}{\beta-\alpha}\big(\log|t-\alpha|-\log|t-\beta|\big)
      =\frac w t+O(K_1^{-0.95}/w).
\]
这是两点间的积分平均，不会因两根接近而损失精度。锚点自身不放入该估计。普通标记上有精确的范数等式
\(\sum_j\log|t-\theta_{i,j}/A|=\sum_{p\mid f_i(a)}\log p-\log(c_d A^d)\)，可先在精确的非投影对数坐标中作差商。要从该变换得到随机普通关系的正定性，还需相应的解析矩估计，本节只负责代数构造。

## 5　合成实例

[数值] 运行 `python3 -B ramified_probe.py`，脚本和输出分别见 [ramified_probe.py](ramified_probe.py)、[ramified_probe.json](ramified_probe.json)。取
\[
 N=12209,\quad m=112,\quad\ell=223,\quad
 f_1=X^2-223X+223,\quad f_2=X^2-3X+1 .
\]
两式在 \(m\) 处分别为 \(-N,N\)。第一式在 223 完全分歧，第二式模 223 无根。取 \(1\le a,b'\le150\) 的原始对，试除至 222，排除两场共因子、重根、与 \(N\) 不互素的素因子或非单位像。得 124 个普通标记。该例采用齐次标记，度数为 2，且小因子在试除范围内，只检验第 1 节的代数恒等式。

以 \(u_i=1-\theta_i\) 为两场的已知单位。给 \(o\) 系数 \(-2\)，普通标记 \((1,1)\) 系数 2，第一场补乘 223。两单位恰为 \(-u_1,u_2^{-2}\)。普通有限行加全一行的两个整数零核关系，代入后分别得到 \((-u_1^{-221},-u_2^{31})\) 和 \((-u_1^{51},-u_2^{-33})\)。这些等式由脚本在两个二次整数环内交叉相乘精确校验，未用浮点对数。指数矩阵行列式为 5712，消元系数为 \(-23/1904,-137/1904\)，给出指数 \(3808\)。再验
\[
         223^{3808}=1\bmod12209,\qquad
         \gcd(223^{119}-1,12209)=29,\qquad 12209=29\cdot421 .
\]
两条零核关系各自含几十个标记，关系条数与支持标记数分别计量。


## 6　基多项式边界复演

[数值] [anchor_crt.py](anchor_crt.py) 以 `python3 -B anchor_crt.py` 复演第 4 节的 [两组输出](anchor_crt.json)。取 \(d=5,\ell=1009,A=128,P_0=30,c_d=15\cdot3^{100}\)，非零扰动分别为 \(7-3X,-4+11X\)。所有根区间符号及系数误差均用有理数精确计算。

| 合成输入 | 初始 \(m\) | 最终 \(m\) | \(\gcd(m,P_0)\) | 两场最高修正位 |
|---|---:|---:|---:|---:|
| \(1000000007\cdot1000000009\) | 3982 | 3982 | 2 | \(1368668,-5413924\) |
| \(8072^5-1\) | 8072 | 8073 | 3 | \(31471952,-28095852\) |

两组各 10 个缩放区间均在半径 \(2^{-38}\) 内变号，归一化系数误差和均小于 \(2^{-40}\)。第二例的初始值被 \(\ell\) 整除，调整以后仍与 \(P_0\) 有公因子。最大修正位已达到 \(0.48m^2\)，说明保留最高位余量是实质要求。这一步未测试随机普通列的秩。
