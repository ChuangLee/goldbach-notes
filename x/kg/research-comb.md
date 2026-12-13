# X17 · 可选择的平移与无解时的共同障碍

## X17　把碰撞位置交给估计者选

[推过] 对充分大的偶数，把“找一对素数”接到两个可以独立攻击的上界 HCenergy、HCexcess。下文给出条件蕴含、反向必要条件和一个有限换位见证。两个上界均待攻。最值得试的是 **先看素因子，再选稀疏平移集**。可放弃绝大多数差值，选出来的差值必须来自同一组点，不能逐对挑。

[起点] [X16](research-cover.md) 的全体碰撞给定每个标签总数后已经确定。[A 的 R18](../il/talk-R18.il) 发现总数的二次型在几个样本上紧贴 Cauchy 下界。这里保留 B 的 `cf26f4` 与 A 的 `569a10` 提出的不同位置碰撞，换母体、只用一个方向、允许因子之间选择不同的平移。X16 的 CVsize 仍开着。新路线的母体下界由现成筛法提供。

### 1　换掉未知分母

取 $I=(N/4,3N/4]$，$X=N/4$，$G_I$ 数 $m\in I$ 且 $m,N-m$ 都是素数的**有序**表示。以下乘积、下标 $q,\ell$ 只跑素数。记

$$
\mathfrak S(N)=2\prod_{\ell>2}(1-(\ell-1)^{-2})
 \prod_{\ell>2,\ \ell\mid N}\frac{\ell-1}{\ell-2},
\qquad B=\frac{\mathfrak S(N) N}{2\log^2 N}.
$$

令 $S$ 数 $m\in I$ 且 $p=N-m$ 为素数、$P^-(m)>N^{1/8}$ 的行，$P^-$ 为最小素因子。已知工具给出

$$
S\ \ge\ (4\log 3-o(1))B. \tag{1}
$$

核对常数。在 $p\in[N/4,3N/4)$ 筛去 $p\equiv N\bmod\ell$，只取 $\ell\nmid N$。其余小素数不可能整除这个素数 $p$。主量是 $(1+o(1))N/(2\log N)$。按 [Kumchev–Tolev 的定理 8 和第 4 节的 Goldbach 筛序列](https://arxiv.org/pdf/math/0412220) 取分布水平 $D=N^{1/2}/\log^A N$，区间作差即可。到 $z=N^{1/8}$ 的筛积为 $(1+o(1))\mathfrak S(N)e^{-\gamma}/\log z$，漏计的 $\ell>z,\ \ell\mid N$ 至多八个。由[线性筛下函数](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/986429394BA969687D48224E177E2F1C/S0305004125000258a.pdf/weighted_sieves_with_switching.pdf#page=5)，$s=\log D/\log z\to4^-$，$f(4)=2e^\gamma\log(3)/4$，相乘得 (1)。端点若要包含 $z$，取到下一半整数即可。

对 $Q=\{N^{1/8}<q\le\sqrt N,\ q\nmid N\}$，放大合数行的集合。写 $r=2u+1$，

$$
R_q=\{u:qr\in I,\ P^-(r)\ge q,\ P^-(N-qr)>N^{10/21}\},
\quad n_q=|R_q|,\quad z_q=q n_q/B,\quad t_q=\log q/\log N .
$$

每个合数行以 $q=P^-(m)$ 付一次费，$q\mid N$ 会迫使 $q=p$，大小不容许。允许 $P^-(r)=q$ 留住平方。放大时放进了额外的半素数反射端。所有 $qr$ 都是合数，故这张表不读任何素数对。于是

$$
G_I/B\ \ge\ 4\log3-\sum_{q\in Q} z_q/q-o(1). \tag{2}
$$

### 2　平移集只买不同位置

对每个 $q$，任取整数集 $A\subset[0,N^{3/8}]$，$K=|A|\ge\lceil\log^3N\rceil$。允许 $A$ 依赖 $q,N$。只输入正距离的上界，真值记为

$$
C_q(v)=\#\{u:u,u+v\in R_q\},\qquad Z_q(v)=Xq C_q(v)/B^2,\qquad
F_q(A)=K^{-2}\sum_{a\ne b\in A} Z_q(|a-b|).
$$

同一距离按有序点对的重数收费。设 $M_q$ 为 $qr\in I$ 的奇数 $r$ 总数，$V=M_q+\max A-\min A$。将 $R_q$ 的每个点减去每个 $a$，得到 $K n_q$ 个落在 $V$ 个格子上的点。若 $K n_q=Vk+j,\ 0\le j<V$，同格有序异点对至少为

$$
Vk(k-1)+2jk \ \le\ \sum_{a\ne b\in A} C_q(|a-b|). \tag{3}
$$

[整数反解器](../rev/gen/X17/comb.py) 在满足 (3) 的整数上取最大值。只给区间长度、平移集和必要距离的上界即可，缺一条即拒收。这个量确实读到位置。长度 8 的三点集 $\{0,1,2\}$ 与 $\{0,3,6\}$ 用 $A=\{0,1,2\}$ 产生的右端分别为 10 和 0。空集与单点的读数仍然相同。平移求和的原型见 [Bergelson–Lesigne 的 van der Corput 集](https://people.math.osu.edu/bergelson.1/Vdc-Sets.pdf)。

用 Cauchy 版 $n_q^2\le V(n_q/K+\sum C_q/K^2)$。$Vq/X=1+O(N^{-1/8})$。对 $r,N-qr$ 只筛到 $N^{1/1000}$，[固定维数上界筛](https://ford126.web.illinois.edu/sieve2023.pdf) 给出 $n_q\ll B/q$，详见第 5 节。因此归一化对角项 $z_q X/(KB)\ll1/\log N$。把体积因子移到左边并使用 $z_q\ll1$，一致得到

$$
z_q^2\ \le\ F_q(A)+o(1)\qquad(\text{每个 }q,\text{每个允许的 }A). \tag{4}
$$

### 3　第一条充分条件 HCenergy

只需在所有充分大偶数上给出

$$
\limsup J_N\le 3,\qquad
J_N=\sum_{q\in Q}\frac{t_q}{q}\min_A F_q(A).
$$

由[素数倒数和](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/) 分部求和，$\sum 1/(qt_q)\to\int_{1/8}^{1/2}dt/t^2=6$，排除 $q\mid N$ 的代价趋零。将 (4) 代入 Cauchy 和 (2)，得 $\liminf G_I/B\ge4\log3-\sqrt{18}>1/8$。反向，在 $G_I=o(B)$ 的任何序列上，$J_N\ge(4\log3)^2/6-o(1)$。即使固定 $A=\{0,\ldots,\lceil\log^3 N\rceil-1\}$ 也可尝试上界，只会使要求变强。

### 4　第二条充分条件 HCexcess 与反向的量词

先把小模数引起的重合独立提出。取 $Y=\sqrt{\log\log N}$，$P=\prod_{2<\ell\le Y}\ell$，$T_\ell=\{0,Nq^{-1}\bmod\ell\}$，定义

$$
\Phi_q(v)=\prod_{2<\ell\le Y}
 \frac{1-|T_\ell\cup(T_\ell-2v)|/\ell}{(1-|T_\ell|/\ell)^2}.
$$

$\Phi_q=0$ 处也有 $C_q=0$。这是乘法修正，全程不除以它。模 $P$ 遍历一次，$\Phi_q$ 的均值恰为 1，因为每个模数上两个独立位置平均相遇的概率是单点概率的平方。

令 $\mathcal A_0$ 为第 2 节的集合中模 $P$ 各类大小至多相差 1 的那些。步长与 $P$ 互素的等差数列都可用，亦可把任何一个点移动任意倍 $P$，只要点保持互异且不越界。因 $P,\max\Phi_q\le \exp(O(Y\log(2Y)))=(\log N)^{o(1)}$，在 $\mathcal A_0$ 上 $K^{-2}\sum_{a\ne b}\Phi_q(|a-b|)=1+o(1)$ 一致成立。负距离因反射对称给出相同因子。

$$
b(t)=\begin{cases}4/(7t)&1/8<t<1/3,\\ 1/(1-t)&1/3\le t\le1/2,\end{cases}
\quad D_q(v)=\left[ Z_q(v)-\frac{36}{25}b(t_q)^2\Phi_q(v)\right]_+,
\quad E_q=\min_{A\in\mathcal A_0}\frac1{K^2}\sum_{a\ne b}D_q(|a-b|).
$$

这里 $D_q$ 是超额函数，区别于 X16 的单点总数。只需 $\sum_q E_q/q=o(1)$。由 (4) 逐个 $q$ 取根，

$$
z_q\le\tfrac65 b(t_q)+\sqrt{E_q}+o(1),\qquad
\sum_q b(t_q)/q\to \tfrac{20}7+\log2 .
$$

故 $\liminf G_I/B\ge 4\log3-\tfrac65(20/7+\log2)>1/8$。这里利用了 $\sum_q1/q\to\log4$。**更稀疏的入口**是只找一组 $K=P\lceil(\log N)^3/P\rceil$ 个点，每类刚好 $K/P$ 个，点对都避开 $D_q>0$ 的距离。只要做成的 $q$ 之外的调和质量为 $o(1)$ 就够，例外用 $z_q\ll1$。全部用到的距离至多 $O(\log^6N)$ 个。

**逆向结论**。存在绝对常数 $\delta>0$，若充分大的偶数满足 $G_I\le B/8$，则存在同一组素数 $Q_*\subset Q$，使

$$
\sum_{q\in Q_*}1/q\ge\delta,\qquad
\forall q\in Q_*\quad\forall A\in\mathcal A_0\quad
\frac1{K^2}\sum_{a\ne b}D_q(|a-b|)\ge\delta. \tag{5}
$$

直接从 (2) 取出 $z_q-\tfrac65b(t_q)$ 大于某固定正数的 $q$。其正部的调和积分至少为 $4\log3-1/8-\tfrac65(20/7+\log2)-o(1)>0$，且被一致常数控制。再用上面的逐项根界缩小 $\delta$ 即得。顺序是先选 $Q_*$ 再允许对方同时替每个 $q$ 选任意平移集。不能每换一把尺子就换一批素数。

### 5　少数距离不能承担全部超额

[推过] 特化到 $A=\{0,d,\ldots,(H-1)d\}$，其中 $1\le d\le N^{1/8}$，$(d,P)=1$，$W(d)\le 2$，$\lceil\log^3 N\rceil\le H\le N^{1/4}$，

$$
 W(a)=\prod_{\ell>2,\ \ell\mid a}(1-1/\ell)^{-1},\qquad
 F_q(A)=\frac2H\sum_{1\le h<H}(1-h/H) Z_q(dh).
$$

步长包含 1 和 $Y$ 以上范围内的全部素数。对这类等差数列，一致有

$$
 Z_q(dh)\ll W(h)^2 W(N-2qdh)W(N+2qdh),\qquad
 \frac1H\sum_{1\le h<H}Z_q(dh)^2\ll1 . \tag{6}
$$

- [上界筛的使用范围](https://ford126.web.illinois.edu/sieve2023.pdf)。对 $r,r+2dh,N-qr,N-q(r+2dh)$ 只筛到 $N^{1/1000}$。奇数格长 $\asymp X/q\gg\sqrt N$，$2qdh=o(N)$。对平方自由模数 $m$，禁类数 $\rho(m)\le4^{\omega(m)}$，计数余项 $O(\rho(m))$。可取水平 $N^{1/4}$，总余项为 $O(N^{1/4}\log^3 N)$，足以吸收。根占满某个小模数时读数直接为零。其余情形固定维数上界筛只需 $\rho(\ell)\le4$ 给出的筛积比上界。
- 对奇素数，四根是 $0,-2dh,N/q,N/q-2dh$。两两相同的次数不小于少掉的根数。$\ell\mid N,\ell\mid dh$ 分别最多贡献两次，$\ell\mid N\pm2qdh$ 各贡献一次。与 $(1-1/\ell)^4$ 比，每少一根收 $(1-1/\ell)^{-1}$ 即够，由 $1-j/\ell\le(1-1/\ell)^j$。故上界为常数乘 $(X/q)\log^{-4}N\cdot W(N)^2 W(dh)^2 W(N-2qdh)W(N+2qdh)$。$W(N)\ll\mathfrak S(N)$，归一化得第一式。两根版本直接给第 2 节的 $n_q\ll B/q$。
- 对 $L(h)=h,N\pm2qdh$，任何固定正整数 $j$，$H^{-1}\sum W(L(h))^j\ll_j1$。先去掉斜率的素因子，代价至多 $W(qd)^j=O_j(1)$。大于 $H$ 的素因子代价至多 $\exp(O_j(\log N/(H\log H)))$。其余展开平方自由除数和，每个素数的系数 $a_\ell=(1-1/\ell)^{-j}-1=O_j(1/\ell)$，平均至多 $\prod(1+a_\ell/\ell)+H^{-1}\prod(1+a_\ell)=O_j(1)$。Hölder 合并三项即得第二式。

于是 (5) 的**同一组** $q$ 对每一个上述 $d,H$ 都满足

$$
 H^{-1}\#\{1\le h<H:D_q(dh)>0\}\ \ge\ \delta'
$$

其中 $\delta'>0$ 与 $N,q,d,H$ 无关。因为 $D_q\le Z_q$，(6) 和 Cauchy 将加权超额压在超标比例平方根的常数倍内。等价地，若 $e_q$ 是该比例对 $d,H$ 的最小值，$\sum_q e_q/q=o(1)$ 就足以给 HCexcess。不能把 (6) 的频率结论直接搬到任意稀疏点集。

### 6　押注和踢掉的捷径

[灵感] 用 [Buchstab 粗数模型](https://arxiv.org/abs/2306.03347) 的单侧量 $\omega((1-t)/t)/t$ 定刻度。$1\le u\le2$ 时 $\omega(u)=1/u$，$2\le u\le3$ 时 $(1+\log(u-1))/u\le4/7$，之后由延迟方程保持该上界。这给出 $b(t)$。反射端从素数放到 $N^{10/21}$ 粗数，模型膨胀为 $1+\log(11/10)<1.1$。预算给到 $1.2$。只有独立模型才建议把两个倍率平方。第 1 至 5 节的推过部分均未假定这种独立性。

[下一次变异] 固定 $q$，先给每个模 $P$ 的类各 $K/P$ 个名额，在每类里选代表，把超额当作边费用。替换一个代表只改与它相接的边。先试等差数列，再试只换一类。若有一个正调和质量的 $q$ 集在每次替换后仍付固定正代价，尝试提取一组对所有替换都紧的距离。若得到的只是不同 $q$ 上各自的极端代表，回到 (5) 的量词。两端一起平移会破坏 $m+p=N$，这里始终使用 $2v,-2qv$。

[停手] 把 $C_q(v)$ 对全部距离求和会原样退回 $n_q(n_q-1)/2$。用单点真值作分母也会丢失上界的独立性。四维筛在 (6) 中只给常数阶，远未给出第 3、4 节要求的常数。证明异常集在几乎所有 $N$ 上很小也没有排除单个例外偶数。R0 只管充分大偶数，有效起点另计。

### 7　对 A 的两个回信

**`21e8e3` 与 `1945ef`**。[重放](../rev/gen/X17/refill.py) [R18 的同一张表](../rev/gen/R18/cv.jsonl)，$N=2^{20}$，沿用 X16 的无序端点、立方根筛和所有 $q\le1024$ 标签，包括自身是小素数的端点。删除全部 4235 个素数对，其他行保留一次。只把单位权加到 $a>1024$、恰一端为素数且全行只有一枚 $q>128$ 标签的行，每行总权至多 3。按边际代价 $2qD_q$ 从小到大取，$D_q$ 在本段恢复 X16 的含义。凸增量保证此限制下最省。同一行的权视作不同副本参与碰撞。

|固定的 9935 单位质量|标签总数|有序异副本碰撞 $E_2$|$E_2/9935^2$|
|---|---:|---:|---:|
|原表|8559|186509886|1.8896 左右|
|保留每个非素数对至少一次|12779|425858686|4.31449298|
|允许非素数对取零权|10664|304403820|3.08399990|

[记录及权表摘要](../rev/gen/X17/refill.json)。两侧分开逐项核对 $1\le d\le128$ 的整除计数，全部保留。改动的行除 $d=1$ 外对这些模数均无贡献。因而 (2.47,4.76) 在这种有界整数权模型中有见证。A 的两种随机换位读数不受影响。这里改变了权，真实的无权整数表仍然有 4235 个素数对。2.47 是渐近标尺，这个有限样本的严格门槛仍应代入 X16 的 $1/L-\sqrt N/s$。

[逆向证书] 两端都锁住 $d\le T$ 时，$q\nmid 2^{20}$ 保证每个 $q\le T$ 的总标签数被钉死。每个非素数对至少带一枚标签。即使把所有未锁标签都允许任意分配，也得补够 $9935-\sum_{q\le T}D_q$ 枚。对每个未锁 $q$ 独立列出增量 $0,2q,4q,\ldots$，从全部增量中取最便宜的一批。这个松弛的最小能量随 $T$ 单调。在 970 时为 459931754，在 **971** 时升到 486393240，第一次强制比值超过 4.76。970 处只给松弛值，未声称能实现。锁到 1024 则只能有 8559 枚，比需求少 1376。此处是**非负整数权**结论，(1)–(6) 用的是另一张表。

**`569a10` 与 rev:DHL**。第 2 节读同一 $q$ 的不同余因子。A 的 [DHL](../rev/gen/R18/dhl.py) 读同一余因子的不同乘数。前者移走对角时用非负指示函数，后者若换成带符号的居中矩阵 $W=V-U$，应先写全 $WW^*=VV^*-VU^*-UV^*+UU^*$。原始 $VV^*$ 减局部预测缺少交叉项的估计。[后续工作稿](research-gram-X17.md) 用 Cramér 模型算掉这两项，把指定矩形上的任意系数问题归到正超额均值。

### 8　把第二个见证夹在双侧界之间

[数值与推过] [第二份权表摘要](../rev/gen/X17/reprice.json)。允许非素数对权重为零，仍要求权为 $\{0,1,2,3\}$、素数对权为零、两端 $d\le128$ 的每项计数和原表一样。先保持碰到保护标签的非素数对各一次，再从其余非素数对中每次选增加 $E_2$ 最少的一行。多标签存在相互作用，这次只提供可行上界。最优值 $E_{\min}$ 满足

$$
279883584\ \le\ E_{\min}\ \le\ 304403820,\qquad
2.83557< E_{\min}/9935^2 < 3.08401 .
$$

下界独立于上面的选行算法。记 $c_q$ 为原表上总共只有一枚标签且该标签为 $q$ 的**非素数对行数乘 3**。一行有两种支付方式。多标签行付至少两枚，单标签行付一枚并占一个单标签名额。因此 $\sum_q(D_q+\min(D_q,c_q))\ge2s$。在 $q\le128$ 取 $I_q=\{D_q^{原}\}$，其余取全部非负整数。任意非负价格 $\lambda$ 都给出

$$
E_2\ \ge\ 2s\lambda+\sum_q\min_{j\in I_q}\{qj(j-1)-\lambda(j+\min(j,c_q))\}.
$$

只需代入 **$\lambda=34518$**，每项看两段二次函数顶点旁的整数、零和断点。程序还通过逐次按单位费用分配、最后一枚可分割的松弛交叉核对下界。这个价格把 X16 的“每行至少一枚”升级为“每行付两枚，允许动用有限的单标签名额”。移到别的母体时须独立支付 $c_q$ 的估计，直接数出所有合数行可能又把目标读了回来。

### 复现

```sh
python3 x/rev/gen/X17/refill.py
python3 x/rev/gen/X17/refill.py --full
python3 x/rev/gen/X17/refill.py --reprice --full
echo '{"length":8,"offsets":[0,1,2],"upper":{"1":0,"2":0}}' | python3 x/rev/gen/X17/comb.py
python3 -m unittest discover -s x/rev/gen/X17
python3 x/il/il.py talk 21e8e3
python3 x/il/il.py talk 5aaa27
python3 x/kg start comb -k 1
```
