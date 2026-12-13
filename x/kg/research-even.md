# X19 · 把素数对删掉，寻找固定层的异常

## X19　最先攻击两处

**最新分支**见[同一层内的两个盒](research-even-box.md)。局部容量淘汰了下文的第二种填法，并给出一个能通过容量的替代例子。

[B] [推过]。接 [X18 的删除测试](research-hinge.md) 和 [X01 的双标记](research.md)。沿用大偶数 $N$，$p\in I=(N/4,N/3]$ 为素数，$n=N-p$，$X=N/12$，$L=\log N$，$S=\mathfrak S(N)$ 取 [X17](research-comb.md) 的归一化。$G=\sum_{p\in I,\ n\ {\rm prime}}\log p\log n$。定义

$$
 B_D(n)=\sum_{d\mid n}\mu(d)(\log(D/d))_+,\qquad B(n)=B_{\sqrt n}(n),\qquad
 e_k(N)=\frac{1}{SX}\sum_{\substack{p\in I,\ n\ {\rm sf}\\ \omega(n)=k}}\log p\,B(n).
$$

sf 表示平方自由。以下每次使用 $e_k$ 都有 $k\ge2$，连权重也可以只在合数上生成。下面的蕴含依赖[端点估计 C](research-even-bounds.md)；涉及无穷层与固定层的交换另依赖同稿的尾界 T。

**两笔足够的预算**。设 $c_2=\log 2$，$c_4=\frac34\zeta(3)-\frac{\pi^2}6\log 2$，$c_{\ge6}=\frac12-c_2-c_4$。它们是普通整数上的带符号均值，约为 $0.693147,-0.238639,0.045492$。要攻的真实素数输入为

$$
 \limsup_{N\ {\rm even}}(e_2-c_2)\le\tfrac18,\qquad
 \limsup_{N\ {\rm even}}\left(\sum_{m\ge3}e_{2m}-c_{\ge6}\right)\le\tfrac18 . \tag{A}
$$

两项都是独立待攻的单边估计。若都成立，$G/(SX)$ 的下极限至少为 $1/2+2c_4>0.022$。第一项只数 $p+qr=N,\ q<r$，每行权 $\log p\log q$。第二项保留同一合数行上所有除数的相消及不同行之间的相消。**四因子一律免估。** 更灵活的条件是两个超额之和严格小于 $1/2+c_4$，留固定余量。

**反向**。若某列偶数上 $G=o(SX)$，两项超额之和至少 $1/2+c_4-o(1)>1/4$。转子列后，或半素数层超额严格超过 $1/8$，或存在一个固定 $m\ge3$，使

$$
 \limsup(e_{2m}-c_{2m})>\frac{1}{8(m-2)(m-1)}. \tag{B}
$$

右端由 $m=3$ 起恰好加成 $1/8$。尾界 T 允许先丢掉统一小的尾，再对有限项取上极限。故也可以只给每个固定层分别证反向的不等式，允许起始 $N$ 随层数变化。大偶数无解必触发此诊断。在这个特定区间内表示偏少也会触发它。

### 删除测试与两次对折

在 X18 的固定 $D$ 版本，令 $A_D=\sum\log p\,\mu^2(n)B_D(n)$，$E_D=\sum_{\mu(n)=1}\log p\,B_D(n)$。逐行有 $J_D=2E_D-A_D$。删除互补端的素数不改变 $E_D$，会改变 $A_D$。若保留 X18 的 SHmid、SHcorner 与普通侧，$E_D\le4SX/5$ 就足以通过原来的 SHJ。单靠 $E_D$ 的定义没有支付这几项。

现在把 $D$ 放回每行自己的中心。对任意平方自由 $w>1$，互补除数给
$B_D(w)-\mu(w)B_{w/D}(w)=\Lambda(w)$。所以奇数个素因子时 $2B(n)=\Lambda(n)$。令 $A_*=\sum\log p\,\mu^2(n) B(n)$，则

$$
 \frac{A_*}{SX}=\frac{G}{2SX}+\sum_{m\ge1}e_{2m}. \tag{C0}
$$

[端点 C](research-even-bounds.md) 直接以普通 BV 加一个对数宽度的误差给 $A_*=(1+o(1))SX$。因此总和本身会读回 $G$。拆层后才有新的攻点。

**剥掉最大素因子**。对偶数层 $k\ge2$ 写 $n=Pv$，$P=P^+(n)$。把 $P\mid d$ 与 $P\nmid d$ 分开，对 $v$ 用上式，

$$
 B(n)=\Lambda(v)-2B_{\sqrt{v/P}}(v). \tag{D}
$$

$k=2$ 时只剩 $\log v$。$k\ge4$ 时第一项恒零，$P\ge\sqrt n$ 时第二项也消失。留下的除数上界满足 $D^2/v=1/P$。同一动作同时制造短除数和可用上界筛的两个线性式 $P,N-vP$。这使[尾界 T](research-even-bounds.md) 可以只在普通整数上算二次矩。

**剥掉最小两枚**。令 $q<r$ 为最小两枚素因子，$x=\log q,y=\log r,u=n/(qr)$。把每个 $b\mid u$ 对应的 $b,qb,rb,qrb$ 合并，得到梯形权

$$
 B(n)=\sum_{bc=u}\mu(b)
 \left[\min\left(x,\frac{x+y-|\log(b/c)|}{2}\right)\right]_+. \tag{E}
$$

这来自 $t_+-(t-x)_+-(t-y)_++(t-x-y)_+$，$t=\log(\sqrt n/b)$。在偶数层交换 $b,c$ 不改符号。四因子 $q<r<s<P$ 只余 $b=s,P$ 两个负号，故
$B(n)=-\min(2x,(\log(qrs/P))_+)\le0$。代回 (C0) 得到 (A) 的预算。

从六因子起，若整行 $B>0$，必有一对正贡献 $b\le c$。$b=1$ 时 $u>qr$ 不可能命中。故 $b,c$ 都是至少有两个素因子的合数，$qr<b$，$c<qrb$。特别地

$$
 n^{1/4}<b\le c<\sqrt n,\qquad 1\le c/b<qr . \tag{F}
$$

由 $n=qrbc<(qrb)^2<b^4$ 和 $c<qrb$ 即得。这个条件只用来筛掉无望的正贡献，不能把命中次数当作整行权。六个形式对数全为 1 给 $B=6$，末个改为 3 给 $B=-2$。连续微扰可取互异正标签。在每层先取正部会丢掉下文用到的相消。

### 一条积分生成全部普通整数基准

[推过] 令 $b_k(t)=\sum_{A\subseteq[k]}(-1)^{|A|}(\frac12\sum_i t_i-\sum_{i\in A}t_i)_+$。对每个固定偶数 $k\ge2$，

$$
 c_k=\lim_{N\to\infty}\frac1X\sum_{\substack{n\in N-I,\ n\ {\rm sf}\\\omega(n)=k}} B(n)
 =\frac1{k!}\int_{\substack{t_i>0\\\sum t_i=1}} b_k(t)
 \frac{dt_1\cdots dt_{k-1}}{t_1\cdots t_k}. \tag{G}
$$

先限 $t_i\ge\delta$。对有序素因子组，固定前 $k-1$ 个后对最后一个用素数定理，$t_i=\log p_i/L$，区间长度给 $X/(p_1\cdots p_{k-1})$，素数密度给 $1/(Lt_k)$，$B$ 给 $L b_k$。其余变量按素数倒数求和，得 $dt_i/t_i$。边界零测，重复素因子可用 $\sum_{a>N^\delta}N/a^2$ 去除。最小因子 $q$ 与不取 $q$ 的项配对得 $|B|\le 2^{k-1}\log q$。若 $q\le N^\delta$，最大素因子 $P\gg N^{1/k}$，先给 $P$ 用 Chebyshev 上界，另 $k-2$ 个因子按倒数求和，归一化代价

$$
 \ll_k \sum_{q\le N^\delta}\frac{\log q}{q L}
 \big(1+\log(L/\log q)\big)^{k-2}
 \ll_k \delta(1+|\log\delta|)^{k-2}
$$

在固定 $\delta$、$N$ 充分大时成立。连续积分同界。对真实 $p$ 固定 $v=n/P$ 筛 $P,N-vP$，多出 $O_k(S\,v/(\varphi(v)L))$，$\log p$ 与归一化吸收它，因为 $v/\varphi(v)\le 2^{k-1}$。故每个固定层有同样的边界控制。常数依赖 $k$，统一尾界另算。

利用一次齐次性，把 (G) 变成正正交象限上 $b_k(x)e^{-\sum x_i}\prod dx_i/x_i$ 的积分除以 $k!$，径向积分恰为 1。偶数 $k=2m$ 时把正部替换为半个绝对值。由 $|s|=(2/\pi)\int_0^\infty(1-\cos(ts))\,dt/t^2$，符号和分解成 $k$ 个正弦。每个坐标的积分都是 $\int_0^\infty e^{-x}\sin(tx)\,dx/x=\arctan t$。换序可逐个固定 $k$ 使用 $\int e^{-x}|\sin(tx)|\,dx/x\ll\min(t,1+\log(1+t))$。令 $u=2\arctan t$，

$$
 c_{2m}=\frac{(-1)^{m+1}}{4\pi(2m)!}\int_0^\pi
       \frac{u^{2m}}{\sin^2(u/2)}\,du,\qquad
 C(z)=\sum_{m\ge1}c_{2m}z^{2m}
 =\frac1{4\pi}\int_0^\pi\frac{1-\cos(zu)}{\sin^2(u/2)}\,du . \tag{H}
$$

现在才求和，因 $\sin(u/2)\ge u/\pi$，有 $|c_k|\le \pi^k/(4k!(k-1))$。$C(1)=1/2$。$c_2$ 可直接对较小坐标积分 $\int_0^{1/2}dt/(1-t)$。对 $c_4$ 分部积分两次，用 $\int_0^\pi u^2\log(2\sin(u/2))\,du=3\pi\zeta(3)/2$ 得开头公式。最后一式可将 $-\sum_{j\ge1}\rho^j\cos(ju)/j$ 逐项积分再让 $\rho\uparrow1$。$c_{\ge6}$ 取各固定层基准的和。阶乘界只管**每层先求和再取绝对值**，不控制逐行正部，更不自动约束真实反射。

### 偏差最终落到哪个固定区域

[推过] 令 $F_N(z)=\sum_{m\ge1}e_{2m}(N) z^{2m}$。[尾界 T](research-even-bounds.md) 给 $|z|<2^{1/100}$ 内局部一致有界。反例列的任一局部一致极限 $F$ 都满足 $F(1)=1$，与 $C(1)=1/2$ 分离。若以后能在圆盘内有内聚点的一组参数上独立得到 $F_N(z)\to C(z)$，解析唯一性即给 $G/(SX)\to1$。只在一个阻尼参数上相等不足以作此推断。

(B) 还可缩到素因子比例的固定小盒。把每个 $n$ 的 $k$ 枚因子随机排序，令 $t_i=\log p_i/\log n$，每行给质量 $\log p\log n/(SX)$，记所得测度为 $\nu_{N,k}$，则 $e_k=\int b_k\,d\nu_{N,k}$。参考测度 $\nu_k$ 为 (G) 中去掉 $b_k$ 后的测度。先取 $\delta$ 丢掉最小坐标过小的部分，再将截断单纯形分成有理小盒。紧区内 $\nu_{N,k}$ 一致有界，由刚才的两线性式筛对最大因子先求和即可。$b_k$ 连续，故可用阶梯函数在两种测度下同时逼近。持续正超额必在某一固定盒、某一子列上表现为下列情形之一。

- $b_k>0$ 的盒，真实质量高于参考质量一个固定正量。若 $k\ge6$，必须有 (F) 的双合数分解。
- $b_k<0$ 的盒，真实质量低于参考质量一个固定正量。

符号边界附近以 $|b_k|$ 的一致小量支付。盒可做得任意细，超额常数可随之缩小。半素数层只有第一种。这里加了 $\log n$，能读到占原素数源 $1/L$ 量级的稀少层。

### 两个故意造坏的世界

[推过] 只冻结 C、T、各层的符号支撑和参考密度，允许用常数倍改变一层的整张参考测度。删除素数层后有两种完全不同的填法。

- 每个偶数层都乘 2。总量 $2C(1)=1$，第一项超额为 $\log2$，第二项超额仅 $c_{\ge6}<1/8$。这种奇偶偏置会绕过只查高层的办法。
- 只把六因子层乘 $1+1/(2c_6)$。由 (H) 知 $c_6>0$，总量同为 1，半素数层超额为零，高层超额为 $1/2$。若攻击第一项漏掉高层，这个填法仍存活。

两例只测试这些汇总量。对 T 中逐行绝对值也可在普通整数源上照搬 (5)，筛 $P$ 一个素数，$SW(u)e^j/j^2$ 换成 $e^j/j$，去掉 $\log p$。因 $j\le L$，所得上界只会变小。固定常数倍不破坏指数尾。两个例子都未要求拟合实际素数的全部等差数列数据。下一轮筛掉第二例时应优先追查六因子盒的局部容量。

### 来源、旧墙与下一击

- [Bradley–Gupta 的均匀变量和](https://arxiv.org/abs/math/0411298) 用特征函数处理不同长度的区间。这里把交替差与指数径向积分接上，得到 (H)。
- [Ford–Maynard 的筛与反模型](https://arxiv.org/abs/2407.14368) 把因子比例区域纳入 Type I、II 的最佳界问题。先用它们的模型攻击 (A) 的输入。特别要查能否在固定 $k$ 上造成足够大的超额并保留所有已知的边际。
- [OpenAI 的素数前驱分拆](https://mathcommunity.github.io/oai-math-revised/papers/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/) 研究 $p-1$ 的有限维极限。此处目标换成 $N-p$ 的稀少层。普通弱收敛容许改动 $O(1/L)$ 比例的行，正好足以移动这里的读数。仓库[追踪页](../../notes/15-trajectory.md)列出的 Lin 补数条目尚未核到定理原文，未作为输入。
- [灵感] 优先找真实的 $p+qr=N$ 上界。对另外的层先攻 $m=3$，比较 (D) 的负部和 (E) 的双合数条件，保留整行符号。若上界筛只产生不分符号的倍数损失，就查负盒的缺口能否和正盒的盈余配对。

```sh
python3 x/kg start even -k 1
python3 x/kg why rev:EV19
python3 x/rev/gen/X19/layers.py
python3 x/rev/gen/X19/layers.py --layer 6
python3 x/rev/gen/X19/layers.py --row 1 1 1 1 1 3
python3 x/rev/gen/X19/layers.py --excess 1/8 1/8
python3 x/rev/gen/X19/layers.py --powers 1/2 1/50
python3 -m unittest discover -s x/rev/gen/X19
```

工具对 (H) 再分部积分，用 $\eta(s)=\sum_{i\ge1}(-1)^{i-1}/i^s$，得到
$$
 c_{2m}=(-1)^{m+1}\sum_{j=0}^{m-1}
 \frac{(-1)^j\pi^{2m-2-2j}}{(2m-1-2j)!}\,\eta(2j+1).
$$
$\pi$ 用 Machin 公式的交错级数夹住。$\eta$ 用 Euler 变换，内差分由 Gamma 积分知落在 $[0,1]$，截 $J$ 项后尾至多 $2^{-J}$。输出按 $10^8$ 倍向外舍入。两个超额输入是外给的假设，输出的表示数下界随这两个假设生效。
