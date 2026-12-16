# X112 · 最大度与配对测试

[B] 推过。简单图、无自环、总边权为 1、各边权非负，表的密度按格子计。

## 有限表

把各行允许的边并成不交图，最大度不超过 \(b-1\)，\(b\ge2\)。总顶点 \(n=bm\)、恰填 \(h=sm+t\) 个 1，\(0\le t<m\)。[Hajnal–Szemerédi 等势着色定理](https://kostochk.web.illinois.edu/docs/2008/cpc08k.pdf#page=4) 给出每色 \(m\) 点的 \(b\) 着色。均匀取 \(s\) 个整色，再随机取一个剩余颜色中的 \(t\) 个均匀点。对任一条边，因两端异色，命中概率恰为
\[
 J_b(h/n)=\frac{s(s-1)+2s(t/m)}{b(b-1)}.
\]
\(h=n\) 时全填。故存在填法使任意预先指定的加权边命中率至多 \(J_b\)。若各行都能分为完整的 \(b\) 点团，把所有团边等权，按相邻整数间线性插值的凸性得同一数为下界。这样单行也精确。若总数非倍数，补 \(<b\) 个虚点，先多选虚点数那么多个 1，再去掉虚点和多余的 1。由非负性，上界误差 \(O(b/n)\)。下界端有余块时要另计丢弃格数。

[Hoernig 命题 1](https://run.unl.pt/bitstream/10362/42507/1/Symcorr_rev2.pdf#page=2) 的交换 Bernoulli 最小相关系数 \(r_*\) 已给 \(J_b(p)=p^2+r_*p(1-p)\)。[Jayram–Vondrák 引理 3](https://theory.stanford.edu/~jvondrak/data/G-realizable.pdf#page=5) 直接给 \(G\to K_b\) 时边缘律的拉回。[Bisections of graphs 定理 1.13 的证明](https://www.math.cmu.edu/~ploh/nsa/2013-bisection.pdf#page=33) 已用均衡着色随机合并颜色类。新用处主要在下述算术取样。

## 同余分块

[推过] \(L=\log N,w=L/\log L,W=\prod_{\ell\le w}\ell,\rho=\phi(W)/W\)，以含 2 的哥德巴赫奇异级数记 \(\mathfrak S(N)\)。在最小因子盒中，预删 \((v,N)>1\) 的粗列与 \((q,N)>1\) 的素行；它们不能贡献中央素命中。把 \(v\) 按模 \(W\) 分组，每类顺序切成 \(b=\lceil6\rho L\rceil\) 点团。余块总损 \(\le bW=N^{o(1)}\)，相对多项式大的列数可忽略。每个 q 在每团上是否满足 \((N-qv,W)=1\) 为常值，可预判。须将 \(J_b\) 应用于**激活的格子**。若用 GRH，固定行按单位类计粗 \(v\) 的比例可由最大素因子分解、模 \(W=N^{o(1)}\) 的素数定理给出。激活比例为 \((1+o(1))\rho\mathfrak S(N)\)。

若总命中密度 \(\ge D\mathfrak S(N)/L\)，则激活格密度至少 \((D+o(1))/(\rho L)\)，故全部团边计的归一同中率下界为
\[
 \frac{\rho L^2}{\mathfrak S(N)}
 (\rho\mathfrak S(N))\,J_b((D+o(1))/(\rho L))
 =\frac{s(s-1+2\theta)}{36}+o(1),\qquad s+\theta=6D .
\]
取 \(D=1.20\) 得 \(7\cdot6.4/36=1.24444\ldots\)。此处需要原单边超额盒成立。

素数三元组 \(q,N-vq,N-v'q\) 的奇异积逐合法对**统一渐近** \(\mathfrak S(N)/\rho\)。当 \(\ell\le w\)，两斜率在单位类中相同，局部根数为 \(1+1_{\ell\nmid N}\)。其余素数，除 \(\ell\mid Nvv'(v-v')\) 外只付 \(O(\ell^{-2})\)。异常因子的倒数和，\(w<\ell\le L\) 用 Mertens 得 \(O(\log\log L/\log L)\)，\(\ell>L\) 由因子个数得 \(O(1/\log L)\)。若不删 \((v,N)>1\)，整条线性式会有固定素因子。此校准是 [Martin 的 UH](https://arxiv.org/pdf/math/9909180#page=3) 自然主项的特例，三素数上界仍是独立输入。

若数据先定，随后在各同余类内取独立随机完美匹配，期望按无放回二点取样计算，可逼近类密度平方。先公开匹配再交对手填表时，只要密度 \(\le1/2\)，每边至多取一端就能令同中率为零。两种量词导致不同价格。
