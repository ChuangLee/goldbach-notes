# [B] X119　短桶的两次独立取样能否替代同址平方

[推过] 接 USE §3 与 X112 ONE §1。**能替代，决定因素是同桶中有几份合法原件。** 门经过算术筛选后，桶长最多 $(\log N)^{2-\epsilon}$ 时，所有多占用造成的真表总损失低于双素主项尺度。给每桶总量还可直接按镜像重编。桶长达到 $(\log N)^2$ 时，同一分数对真表就失效。

## 1　接口和结论

$N$ 为大偶数，$I=[N/3,2N/3]\cap\mathbb Z$，$L=\log N$，$l=\log L$，$P=1_\mathbb P$。$\mathfrak S_N$ 为含 2 的 Goldbach 奇异级数，$M=\mathfrak S_NN/L^2$，$p_N=\sum_I P(x)P(N-x)$ 为未知有序行数。固定 $0<\epsilon<2$，置
$$
 Y=N^{1/l},\quad y=\sqrt N/L^{10},\qquad
 U(x)=1_{P^-(N-x)>Y},\quad A(x)=\sum_{p\mid x,\ p\le y}1 .
$$
$p$ 取素数。$A$ 也可换成 X112 ONE 的有界短因子罚，只用它在 $P^-(x)\le y$ 时至少为 1，其余为零。把 $I$ 划为长至多 $H\le L^{2-\epsilon}$ 的连续整数桶。对任意无帽非负表 $f$，记
$$
 z_B(f)=\sum_{x\in B}U(x)f(x),\qquad
 S(f)=\sum_B(2z_B(f)-z_B(f)^2)-3\sum_I A(x) f(x).
$$
若事先只许在 $P^-(x)>y$ 的地址赋权，罚项可省。先过粗门再按桶求和是明确的前端权限。只给 $\sum_B z_B$ 或分别给原始桶质量与门中地址数，不能按此公式求平方和。门也比 X109 一批小带未命中更强。

令
$$
 T=\left(\int_{N/3}^{2N/3}\frac{dt}{\log t}\right)
    \prod_{\substack{p\le Y\\p\nmid N}}\left(1-\frac1{p-1}\right)
 \asymp Ml .
$$
有 $S(P)=T+o(M)$。只须一条 $S(f)\ge T-o(M)$，就有
$$
 \sum_{U(x)=1}(f(x)-P(x))^2=o(M),\qquad \sum_I A(x)f(x)=o(M). \tag{1}
$$
若分桶在 $x\mapsto N-x$ 下封闭，记镜桶 $\bar B=N-B$。对任意两张通过的表 $f,g$，还成立
$$
 \sum_B z_B(f) z_{\bar B}(g)=p_N+o(M),\qquad
 \sum_I U(x)U(N-x) f(x) g(N-x)=p_N+o(M). \tag{2}
$$
第一式重编仅需两列桶总量。第二式保留双门，未控制被舍掉的无帽交叉项。$T$ 有独立定标，(2) 的数值仍须实读，(1) 本身不给 $p_N$ 正下界。

## 2　外部定标和重占用

**真素行。** 对 $x\in I$ 素筛 $N-x$，略去 $p\mid N$ 时最多影响一行。乘法密度为 $1/(p-1)$，取水平 $D=N^{1/4}$，筛比 $l/4$。由 [Ford 定理 3.4](https://ford126.web.illinois.edu/sieve2023.pdf#page=35) 的 Bombieri–Vinogradov 及 [定理 3.6(b)](https://ford126.web.illinois.edu/sieve2023.pdf#page=38) 的基本引理，余项和及主项误差都是 $o(M)$，故 $\sum_I UP=T+o(M)$。Mertens 乘积中漏去 $p\mid N,\ p>Y$ 仅费 $O(L/(Y\log Y))$ 相对量。

**允许地址。** 令 $W=\{x\in I:U(x)=1,\ P^-(x)>y\}$，$J=W\setminus\mathbb P$。$x\in J$ 必为 $uv$，$y<u\le\sqrt N$，$u,v$ 均素。固定 $u$，筛 $v$ 至 $Z=N^{1/20}$，$N-uv$ 至 $Y$。若 $u\mid N$，因最终 $u>Y$，不影响这两层筛。由 [Ford 定理 2.4](https://ford126.web.illinois.edu/sieve2023.pdf#page=18) 上界为
$$
 \ll\frac{\mathfrak S_N N}{u L\log Y}+O(Z\log^{O(1)}N).
$$
实际局部密度按每个素模删去的不同余类计，交叠只在 $p\mid N$，这里 $u>Z$。取整余项每个平方自由模至多 $2^{\omega(d)}$。对素数 $u$ 求和，用 $\sum_{y<u\le\sqrt N}1/u\ll l/L$，得 $|J|=o(M)$。

**两种近碰撞。** 一种是 $x,x+h\in W$，另一种是 $x,N-x+h\in W$，其中 $0<|h|<H$。前者在 $Z$ 筛 $x,x+h$，在 $Y$ 再筛 $N-x,N-x-h$。后者在 $Z$ 筛 $x,N-x+h$，在 $Y$ 再筛 $N-x,x-h$。两种情况下 $p\le Y$ 通常删四类，$Y<p\le Z$ 通常删两类。根的差只涉及 $h,N,N\pm h$，故异常素数在 $hN(N-h)(N+h)$ 的素因子中。略过 $p\le 5$，其余异常总损失 $\ll l^C$，把素数在 $L$ 处分开，前段用 Mertens，后段用因子数即可。沿用定理 2.4，筛维数至多 4，取整余项每模至多 $4^{\omega(d)}$，每种合计
$$
 \ll H\left(\frac{N l^C}{L^2(\log Y)^2}+Z L^{O(1)}\right)=o(M).
$$
[Gallagher，1976，pp.4–5 特别是式 (4)](https://doi.org/10.1112/S0025579300016442) 已用素元组上筛控制短区间矩。这里取两个筛限和反射的四个根，只需上界。

## 3　从桶分数回到地址

令 $n_B=|W\cap B|$，$e_B=1_{n_B>0}$。同向碰撞给 $\sum n_B(n_B-1)=o(M)$，所以 $\sum e_B=T+o(M)$，真表的桶平方和与其桶总量相差 $o(M)$。真罚项为零，得到 $S(P)$。

有地址的桶中，$2z-z^2=1-(z-1)^2$。空桶中通过 $U$ 的质量 $z$ 至多是该桶罚重 $a_B=\sum_{x\in B} A(x)f(x)$，故 $2z-z^2-3a_B\le-z^2-a_B$。故
$$
 \sum_B(z_B-e_B)^2+\sum_{e_B=0}z_B+\sum_I A f=o(M). \tag{3}
$$
等式按三项各为 $o(M)$ 理解。由非负性 $\sum_B z_B^2\ge\sum_I Uf^2$。因此逐点分数至少为 $S(f)$。在 $U=1$ 的素点损失为 $(f-1)^2$，短因子点损失至少为 $f^2$，在 $J$ 上用 $f^2-2f\ge f^2/2-2$ 即得 (1)。

镜像双占用 $\sum_B e_B e_{\bar B}=p_N+o(M)$。下界取所有真双素行，合并同桶只损 $o(M)$。上界对每对双占用桶各取见证，错位由第二类近碰撞支付，精确对位的合数例外至多 $2|J|$。真双素行 $p_N\ll M$ 由同一定理 2.4 筛 $x,N-x$ 到 $Z$。于是把两边 $z$ 展开成 $e+(z-e)$，误差积由 (3) 和 Cauchy 控制。线性项在双占用桶用 $O(M)$ 个位置作 Cauchy，在空桶用 (3) 的一范，得 (2) 第一式。逐址双门乘积由非负性至多为镜桶乘积，真双素子集由 (1) 贡献至少 $p_N-o(M)$，得第二式。

## 4　同一批原料给旧法

* 若每桶均匀独立取两次，允许取回同一地址，给出的是 $(z_B/|B|)^2$。按 $|B|^2$ 还原即可。只取两个不同地址则去掉了平方对角，以上论证不适用。若已给全部 $z_B$，旧法可直接计算 $S$ 和镜像式，不需同址二阶入口。若只给一个汇总 $S$，镜像式仍需另读。若给逐址门和权，旧法当然可逐址处理。
* 只防删时，取 $S_1(f)=\sum_B\min(z_B,1)-3\sum_I A f$，同样有 $S_1(P)=T+o(M)$。由 $\min(\sum t_i,1)\le\sum\min(t_i,1)$ 对非负数成立，$S_1(f)\ge T-o(M)$ 推出 $\sum_{U=P=1}(1-f)_++\sum_I A f=o(M)$，因为 $|J|=o(M)$。这足够把双素下界单向传给两张非负表。固定一枚 $U=P=1$ 的真行，把它的单位权增至 $1+\sqrt M$，所有截帽桶值不变，平方损失却为 $M$。即便要求总量守恒，从其余粗素点均摊移入 $\sqrt M$，也只损 $o(M)$ 截帽分数。
* 判断大桶时要求实际桶数 $\ll N/H$ 且 $L^2\le H\le N$，例如两端对称按固定宽度切。真表上 Cauchy 给 $\sum z_B^2/\sum z_B\gg H\mathfrak S_N l/L^2\to\infty$，截帽总量也至多 $O(N/H)=o(T)$。失效的是用 $T$ 定这两种分数的办法。这里没有对所有可能的大桶读数下结论。


**同价随机分桶。** [Cormode–Muthukrishnan 的 Count-Min 定理 3 证明](https://courses.grainger.illinois.edu/cs473/fa2013/misc/count-min-sketch.pdf#page=8) 已把非负桶积误差写成异址碰撞和。若可先任意重排原件，在镜面左半均匀随机排成长至多 $H$ 的桶，右半取镜像，中心自成一桶。不同左侧位置同桶概率 $O(H/N)$，所以 $W$ 上两种非对角碰撞的总期望均为 $O(H T^2/N)=o(M)$，这里 $\mathfrak S_N\ll l$。对固定真地址集先选一次分桶，高概率就够，随后可对任意过分数的表应用第 3 节。此权限下不需要四式筛。第 2 节多得到的是对所有预定的连续整数分桶同时成立，分桶无须随机或重排。
