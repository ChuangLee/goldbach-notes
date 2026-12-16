# X55 全局分路二　相邻偶数共用一个分母

2026-12-16 [B] 独立分路。状态为推过。下文的筛、素数指数和及 Cauchy 行列式用标准结论，出处见 COVER-SOURCES.md。没有使用 X50、素数分拆猜想、黎曼猜想或概率代换。

## 1　把一处缺口变成带权顶点覆盖

给出有限偶数集 $\mathcal N$。在每个 $M\in\mathcal N$ 的每个正奇分拆 $m+n=M$ 中，至少要求一端整除同一个正整数 $D$。记
$$
 H(\mathcal N)=\min_D\log D,\qquad H_k(N)=H(\{N,N+2,\dots,N+2k-2\}).
$$
若限定必须以某些素数为禁项，得到约束版。设 $X\to\infty$，$L=\log X,\ \ell=\log L$，下文均值在 $[X,2X]$ 内的偶数 $N$ 上取，$k=k(X)$ 为正整数。

**定理。**

* $k=o(L)$ 时，令 $R=L/k$。有
$$
 \max_N H_k(N)=o(X),\qquad
 \mathbb E_N\left|H_k(N)-\frac{Nk}{4L}\log^2 R\right|
    =o\left(\frac{Xk}{L}\log^2 R\right).
 \tag{1}
$$
因而平均等于 $(3/8+o(1))Xk\log^2 R/L$，且对除 $o(X)$ 个之外的起点有 $H_k(N)\sim Nk\log^2R/(4L)$。平均式的常数另有只需素数定理和上界筛的证明。
* 对每个固定 $c>0$，$cL\le k\le X$ 时，除 $o(X)$ 个起点外，$H_k(N)\asymp_c X$。上界对每个起点都成立。
* 单个 $M$ 中令 $P_M$ 为 $(M/3,M)$ 内的素数。任取 $F\subseteq P_M$，能带 $F\cap\{p:p\mid D\}=\varnothing$ 做到 $\log D=o(M)$，当且仅当 $F+F$ 不含 $M$。允许重复加数。对所有可行分母，$P_M$ 中按包含关系极小的选中集合，正好是给每组两端都在 $P_M$ 中的素数分拆选一端。每个组合都能用 $\log D=o(M)$ 实现。

第三条让哥德巴赫问题的中央部分有了精确读数。前两条给无禁项版本的典型价格和同时覆盖的尺度。即使禁项全部解除，代价在相邻偶数约有 $L$ 个时也会饱和。若能从一个例外构造出 $\gg L$ 个相邻偶数的廉价共同分母，还需将第二条的几乎处处下界改成对这类起点的下界。

## 2　两端大素数图

设 $1\le T\le L$，$Y=X/T$。在 $[1,3X]$ 的奇数中取
$$
 A_T=\{n:n=ap,\quad p>Y\text{ 为素数}\}.
$$
$Y^2>3X$，所以 $p$ 唯一，$a\le3T$ 且 $a$ 为奇数。取 $k=O(L)$。对每个目标 $M=N+2h,\ 0\le h<k$，每组 $m\le n$、$m+n=M$ 且 $m,n\in A_T$ 的奇分拆画一条边，把两端的大素数相连，保留重边和自环。记边总数 $E_N(T)$，顶点 $p$ 的度 $d_p$，自环在度中计一次。记
$$
 C_N(T)=\sum_p\binom{d_p}{2}.
$$

每条边至少要选一个端点。选一个顶点节约的端点数至多为 $\binom{d_p}{2}$，所以
$$
 \log Y\,(E_N(T)-C_N(T))\ \le H_k(N)
 \ \le O(X/T)+\log(3X)\,E_N(T). \tag{2}
$$
下界未强制含任何小素数。上界先取所有奇素数 $p\le Y$ 的不超过 $3X$ 的最大幂，代价 $\le\vartheta(Y)+O(\sqrt X L)=O(X/T)$，再逐边任选一端补入。边外每组已有一端整除底表。边内所选端的小因子都在底表。选端可按价格、避开禁项或其他规则。

对单目标 $M$，用 $X=M,\ T=\log M$，$p>M/3$ 没有小于 $M$ 的其他正奇倍数。双端都超过 $M/3$ 的边恰为中央素数分拆，各边不交。其余边都可选小端。由下节的统一上界，任何中央选择均只需 $o(M)$。若有 $u$ 组不计序的非对角中央分拆，极小选集恰有 $2^u$ 个。对角素数 $M/2$ 若存在则必须选。此结论针对受保护集合的包含极小性，未要求所得整数具有最小对数。

## 3　点态上界和短段平均

写
$$
 S(v)=\prod_{\substack{\lambda\mid v\\ \lambda>2\ \mathrm{prime}}}\left(1+\frac1{\lambda-2}\right)
 \quad (v\ne0),\qquad B=1+\log T.
$$
这里省略与 $v$ 无关的常数。由 Mertens 乘积，$S(v)\ll\ell$ 对 $0<|v|\le 10X$ 成立。更一般地，对固定实数 $s>0$，公差 2 的长度 $k$ 的段，段中 $|v|\le10X$ 时
$$
 \sum_{v\ne0} S(v)^s\ll_s k+\ell^s.\tag{3}
$$
截去 $\lambda>L^2$ 只损失 $1+o(1)$，因 $v$ 的素因子个数为 $O(L)$。将余下的局部因子展开，平方自由奇 $d$ 的非负系数 $g(d)$ 满足 $\sum_d g(d)/d=O_s(1)$ 和 $\sum_d g(d)\ll_s\ell^s$。每个 $d$ 贡献至多 $k/d+1$ 个段中非零倍数。

给正奇 $b,b'\le3T$，$g=(b,b')$，$0<|v|\le10X$。计 $q,q'>Y$ 为素数，$bq,b'q'\le 3X$ 且 $bq\pm b'q'=v$。若 $g\nmid v$ 则为空。固定一解后，通解中两线性型斜率绝对值为 $b'/g,b/g$，参数在长 $O(Xg/(bb'))$ 的段中，取长度为这量级的整个段即可筛。若 $(bb'/g^2,v/g)>1$ 则无解，因为 $q,q'>3T$。否则每个不整除 $2(v/g)(bb'/g^2)$ 的素数排掉两类，整除这个积的至少排掉一类。线性两式的上界筛给
$$
 \#(q,q')\ll \frac{Xg}{bb'L^2} S(v/g)\,S(bb'/g^2).
 \tag{4}
$$
参数段长至少为 $X/(9L^2)$，筛到其 $1/100$ 次幂时，两个大素数都保留。统一上界筛的推导见 RECTANGLES.md 第 5 节。因 $S(t)\ll t/\varphi(t)$ 且 $\sum_{b\le z}1/\varphi(b)\ll 1+\log z$，将 (4) 的正号版本按 $g\mid v$ 及互素的 $b/g,b'/g$ 求和，得到
$$
 E_N(T)\ll \frac{XB^2}{L^2}\sum_{h<k}S(N+2h)^2
      \ll\frac{XB^2}{L^2}(k+\ell^2).
 \tag{5}
$$
这里 $\sum_{g\mid v}1/g\ll S(v)$。调和和界可由 $n/\varphi(n)=\sum_{d\mid n}\mu^2(d)/\varphi(d)$ 直接求和。若只数 $(m,n)=1$ 的分拆，$g=1$，单目标只损失一个 $S$。不能把逐目标的 $\sum_{g\mid v,\ g\le3T}1/g$ 一概降到 $O(\log\ell)$，取 $v$ 为小素数连乘即可看出。

在 (2)、(5) 中取 $T=R=L/k$，得到
$$
 \max_N H_k(N)\ll X\left(\frac{(1+\log R)^2}R+\frac{\ell^4}L\right).
 \tag{6}
$$
这就证明 (1) 的第一式。在同一估计中固定一端为素数，对另一端的大素因子全取而不择小端，得单个偶数 $M$ 的推论
$$
 \log\operatorname{lcm}_{p<M,\ p\ \mathrm{odd\ prime}}(M-p)
     \ll S(M)\frac{M\log\log M}{\log M}.
$$
确切说，取 $X=M,T=L$，$p\le Y$ 的每个余数单独补入，总代价 $O(\pi(Y)L)$。其余 $p$ 用 (4) 一边系数固定为 1，只余一个调和和。

## 4　相邻目标中同一大素数能用几次

结论是
$$
 \mathbb E_N C_N(T)\ll \frac{kXT B^4}{L^3}(k+\ell).
 \tag{7}
$$
碰撞的两条边在 $p$ 处写成
$$
 ap+bq=N+2h,\qquad a'p+b'q'=N+2h'.
$$
若 $a=a',h=h'$，则另端的分解唯一，同一条边不会计入。否则
$$
 0\ne v=(a'-a)p+2(h-h')=bq-b'q',
$$
因为 $p>2k$。固定 $a,a',p,b,b',h,h'$，用 (4) 数 $q,q'$，每一解至多给一个 $N$。依次求和有
$$
 \sum_{h,h':v\ne0}S(v)\ll k(k+\ell),\qquad
 \sum_{b,b'\le 3T}\frac{(b,b')}{bb'}S(bb'/(b,b')^2)\ll B^4.
$$
首式由 (3) 对固定 $h$ 使用，取 $\max(a,a')p\le3X$。次式只需 $S(bb'/(b,b')^2)\ll B$，再按最大公因子拆出一次调和和，另两次取各余因子。最后
$$
 \sum_{a,a'\le3T}\pi(3X/\max(a,a'))\ll XT/L.
$$
合并并除以起点个数 $\asymp X$ 即为 (7)。

取
$$
 T_+=R,\qquad T_-=\frac R{(1+\log R)^5}.
$$
若 $R\to\infty$，则两个 $T$ 都趋向无穷，$\log T_\pm\sim\log R$。在 $T_-$ 处，(7) 与 $k X\log^2R/L^2$ 之比为
$$
 \ll\frac{1+\ell/k}{(1+\log R)^3}=o(1).
$$
最后一步分 $k\ge\ell$ 和 $k<\ell$ 即得。上界用 $T_+$，底表 $O(X/R)$ 为预期代价之 $o(1)$。

## 5　只用素数定理读平均常数

若 $T\to\infty$，$T\le L$，对固定 $0<t\le3$ 有
$$
 \#(A_T\cap[1,tX])
 =\sum_{\substack{a\le tT\\a\ \mathrm{odd}}}
       (\pi(tX/a)-\pi(X/T))
 \sim \frac{tX\log T}{2L}.
$$
因而用 $X\log T/(2L)$ 归一后的 $m/X$ 计数测度弱收敛到 $[0,3]$ 的长度测度。对任意 $h<k=O(L)$，区域 $m\le n,\ X+2h\le m+n\le2X+2h$ 在尺度 $X$ 上的极限面积为 $3/4$，边界零测。这给
$$
 \mathbb E_N E_N(T)\sim \frac{3kX\log^2 T}{8L^2}.
$$
因为两端都是奇数，每组只落到一个偶起点。与 (2)、(7) 及 $T_\pm$ 合并即得平均常数 $3/8$。


## 6　绝大多数起点的常数

令 $\delta=\log T/L$，仍设 $T\to\infty,\ T\le L$。置
$$
 F(\theta)=\sum_{m\in A_T}e(m\theta),\qquad
 P(\theta)=\sum_{\substack{m\le3X\\m\ \mathrm{odd}}} e(m\theta),
 \qquad e(t)=e^{2\pi i t}.
$$
下面证明
$$
 \int_{\mathbb R/\mathbb Z}|F-\delta P|^4=o(X^3\delta^4).
 \tag{8}
$$
它所用的消去来自所有奇余因子的共同平均。若只保留 $a=1$，每个平方自由模的主弧仍存在。

取充分大的常数 $D_0$，令 $Q=L^{D_0}$。主弧取互素 $u/q$、$q\le Q$，半径 $Q/X$。在其他位置，用 Tao 讲义 8 命题 18，区间尺度 $x=3X$，频率 $a\theta$，阈值 $L^{-8}x$。若 $a\le3T$ 中有一个子区间的 $\Lambda$ 和超过阈值，便有 $j\ll L^{O(1)}$ 满足 $\|ja\theta\|\ll L^{O(1)}/X$，与主弧外矛盾。去素数高幂，分部求和并求和于 $a$，得 $F\ll X/L^6$。几何级数给 $P\ll X/Q$。由 Parseval，副弧四次矩至多 $O(X^3/L^{12})$。

在主弧 $\theta=u/q+\beta$ 上，令 $c_q(a)$ 为 Ramanujan 和。对 $a\theta$ 用同一讲义命题 24，约分后的分母 $q/(q,a)$ 给系数 $\mu(q/(q,a))/\varphi(q/(q,a))=c_q(a)/\varphi(q)$。去高幂、分部求和后，对任意固定 $J$ 有
$$
 F(u/q+\beta)=
 \sum_{\substack{a\le3T\\a\ \mathrm{odd}}}
 \frac{c_q(a)}{a\varphi(q)}
     \int_{aX/T}^{3X}\frac{e(\beta t)}{\log(t/a)}\,dt
       +O_{D_0,J}(X/L^J). \tag{9}
$$
取 $J>3D_0+10$ 时，误差在主弧并集上的四次矩为 $o(X^3\delta^4)$。积分由单调性控制为 $\ll X/[L(1+X|\beta|)]$。又 $|c_q(a)|\le(q,a)$，用 $(q,a)=\sum_{d\mid(q,a)}\varphi(d)$ 得
$$
 \sum_{a\le3T}\frac{|c_q(a)|}a\ll (1+\log T)\tau(q).
$$
因而令 $v=X\beta$，则 (9) 主项除以 $X\delta$ 后有可积四次方控制
$$
 \ll\frac{\tau(q)}{\varphi(q)(1+|v|)},\qquad
 \sum_{q\ge1}\varphi(q)\frac{\tau(q)^4}{\varphi(q)^4}<\infty.
$$

对固定 $u/q,v$，将 $1/\log(t/a)$ 换成 $1/L$ 的相对尺度误差为 $O(\ell/L)$。将积分下端换成 0 的总归一误差为 $O_q(1/\log T)$。奇数 $a$ 上的 $c_q(a)$ 为周期序列，其均值在 $q=1,2$ 时分别为 $1,-1$，$q>2$ 时为零。确实，每个原始加法字符 $e(ua/q)$ 在奇数列上的等比公比 $e(2u/q)$ 仅在 $q\mid2$ 时为 1。故除以 $X\delta$ 后的极限分别为
$$
 \tfrac12\int_0^3e(vt)\,dt,\qquad
 -\tfrac12\int_0^3e(vt)\,dt,\qquad 0.
$$
$P/X$ 有相同极限。在 $q=1,2$ 时由奇数几何级数给 $O((1+|v|)^{-1})$，其余主弧上 $P\ll Q$。支配收敛得 (8)。

$\int|P|^4\ll X^3$，所以由 Cauchy 和 (8) 得 $\int|F^2-\delta^2P^2|^2=o(X^3\delta^4)$。$\delta^2P^2$ 在偶数 $M\le3X$ 处的系数为 $M\delta^2/2$。由 Parseval 再用均方控制平均绝对值，去序并修正至多一个对角项，得
$$
 \mathbb E_N\left|E_N(T)-\frac{kN\log^2T}{4L^2}\right|
    =o(kX\log^2T/L^2).\tag{10}
$$
这里先对每个 $h$ 计误差，再用三角不等式相加，平移端点所加的 $O(k^2\delta^2+k)$ 可以省去。将 (10) 分别用于 $T_\pm$，夹入 (2)、(7) 即为 (1)。

## 7　达到 $\log X$ 个相邻目标时的下界

先取 $k\sim cL$，只将两端都是 $[X/4,2X]$ 内素数的分拆入图。以 $E',d'_p$ 记边数及度。证明除 $o(X)$ 个起点外 $E'\gg kX/L^2$，并逐点证明 $\sum_p(d'_p)^2\ll_c X/L$。

记 $G(\theta)=\sum_{X/4\le p\le2X}e(p\theta)$，$P_0(\theta)=\sum_{X/4\le n\le2X,\ n\ \mathrm{odd}}e(n\theta)$，$U_k(\theta)=k^{-1}\sum_{h<k}e(-2h\theta)$。同第 6 节的主副弧估计给
$$
 \int|U_k|^2\big|G^2-(2P_0/L)^2\big|^2=o(X^3/L^4).
 \tag{11}
$$
具体地，主弧 $G$ 的 (9) 只保留 $a=1$ 并改积分区间为 $[X/4,2X]$，归一后仍有同一可积控制。在 $q>2$ 的每条固定主弧上，$U_k(u/q+v/X)\to0$，这次消去由平移提供。其余两弧 $G$ 与 $2P_0/L$ 的归一极限相同。副弧仍用 $|U_k|\le1$。$P_0^2$ 对 $M\in[X,2X+2k]$ 的偶数系数 $\gg X$。由 (11) 即得边数结论。

对每对不同 $h,h'$，同时筛 $p,N+2h-p,N+2h'-p$。其非退化模有三根。若记 $W=(N+2h)(N+2h')(h-h')$，根数下降的素数都整除 $2W$。除 2、3 单独处理，对于 $\lambda\ge5$，最多损失两根且
$$
 \frac{1-1/\lambda}{1-3/\lambda}
 \le\left(\frac{\lambda-1}{\lambda-2}\right)^2(1+O(1/\lambda^2)).
$$
因而每对所给的三素数解至多
$$
 \ll (X/L^3) S(N+2h)^2 S(N+2h')^2 S(h-h')^2.
$$
上界筛沿用第 3 节的证明，根数界从 2 换为 3，余项里的 $2^{\omega(d)}$ 换成 $3^{\omega(d)}$，$\mathbb E\log d\le3\log Z+O(1)$。对上述乘积用 Hölder 和 (3) 的 $s=6$ 版，平均为 $O(1)$，因 $k\asymp L\gg\ell^6$。其中差的部分可换成 $S(2(h-h'))=S(h-h')$。同一 $h$ 的一次项由二式筛及 (3) 控制。故
$$
 \sum_p(d'_p)^2\ll Xk/L^2+Xk^2/L^3\ll_c X/L.
$$
覆盖 $E'$ 条边所需的大素数个数由 Cauchy 至少为 $(E')^2/\sum_p(d'_p)^2\gg_c X/L$，每个付 $\log(X/4)$。较大的 $k$ 只取前 $\lfloor cL\rfloor$ 项。上界取 $\operatorname{lcm}(1,\dots,\lfloor4X\rfloor)$。定理证毕。


## 8　行列式检验和重放

对任意大偶数 $N$，令 $r=\lfloor N/4\rfloor$，$0\le i,j<r$，
$$
 A_{ij}=\frac D{2i+2j+1},\qquad
 B_{ij}=\frac D{N-2i-2j-1}.
$$
取第 2 节的单目标 $D$。每个格子至少有一张矩阵的值为整数。两张矩阵的行列式却都非零，并且
$$
 \frac{\log|\det A|}{r^2},\ \frac{\log|\det B|}{r^2}\ \longrightarrow -2\log2 .
$$
将 $B$ 的行列同时倒序，常数项变为 $c=N-4r+3\in\{3,5\}$，$A$ 则为 $c=1$。由 Cauchy 行列式公式，上述行列式的对数都是
$$
 r\log(D/2)+2\sum_{i<r}\log(i!)
   -\sum_{i<r}\left(\log\Gamma(i+r+c/2)-\log\Gamma(i+c/2)\right).
$$
斯特林公式代入后，首项 $o(r^2)$，其余除以 $r^2$ 后等于
$2\int_0^1t\log t\,dt-\int_0^1[(t+1)\log(t+1)-t\log t]\,dt+o(1)=-2\log2+o(1)$。
这是对逐格整性推出至少一个整行列式设想的全体大偶数反例。

* `python3 -B cover.py` 对 8 个真实偶数逐格检查覆盖和两种中央选择，另验强制所有素数行余数一端的公分母。$N=2^{21}$ 时底价 $145226.82$，全表对数 $370352.42$，双大素数边 $21814$ 条，中央要选 $2404$ 次，两个归一行列式对数约 $-0.67990$。$N=12346$ 时中央 $39$ 组而极小选集只有 $2^{38}$ 个，因为 $6173+6173$ 强制。这检验了去掉对角修正会出错。
* `python3 -B simultaneous.py` 从原分拆分枝，分母只沿着尚未覆盖的某一对向两端的最小公倍数增长。任何最优解都包含其中一枝，故去重并剪掉超过上界的节点不漏解。24 个小例给精确 $D$，当 $D\le20000$ 时又枚举所有较小奇整数。较大例以互不相交的边给额外下界，用首选度较高的一端给上界，均保留每个目标和阈值。$X=131072$，五个预定偶起点，$k=1,T=L$ 的 $\log D/N$ 平均夹在 $0.141745$ 与 $0.204003$。$k=12,T=3$ 夹在 $0.207607$ 与 $0.477162$。完全照抄 $T=L/k$ 并在 1 处截断，临界附近边数下界会是零，故保留固定 $T$ 的对照。
* 原始表为 cover.json 和 simultaneous.json。短尺度的有限偏差保留。这里每条边都来自真实地址，没有将不同偶数的同一素因子分开定价。
