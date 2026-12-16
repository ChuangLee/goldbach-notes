# 固定次数的随机删除后，完整余因子整数的转移

[B] 2026-12-16。状态为推过。对所有源短模合并后在余因子上做一次平方的思路来自主分路。以下是独立推导，重点给出非单位剩余类、全部主项和模型不是独立因子时的处理。

## 1　结论与输入

保留 HISTOGRAM.md 的 $N,L,H,w,\mu,\nu,\sigma_N$。本文把余因子记作 $v$，标记积记作 $a$。记 $t=N-av$。$\nu$ 指整数模型测度。只使用 SPARSE.md §1 的 (R)，短长盒不需要 Dirichlet GRH，Siegel–Walfisz 已足够。(R) 本身另有前件，详见 R-AUDIT.md。用原长长截断 $U=V=x^{1/5}$ 即可。

先固定一个源二倍档 $x\asymp N$ 和一组 $K$ 条微带，每带一枚的素数积构成 $\mathcal A$，达到 (R) 的固定精度。所有标记素数均不整除 $N$，且在
\[
  P_0=\exp((\log N)^{c_0})<p\le \exp((\log N)^{c_1}),\quad 0<c_0<c_1<1/2
\]
内。二倍片 $a\asymp Y$ 有 $Y=N^{o(1)}$。实际所用 $K$、$c_0,c_1$ 均在 $N$ 前固定。记 $\eta$ 为乘积 $a$ 的固定光滑二倍分割。称 $\mathcal A$ 可用是指其**全部**长长盒、乘积二倍片及 Mellin 高度内的相位达到 (R) 预算。

对每个固定 $B>0$，先取充分大的 (R) 精度，以下对 $|G(v)|\le1$ 同时成立
\[
 \sum_{a\in\mathcal A}\sum_{v\ge1}
  \eta(a/Y)w(1-av/N) G(v)
  \left(1_{N-av\ {\rm prime}}\log (N-av)-\sigma_N(av)\right)
       \ll_B N L^{-B}. \tag{F}
\]
式中仅在 $0<av<N$ 上求和，$w$ 在源比例档内紧支撑。固定 $(\mathcal A,Y)$ 时，(F) 等价于先对 $a$ 求和再对 $v$ 求绝对值。可以先对全部容许的带元组、$Y$ 和模式取精度余量，故 $G$ 可逐组另选。调和主项 $S(Nv)$ 没有暗含 $v$ 与小模数互素的假定。

用 SPARSE.md §2–3 的可用模式，按每个入选带均匀删去一个因子，输出 $v=n/a$、被删带号与命中模式。把 (F) 求和即得任意这一观测的 $O_B(NL^{-B})$ 总变差范数比较，在不可用模式及网格大平方处先取零。因为各分母由 $v$ 在入选带内的计数加 1 恢复。也可以对每个**单独的可用元组**先记录全部 $v$ 而不要求它没有其他网格因子，(F) 本来没有这种要求。

结合 HISTOGRAM.md §3 的坏模式代价，(1) 对整个余因子 $v$ 和删除带号成立，在不可用样本输出一个空记号。也可对不可用样本任意额外采样，付同样的坏模式代价。于是 $\Omega=k+1,\ k\to\infty,\ k\le V_N$ 的条件层及 $r^{\Omega}$、$r\log\log N\to\infty$ 的倾斜层，在随机擦去固定数目的小素因子后，余下的真整数和所有可计算标签的联合分布转移到 $\sigma_N$ 模型。这里包含了所有大素因子的**真值**，无需将单个大素数编码。模式选择跨多条允许带时，删去枚数是有限个常数之一；在 (I) 单条带内可取同一个 $K$。

## 2　一个保留非单位类的 CRT 恒等式

设 $d\ge1$，令
\[
 k_d=(d,N),\quad f_d(v)=\frac{1_{(v,d)=k_d}}{\varphi(d/k_d)}.
\]
取 $U_d$ 在 $(\mathbb Z/d\mathbb Z)^\times$ 上均匀，独立于一切。则
\[
 f_d(v)=\Pr(v\equiv NU_d^{-1}\pmod d).
\]
因为 $N/k_d$ 与 $d/k_d$ 互素，单位约化映射满射，乘上 $k_d$ 恰好给所有 gcd 为 $k_d$ 的剩余类。允许 $k_d=d$。$\varphi(1)=1$。

对 $(a,N)=1$ 置
\[
 Z_{a,d}(v)=1_{av\equiv N\bmod d}-
                 1_{(a,d)=1}f_d(v).
\]
若 $(a,d)>1$，两项均为零。对 $d,e$ 令 $g=(d,e),\ h=g/(g,N)$。对任何两个标记积 $a,b$ 和任意整数区间 $\mathcal J$，有
\[
 \sum_{v\in\mathcal J}Z_{a,d}(v)Z_{b,e}(v)
 =1_{(a,d)=(b,e)=1}\left\{
     |\mathcal J|\frac{g}{de}
     \left(1_{a\equiv b\bmod h}-\frac1{\varphi(h)}\right)+O(4)\right\}.
 \tag{CRT}
\]
解释 $O(4)$ 为绝对值至多 4。固定两条单位乘子时 CRT 要求
$Na^{-1}\equiv Nb^{-1}\bmod g$，即 $a\equiv b\bmod h$。若相容则有模 $[d,e]$ 的一个剩余类，计数误差至多 1。把一边或两边换成上述**独立**随机单位，三次相容概率都是 $1/\varphi(h)$。按 $+,-,-,+$ 相加。这个证明即使 $d=e$ 仍把两份随机单位独立重抽。$h=1$ 时协方差主项为零，绝不能直接将 $g$ 当成 $h$。

## 3　任意余因子权与全部短模数

令 $X=N/Y$，$D\le N^{2/5+o(1)}$。假设 $|c_d|\le L^{C}$、$d\le D$，系数可依赖于 $N$，与 $a,v$ 无关。$\xi_a=\eta(a/Y)(a/Y)^{i\tau}$，$|\tau|\le L^{C'}$；也允许有限个固定光滑因子。下式对任何固定 $A>0$ 成立
\[
 \sum_{v\le C''X}
 \left|\sum_{a\in\mathcal A}\xi_a
             \sum_{d\le D}c_d Z_{a,d}(v)\right|^2
   \ll X Y^2 L^{-A}. \tag{S}
\]
展开平方，按 (CRT) 计算。总地板误差 $\ll Y^2D^2 L^{2C}$，因为 $a$ 在二倍片上的表示唯一。$D^2/X\le N^{-1/5+o(1)}$。主项中的模数总质量
\[
 \sum_{d,e\le D}\frac{(d,e)}{de}
    \le\sum_{g\le D}\frac1g(1+\log(D/g))^2\ll L^3.
\]
所以只需逐个 $d,e$ 证明带权括号对 $a,b$ 求和为 $O(Y^2L^{-A'})$，$A'$ 任大。

当 $h>L^J$，丢掉所有非负支撑限制后，整数对计数至多 $O(Y(Y/h+1))$，第二项至多 $O(Y^2/\varphi(h))$。取 $J$ 充分大，利用 $h/\varphi(h)\ll1+\log\log(3h)$ 和 $Y\gg P_0/4$ 即可。这一步包括 $h>Y$ 的对角。

当 $h\le L^J$，每个标记素数都大于 $h$。删掉 $(a,d)=1$、$(b,e)=1$ 的限制只增加
$O(Y^2 L/P_0)$ 的绝对误差，因为每个被删素因子 $r\mid d$ 或 $r\mid e$ 都 $>P_0$，且二倍片中有 $O(Y/r)$ 个正倍数。随后一条标记带已足够给
\[
 \max_{u\in(\mathbb Z/h\mathbb Z)^\times}
 \left|\sum_{\substack{a\in\mathcal A\\ a\equiv u\bmod h}}\xi_a
        -\frac1{\varphi(h)}\sum_{a\in\mathcal A}\xi_a\right|
 \ll_{A',J,C'}Y L^{-A'}. \tag{SW}
\]
固定其他 $K-1$ 枚的积 $c$，在剩下的一条带上变量 $p\asymp Y/c$，取原带与支撑的交集。$h\le L^J\le(\log(Y/c))^{2J/c_0}$。Siegel–Walfisz 可付任意固定 $L$ 幂，部分求和代价 $O(1+|\tau|)$。删除 $p\mid N$ 的代价对每个 $c$ 至多 $O(L)$，且 $Y/c\gg P_0$。最后 $\sum_c1/c\ll_K1$。把 (SW) 对 $b$ 求和即得小 $h$ 的括号估计。这里 $K$ 固定后可以任意加大 SW 的精度，无须反过来提高 (R) 的精度。

由 (S) 再用一次 Cauchy，对 $|G(v)|\le1$ 的配对有
\[
 \sum_{v\le C''X}G(v)\sum_a\xi_a\sum_{d\le D} c_d Z_{a,d}(v)
        \ll_A NL^{-A}. \tag{7}
\]
这一步允许把 $v^{i\tau}$ 或任意等模相位并入 $G$。


## 4　从 (7) 回到两类 Vaughan 短长项

先按 SPARSE.md §3.1 用 $\Lambda(t)$ 代素数，误差仍是 $N^{1/2+o(1)}$，同一 $n=N-t$ 至多 $\tau(n)$ 个标记积。长长盒现在尤其简单，$G(v)$ 直接是 (R) 的公共余因子权，不需要 $v$ 含大素因子。源窗光滑，分离 $w(ds/N)$ 只在两长变量上乘**相同的相位**。固定 $a\asymp Y$ 的长长盒 Cauchy 给
$O(\sqrt{N/Y}\sqrt{XY L^{-D_R}})$，此处 $X$ 在根号第二项内依照 (R) 的记号，指两条长变量长度的乘积 $\asymp N$，与 §3 的 $N/Y$ 不同。组合后为 $O(NL^{-D_R/2})$。源盒数、标记二倍片、模式数和 Mellin 范数只付固定对数幂。下文恢复 $X=N/Y$。

短长项里 $Q$ 是 $Z$-粗的外因子，$Q\le x^{2/5}$。内层筛 $R_Z(t)$ 的截断与 SPARSE.md §3.2 相同，在
$R=\lceil C_1\log L\rceil$ 个不同素因子处截止，保留 $\ell\mid\prod_{p\le Z} p$。截断损失按 $\tau(N-t)$ 和 $\tau(t)$ 的固定矩代付。令 $d=Q\ell$，则
$D\le x^{2/5}Z^{R}=N^{2/5+o(1)}$。$Q,\ell$ 从 $d$ 唯一恢复，$c_d$ 的模至多固定对数幂。同一个 $Q$ 在第二类短长项中的系数绝对和至多 $\log Q$。第一类的 $\log(t/Q)$ 分成 $\log(t/N)$ 和 $\log(N/Q)$ 两项，前者并入光滑窗，后者并入 $c_d$。对 $w(1-av/N)$ 和另乘 $\log(t/N)$ 的两个光滑窗按 $av/N$ 作 Mellin 反演。每个相位恰分为 $(a/Y)^{i\tau}$ 与 $(v/X)^{i\tau}$，光滑尾和绝对矩使固定幂 $|\tau|\le L^{C'}$ 足够。由 (7) 可在逐个总和内实现
\[
          1_{d\mid N-av}\longmapsto 1_{(a,d)=1} f_d(v).
\]
这一步未更改 $G(v)$。注意它不允许 $c_d$ 另依赖 $v$。

## 5　主项逐类复原

对任意 $d$，
\[
 \sum_{v\le C''X} f_d(v)=C''X/d+O(1),
\]
因为它是概率混合的单个剩余类。故可把上式的 $1_{(a,d)=1}$ 去掉，总代价
\[
  \ll L^{O(1)}
  \sum_a \sum_{r\mid a}\sum_{\substack{d\le D\\r\mid d}}
       (X/d+1)
  \ll L^{O(1)}(N+YD)/P_0.
\]
式中 $r$ 是素数。同法 $Q$ 与 $N$ 有公因子的总成本为 $O(L^{O(1)}(N+YD)/Z)$。因 $(Q,\ell)=1$ 有 $f_{Q\ell}(v)=f_Q(v) f_\ell(v)$。对 $(Q,N)=1$，
\[
 f_Q(v)=\frac{1_{(v,Q)=1}}{\varphi(Q)} .
\]
可将它换成 $1/Q$。系数变化为 $O(L/Z)$ 的相对量，非单位项按下式计费
\[
 \sum_{\substack{v\le C''X\\r\mid v}} f_\ell(v)\ll X/(r\ell)+1
 \quad (r\mid Q).
\]
这是因为 $r>Z$ 与 $\ell$ 互素。用 $\sum_{Q\le x^{2/5},\, r\mid Q}1/\varphi(Q)\ll L^{O(1)}/r$，
$\sum_\ell 1/\ell\ll L^{O(1)}$ 及保留的 $\ell$ 个数 $N^{o(1)}$，总成本
\[
  \ll N L^{O(1)}\sum_{r>Z}r^{-2}+N^{o(1)}.
\]
恢复被去掉的 $Q$ 条件也同样便宜。

$\ell$ 侧的函数 $f_\ell(v)$ 在平方自由模上关于 $\ell$ 乘性且每个 $f_p(v)\in[0,1]$。故 Bonferroni 给逐点误差
\[
 \left|
 \sum_{\substack{\ell\mid\prod_{p\le Z}p\\\omega(\ell)\le R}}
  \mu(\ell)f_\ell(v)
     -\prod_{p\le Z}(1-f_p(v))\right|
 \le
 \sum_{\substack{\ell\mid\prod_{p\le Z}p\\\omega(\ell)=R+1}}f_\ell(v).
\]
只在第一遗漏层平均。该层模数个数 $N^{o(1)}$，其倒数和由
$e^{-R}\prod_{p\le Z}(1+e/p)$ 控制。$C_1$ 足够大便吸收任意对数幂。直接对无限制的 $\ell$ 求地板项会失去这个预算。

剩余粗 $Q$ 主和按 SPARSE.md §3.3，逐 $t\asymp N$ 给 $\mathcal P_Z^{-1}+O_J(L^{-J})$，其中 $\mathcal P_Z=\prod_{p\le Z}(1-1/p)$。主局部因子
\[
 \frac{1-f_p(v)}{1-1/p}
 =
 \begin{cases}
 0,&p\mid N,\ p\mid v,\\
 p/(p-1),&p\text{ 只整除 }N,v\text{ 中的一个},\\
 1-1/(p-1)^2,&p\nmid Nv .
 \end{cases}\tag{8}
\]
$2\mid N$，故没有 $p=2$ 引起的第三行问题。若 $(v,N)$ 有大于 $Z$ 的素因子，其总贡献 $\ll NL^{O(1)}/Z+N^{o(1)}$。否则延长局部乘积至无穷即给 $\sigma_N(v)$，尾差 $\ll L^{O(1)}/Z$。由于 $(a,N)=1$，$\sigma_N(av)$ 与 $\sigma_N(v)$ 同时为零或比值为 $1+O_K(P_0^{-1})$。这证明了 (F)。

## 6　可组合的精度和决定性的缺口

固定允许的带及源窗后，任意多组标签可在 $G(v)$ 中**联合读取**，即使它们自适应或互相依赖。$G$ 只要求模长有界。甚至可以令 $G$ 等于某个外部整数是否为素数。完整的 $v$ 本身已包含所有这些信息。请保留以下区别。

* (F) 的 $L^1$ 误差对全部 $v$ 聚合，给偏差大者的个数上界。取单点 $v$ 虽合法，通常主项会小于 $NL^{-B}$。
* $a$ 只保留所属带和给定光滑二倍权。将 $G(v)$ 换成任意 $G(a,v)$ 会破坏 (R) 和 (SW) 这两处的共同权。
* 当 $N-p$ 本身为素数时，没有一个网格可用。原始观测的误差不会自动延续到这个空模式。恰所需的额外标量见 COEFFICIENT.md。
