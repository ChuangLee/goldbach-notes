# 删掉哪些剩余类，决定余数整数能否传递、能否读出奇偶

[B] X93。状态 [推过，条件]。本文真实素数表的正向转移用 [X60/ASSIGNMENTS 式 (A)](../X60/ASSIGNMENTS.md) 的比较核前件。单独使用未赋权 (F) 未推得指定剩余类版本。整数模型、真表粗筛的总质量、模 3 逐行恢复、§§10–11 的构造与成功率保证均无此条件。§12 给出与 X98 同时相容的局部对照。参照 [ENDPOINT §§10–12](ENDPOINT.md)，这次直接在粗补数上等权读取，没有短核权，也没有额外乘子。

## 1　有三个不同的全变差距离

固定奇素数 q，$g=q-1$，$G=(\mathbb Z/q)^\times$。N 沿 $q\nmid N$ 的偶数趋于无穷。取
$$
 L=\log N,\quad 1/10<a<b<1/5,\quad W_1=L^a,\quad W_2=L^b,\quad z=e^{W_1}.
$$
$w\ge 0$ 固定光滑非零，紧支撑在 $(0,1)$。指定非空剩余类集 $E\subset G$。对整数 $m$，把它在
$$
     \mathcal D=\{r\text{ 素数}:e^{W_1}<r\le e^{W_2},\quad r\bmod q\in E\}
$$
内的全部素因子按重数相乘，得到 B，写 $n=m/B$。因此 n 是删带后保留下的整个整数。取 $d\ge2$ 固定，记 $u=B\bmod q,\ j=\Omega(B)\bmod d$。

在 $P^-(m)>z$ 的整数上，各自归一化以下两张表
$$
 \begin{split}
 P(m)&=w(1-m/N)\,\log(N-m)\,1_{N-m\ {\rm prime}},\\
 Q(m)&=w(1-m/N)\,\sigma_N(m),\qquad
 \sigma_N(m)=\mathfrak S(N)1_{(m,N)=1}
                      \prod_{r\mid m,\ r>2}(1+1/(r-2)).
 \end{split}
$$
$\mathfrak S(N)$ 取二元哥德巴赫奇异级数。归一化后分别记 $\mathbb P,\mathbb Q$，分布记 $\mathrm{Law}_P,\mathrm{Law}_Q$。下列结论对只取平方自由 m 同样成立。$\mathbb P$ 可去掉 $\log(N-m)$，$\mathbb Q$ 可去掉 $\sigma_N$，归一后的变化是 $o(1)$。$\mathsf U_S$ 表示有限集 S 上的均匀概率，$\mathsf U_d$ 指模 d 的均匀概率。

计算有限交换群中的三个子群
$$
 H=\langle(c,1):c\in E\rangle\ \le\ G\times\mathbb Z/d,
 \qquad U=\mathrm{pr}_1 H,\qquad V=\{v:(v,0)\in H\}.
$$
因此 $V\le U\le G$，取任意 $c_0\in E$，有
$V=\langle c_0^d,\ c c_0^{-1}:c\in E\rangle$，$U=\langle E\rangle$。定义局部因子
$$
       D_q(nu)=\frac g{g-1}1_{nu\not\equiv N\bmod q}.
$$

**联合分布。** 在 $\mathbb Q$ 下，$(n,u,j)$ 与 $\mathrm{Law}_Q(n)\otimes\mathsf U_H$ 的全变差趋零，且 $n\bmod q$ 趋于 $\mathsf U_G$。在 $\mathbb P$ 下，$(n,u,j)$ 的分布与下式在绝对值求和后相差 $o(1)$
$$
         D_q(nu)\,\mathrm{Law}_Q(n)\,\mathsf U_H(u,j).               \tag{1}
$$
这里右式质量为 $1+o(1)$。真实 $N-m$ 必须是大于 q 的真素数，因此删掉禁止剩余类这一操作在完整联合表上保留了下来。

**精确距离。** 全变差取一半一范数，则
$$
 \begin{aligned}
 \|\mathrm{Law}_P(n)-\mathrm{Law}_Q(n)\|_{\rm TV}
     &\to\frac{1-|U|/g}{g-1},\\
 \|\mathrm{Law}_P(n,j)-\mathrm{Law}_Q(n)\otimes\mathsf U_d\|_{\rm TV}
     &\to\frac{1-|V|/g}{g-1},\\
 \|\mathrm{Law}_P(n,j)-\mathrm{Law}_P(n)\otimes\mathsf U_d\|_{\rm TV}
     &\to\frac{1-|V|/|U|}{g-1}.
 \end{aligned}                                                     \tag{2}
$$
把 j 换成 $\Omega(m)\bmod d$ 后所有距离相同，因给定 n 只加上 $\Omega(n)$。三项分别测量余数整数能否转移、能否再联合一个均匀计数、真表内是否已经对给定余数整数等分计数。可直接判别
$$
     \text{第一项趋零}\iff U=G,\qquad
     \text{第二项趋零}\iff V=G,\qquad
     \text{第三项趋零}\iff V=U.
$$

例如 $q=3,d=2$，三种删除的调和宽度都趋于无穷。

|删去素数的剩余类 E|余数转移距离|联合转移距离|真表等分距离|
|---|---:|---:|---:|
|$\{-1\}$|0|1/2|1/2|
|$\{1\}$|1/2|1/2|0|
|$\{1,-1\}$|0|0|0|

第一行在真表上更有精确的单行恒等式。$m$ 与 $N-m$ 都是模 3 单位且和为 N，所以 $m\equiv-N\pmod3$。$B\equiv(-1)^{\Omega(B)}$，从而
$$
                   (-1)^{\Omega(B)}\equiv-N n^{-1}\pmod3.          \tag{3}
$$
这唯一决定 $(-1)^{\Omega(m)}$。第一行模型端的条件奇偶却渐近等分。单看 n 的所有读数都能转移，也无法预言加入奇偶后的结果。这组对照与 [X60/ASSIGNMENTS §1](../X60/ASSIGNMENTS.md) 的模 3 主项修正同源，(1)–(2) 在删除真实因子之后区分全部三项。

## 2　正矩和归一化

写 $M=\mathfrak S(N)N e^{-\gamma}(\int w)/W_1$。以下固定数量的带可在每个源二倍段分别选择，带的形式为
$\exp(\ell^s)<r\le\exp(2\ell^s)$，$\ell=\log(\kappa N)$，$a<s<b$，各 s 不同。只留 $r\bmod q\in E$ 且 $r\nmid N$ 的素数。$X_i$ 是 m 在第 i 带的不同素因子数。两张表的总质量均为 $(1+o(1))M$，对任一固定多重指标
$$
   \mathbb E_R\prod_i(X_i)_{\alpha_i}
          =\beta^{\sum_i\alpha_i}+o(1),\qquad
   \beta=\frac{|E|}g\log2,\qquad R=P,Q .                          \tag{4}
$$
下降阶乘按 $X_i(X_i-1)\cdots$ 取。这里以及下文，分段论证时 M 使用当前非负窗的积分。

先看实表。展开带内标记得到互异素数乘积 A。对 $p=N-m$ 的粗筛 $P^-(m)>z$，把 $r\le z,\ r\nmid N$ 的容斥截在相邻奇偶阶 $C\log L+O(1)$。整除 N 的素数不能再整除 m，因为源素数在内窗大于所有这些小素数。截断中的模数 $A\ell'$ 不超过 $\exp(O_{C,\alpha}(W_1\log L+W_2))=N^{o(1)}$，标记部分由大于 z 的素因子唯一确定，有序次数有固定上界。Bombieri–Vinogradov 定理对每一项的进程累计给任意对数精度。两截断之间的主项差由
$$
 \frac{(\sum_{r\le z,\ r\nmid N}1/(r-1))^k}{k!},
                \qquad k=C\log L+O(1)
$$
控制，C 取大即任意省 L 幂。主项因子
$$
  \prod_{r\le z,\ r\nmid N}\left(1-\frac1{r-1}\right)
      =(1+o(1))\mathfrak S(N)\prod_{r\le z}(1-1/r)
      =(1+o(1))\mathfrak S(N)e^{-\gamma}/W_1.
$$
第一步的尾差用 $\sum_{r\mid N,\ r>z}1/r\ll L/z$。每枚标记的倒 $\varphi$ 和由固定进程的素数定理给出 $\beta+o(1)$，同带重合比例趋零。由此得到 (4)。

在模型中粗条件下 $h_0(m)=1+O(L/z)$，且 $(m,N)>1$ 的行数 $O(NL/z)$，所以可改用 $\mathfrak S(N)w(1-m/N)$。权中另乘固定次带计数最多损固定对数幂。相同的截断中换成整数计数，主项用 $1/r$，地板误差总额为 $N^{o(1)}$。这是模型的 (4)。平方因子例外行数 $O(N/z)$，所有固定次带计数、$\log(N-m)$、$\sigma_N$ 均仅付固定 L 幂，故可以自由增删平方自由限制。

## 3　从给标记赋值到仅保留 q 的局部修正

本节只在真实源端用额外反射前件。按 [ASSIGNMENTS (A)](../X60/ASSIGNMENTS.md) 选足够固定的精度，再选 K 条固定指数带。每带一枚素数，积记 A，按 $A\asymp Y$ 二倍分割。将每一枚素数限定到预先指定的 $c_i\in E$，$u_*=\prod c_i\pmod q$。这正是 (A) 的乘性标记权 $\xi(A)$。对任意 $|F(v)|\le1$，要求它支持于 $(v,N)=1,\ P^-(v)>z$，有
$$
 \sum_{A,v}\eta(A/Y)w(1-Av/N)\xi(A) F(v)
      [\Lambda_{\rm pr}(N-Av)-\sigma_N(Av)D_q(u_*v)]
                \ll_J N L^{-J}.                                   \tag{5}
$$
这里 J 在选 K 前预定，$\Lambda_{\rm pr}$ 为真素数对数权。各带皆位于 $\mathcal D$。若干预选带元组分别用 (5) 即可。

证明 (5)。先由 (A) 换成 $\mathcal L_Z(N-Av)=1_{P^-(N-Av)>Z}/\prod_{r\le Z}(1-1/r)$，$Z=\exp(\ell^{.24})$。抽出原有的 $1_{u_*v\not\equiv N\bmod q}$ 放在 $F(v)$ 中。对其余 $r\le Z,\ r\ne q$ 的筛积，按 [FULL-QUOTIENT §§2–5](../X60/FULL-QUOTIENT.md) 在 $C\log L$ 阶截断。第一遗漏层用 $\sum_{A,\ell'}(N/(A\ell')+1)$ 估计，因 A 与 N 互素，若 $(A,\ell')>1$ 原项为零。模数不超过 $Z^{O(\log L)}=N^{o(1)}$，倒数和尾和 §2 一样可以任意省 L 幂。

对截断内模数 $\ell'$，在整个配对中替换
$$
  1_{Av\equiv N\bmod\ell'}
     \ \longmapsto\ 1_{(A,\ell')=1} f_{\ell'}(v),\qquad
  f_t(v)=\Pr_{b\in(\mathbb Z/t)^\times}(v\equiv N b^{-1}\bmod t).
$$
这里采用 FULL-QUOTIENT (CRT)、(S) 的平方估计，逐点并无此等式。需要核对的唯一变化是 $\xi(A)$。两份模数的公因子去掉与 N 的公因子后记 $h$，仍有 $(h,q)=1$。大 $h>L^{J'}$ 用整数对上界，$|\xi|\le1$。小 $h\le L^{J'}$ 时对一枚标记同时固定它模 q 和模 h 的剩余类。中国剩余定理给模 $qh$ 的一个单位类，Siegel–Walfisz 对复合模仍给 FULL-QUOTIENT (SW)，主项在模 h 的单位类上均匀。因 $\log r\gg L^a$，该估计可付任意固定 L 负幂。去掉 $1_{(A,\ell')=1}$ 只损 $O(NL^{O(1)}/z)$，用 $\sum_{v\le X} f_{\ell'}(v)=X/\ell'+O(1)$ 和 $r\mid A\Rightarrow r>z$。恢复剩余筛积同样用第一遗漏层。

由 $f_t$ 对平方自由 t 的乘性，剩下的局部积为
$$
    \frac{1_{u_*v\not\equiv N\bmod q}}{1-1/q}
      \prod_{r\le Z,r\ne q}\frac{1-f_r(v)}{1-1/r}.
$$
$(v,N)=1$ 时延到无穷，只损 $O(L/Z)$ 相对误差。$q\nmid Nv$，故补全 q 处通常的局部因子再乘上
$1_{u_*v\not\equiv N\bmod q}/(1-1/(q-1))=D_q(u_*v)$。
全部通常局部因子之积是 $\sigma_N(v)$，且 $\sigma_N(Av)/\sigma_N(v)=1+O_K(1/z)$。这证明 (5)。

## 4　去标记时同时保留乘积剩余类与计数

任取固定正整数 T，选择 T 组，每组 K 条带，所有带的指数两两不同且在 $(a,b)$ 内。定义
$$
          Z_0=\frac1{T\beta^K}\sum_{i=1}^T\prod_{l=1}^K X_{i,l}.
$$
由 (4)，在两表中 $\mathbb E_R|Z_0-1|^2=T^{-1}((1+1/\beta)^K-1)+o(1)$。对任意 $|F_0|\le1$ 的检验 $F_0(n,u,j)$，插入一个组的 K 个标记，写 $m=Av$。于是
$$
       n(m)=n(v),\qquad u(m)=u_*u(v),\qquad j(m)=K+j(v)\pmod d .
$$
这三个等式按重数精确成立。逐一枚举 $c_1,\ldots,c_K\in E$，把
$F_0(n(v),u_*u(v),K+j(v))1_{P^-(v)>z,(v,N)=1}$ 放入 (5)。源素数若与 N 有公因子，必须是 N 的一个大素因子，这种例外行至多 $O(L)$，总代价忽略。求和只多固定个组、固定 $|E|^K$ 以及 $O_K(L)$ 个乘积二倍段。选择 J 够大后，得到
$$
   \mathbb E_P[Z_0 F_0(n,u,j)]
           =\mathbb E_Q[Z_0 D_q(nu)F_0(n,u,j)]+o_T(1)
$$
对检验一致。由 $0\le D_q\le2$，去掉 $Z_0$ 的误差上极限至多 $3T^{-1/2}\sqrt{(1+1/\beta)^K-1}$。令 T 趋无穷，得到
$$
    \sup_{|F_0|\le1}\left|\mathbb E_P F_0(n,u,j)
          -\mathbb E_Q D_q(nu)F_0(n,u,j)\right|=o(1).              \tag{6}
$$
这里 K 固定在 T 之前。(A) 需要在任意有限多个预定指数元组上取同一固定精度和相应的 K，沿用它的 (I) 型量词。

## 5　模型中的边际与条件混合

将 $\mathbb Q$ 换成粗整数光滑权，按 §2 全变差误差 $o(1)$。先证 n 模 q 均匀。对于 $r\in\mathcal D$，写 $m=rv$，对 v 重复 §2 的粗整数筛，得 $\Pr_Q(r\mid m)\ll1/r$，对 $r\le e^{W_2}$ 一致。先丢掉非平方自由，估计
$\mathbb E_Q\sum_{r\in\mathcal D,\ r\mid m}\log r\ll W_2$。所以对于任意 $b<b'<1$，可舍去 $\log B>L^{b'}$，质量为 $o(1)$。对余下每个 B，n 中不许出现 $r\le z$ 或 $r\in\mathcal D$ 的素因子。筛掉 q 以外的这些素数，同时指定 $n\equiv c\pmod q$，$c\in G$。在 $N/B$ 的内窗上，用 §2 的截断和 CRT，各单位类都有相同主项
$$
     \frac{N\int w}{Bq}
         \prod_{r\ne q,\ r\le z\ \mathrm{或}\ r\in\mathcal D}
                    (1-1/r).
$$
乘积 $\gg1/W_2$。截断模数 $N^{o(1)}$，$N/B=N^{1-o(1)}$，故相对误差一致 $o(1)$。这里 n 可有平方因子，按重数分解 $m=Bn$ 对任意指定 B 精确成立。取所有这类 B 相加，得到 $n\bmod q$ 的边际结论。

接着证 $(u,j)$ 与整个 n 独立混合于 H。把所有 $\mathcal D$ 中 $r\le\exp(W_*)$ 的素数记为 $\mathcal D_-$，其中 $W_*=L^{(a+b)/2}$，它们在 m 中的乘积记为 A'。如 [ENDPOINT §12.2](ENDPOINT.md)，$A'$ 与剩余标签的联合分布相距 $o(1)$ 于独立模型
$$
      \pi_-\otimes
      \mathrm{Law}_Q\big(n,\,(B/A')\bmod q,\,
                              \Omega(B/A')\bmod d\big),              \tag{7}
$$
其中 $\pi_-$ 对各 $r\in\mathcal D_-$ 独立入选，概率 $1/(r+1)$。给出这里的替换细节以核对剩余类条件。

固定 T，取 $w_i=W_2/3^i$，$1\le i\le T$。对非负非零 $\alpha\in C_c^\infty(1,2)$，在各带中只选 $r\bmod q\in E$，并按 $\alpha(\log r/w_i)$ 给因子计数。总计数 R 除以 $T(|E|/g)\int\alpha(t)dt/t$ 后在模型中与 1 的二次平均距离为 $O_{q,\alpha}(T^{-1/2})+o(1)$，证明为 (4) 的模型版本，二次对角以 $\alpha^2$ 计。在插入 R 后，各 $r\bmod q$ 的值仍可保留。因 $\mathbb E_Q[R\log A']\ll_T W_*$，可舍去 $\log A'>D_*:=\sqrt{W_* W_2/3^T}$，重复素数也可舍去。混合矩只需同时要求一枚上段素数和一枚下段素数整除 m，按两个素数的乘积去掉后用 §2 的粗筛整数上界。

选中上段某个 r，写 $m=r A' v$。$P^-(v)>z$ 且 v 没有 $\mathcal D_-$ 中的素因子。标签 $n, (B/A')\bmod q,\Omega(B/A')\bmod d$ 只需知道 v 和 $r\bmod q$。可先限 $A'$ 平方自由，再放开 $(r,v)=1$ 的限制，因重复大素数的损失任意省 L 幂。对 $r\equiv c\pmod q$ 逐类使用 [ENDPOINT (26)](ENDPOINT.md) 的光滑素数和，得到
$$
    \sum_{r\equiv c\bmod q,\ r\ {\rm prime}}
             \alpha(\log r/w_i)w(1-rA'v/N)
      =\frac1{g A'}\int_1^\infty
                 \alpha(\log y/w_i)w(1-yv/N)\frac{dy}{\log y}
                        +\text{误差}.
$$
固定模 q 的素数定理给因子 $1/g$。$\log A'/w_i\to0$ 一致，所以按稍宽光滑上包和一阶带计数，绝对误差归一后仍为 $o_T(1)$。A' 的依赖只留下 $1/A'$ 与截断。归一后是 $\pi_-$ 条件于 $\log A'\le D_*$，而 $\mathbb E_{\pi_-}\log A'\ll W_*$。故可去掉截断，取边际再去掉 R，令 T 趋无穷得到 (7)。

任取 H 的非主角色 $\chi$，低段乘积在 H 中的 Fourier 系数为
$$
     \prod_{r\in\mathcal D_-}\left(1+
                    \frac{\chi(r\bmod q,1)-1}{r+1}\right).
$$
其模的对数等于
$$
    -\frac{\log(W_*/W_1)}g
          \sum_{c\in E}\big(1-\Re\chi(c,1)\big)+o(1).
$$
这里用固定模的 Mertens 估计，平方项绝对可忽略。由于 $(c,1)$ 生成 H，至少一个括号严格大于零。于是低段在 H 上趋于均匀。由 (7)，给定其余标签后再在 H 内平移，结论不变，故
$$
     \|\mathrm{Law}_Q(n,u,j)-\mathrm{Law}_Q(n)\otimes\mathsf U_H
                  \|_{\rm TV}=o(1).
$$
与 (6) 合并得到 (1)。

## 6　有限群算完三个误差

H 向第二坐标满射，给定 j 的第一坐标均匀于 $c_0^j V$。设 $r_n=Nn^{-1}\in G$。相对 $\mathrm{Law}_Q(n)\otimes\mathsf U_d$，(1) 在 $(n,j)$ 上的密度是
$$
    A(n,j)=\frac g{g-1}
       \left(1-\frac{1_{r_n\in c_0^j V}}{|V|}\right),
$$
边际密度是 $A_0(n)=\frac g{g-1}(1-1_{r_n\in U}/|U|)$。在模型 n 下 $r_n$ 渐近均匀于 G。以任意大小 s 的余类子集替换 $c_0^jV$，该密度同 1 的平均绝对差的一半是 $(1-s/g)/(g-1)$，给出 (2) 前两式。第三式计算 $|A-A_0|$，由于 $c_0^jV\subset U$，在 G 上平均绝对值再除二给 $(1-|V|/|U|)/(g-1)$。证毕。

**检验和边界。** 同目录执行 `python3 -B color_check.py`，逐个乘法闭包产生 H，按有限联合表枚举三项距离，精确分数逐例比较 (2)。正向估计只用固定 q、d 和固定指数带，未在此将 (A) 改成任意动带版本。只删整带时 $E=G$，$V=U=G$。当 $q\mid N$，粗 m 和 $N-m$ 在模 q 都自动是单位，(3) 无从推出，故 q 与 N 互素是第一行的必要前提。固定紧形状无小素因子，已超出这批读数的有效区域。相关外部前例及输入限制见同目录 endpoint_literature.jsonl。

## 7　整张计数表只需独立泊松再删除一个剩余类

[推过，条件同 (1)] 令 $K_c$ 为被删的模 q 余 c 的素因子个数，按重数计，$\mathbf K=(K_c)_{c\in E}$，$K_*=\sum K_c$。取
$$
     \lambda=\frac1g\log(W_2/W_1),\qquad
     \Lambda=|E|\lambda,\qquad
     \Pi=\bigotimes_{c\in E}\operatorname{Pois}(\lambda).
$$
对任意有界检验的全体误差也可直接在每个格子上取绝对值再相加。具体有一范数收敛
$$
 \begin{aligned}
   \mathrm{Law}_Q(n,\mathbf K)
       &=\mathrm{Law}_Q(n)\otimes\Pi+o_{\ell^1}(1),\\
   \mathrm{Law}_P(n,\mathbf K)
       &= D_q\left(n\prod_{c\in E}c^{K_c}\right)
                          \mathrm{Law}_Q(n)\otimes\Pi+o_{\ell^1}(1).
 \end{aligned}                                                     \tag{8}
$$
故可以先从模型抽余数整数 n，再抽各类独立泊松个数。若 $n\prod c^{K_c}\equiv N\bmod q$ 就从头重抽。保留率趋于 $(g-1)/g$，输出与真表的联合全变差趋零。这里 $K_*$ 是计数，§4 的 K 仍是证明时预选的标记个数。

(6) 中按每个标记剩余类元组分别转移，把 j 换成整张 $\mathbf K$。删去的每个标记在其已知的一格上加一，传给 (5) 的仍是 v 的任意有界函数，所以误差不按计数格数累加。模型端将 (7) 中的 $W_*$ 改为 $W_2\exp(-\Lambda^{1/4})$，上段 T 条带仍存在。上段标签改为每一类的精确个数，保留高带 r 的剩余类便足够，那里的证明全部照用。各类低段在 $\pi_-$ 中独立，按 [ENDPOINT §12.3](ENDPOINT.md) 逐素数耦合，于每一类得到均值 $\lambda-\Lambda^{1/4}/g+o(1)$ 的泊松。上段的总计数期望 $O_q(1+\Lambda^{1/4})$，由 §5 的 $\Pr_Q(r\mid m)\ll1/r$。逐坐标使用泊松的平移界，均值补足和上段平移的总全变差误差 $O_q((1+\Lambda^{1/4})/\sqrt\lambda)=o(1)$。这证明 (8)。

定义
$$
    W=\langle c c_0^{-1}:c\in E\rangle,\qquad
    u_0=|U|,\quad w_0=|W|,\quad r_0=u_0/w_0,\quad A_0=g/(g-1).
$$
给定 $K_*=k$，独立泊松表中各剩余类可以看成独立从 E 均匀抽 k 次后的计数。因 $1\in E c_0^{-1}$ 且此集生成 W，它在 W 上的非主角色平均模严格小于一。故在 $k\to\infty$ 时，乘积渐近均匀于 $c_0^k W$。泊松小 k 的质量趋零，(8) 给出
$$
 \mathrm{Law}_P(n,K_*=k)
   = A_0\left(1-\frac{1_{N n^{-1}\in c_0^k W}}{w_0}\right)
       \mathrm{Law}_Q(n)\operatorname{Pois}(\Lambda)\{k\}
           +o_{\ell^1}(1).                                        \tag{9}
$$
$Q$ 下的全变差乘积结论直接见 (8)。$\mathbb P$ 下若不保留 n，$K_*$ 的边际仍为泊松到全变差 $o(1)$，因 $N n^{-1}$ 在 $\mathbb Q$ 下渐近均匀于 G。$q=3,E=\{-1\}$ 时 (9) 表示仅留下 (3) 指定的那一半奇偶，乘二后给出整条条件泊松列。式中 $o_{\ell^1}(1)$ 是按 n 与 k 的共同格子求和，因而对真实边际的绝大多数条件格子给出预测。

## 8　变模还要过一个有限群条件

允许 $d=d_N\ge2$，令 $h=\gcd(d,r_0)$，$e_0=r_0/h$。则 $V=\langle W,c_0^d\rangle$，$|V|=e_0w_0=u_0/h$。有
$$
 \begin{aligned}
 &\|\mathrm{Law}_P(n,K_*\bmod d)
        -\mathrm{Law}_Q(n)\otimes\mathsf U_d\|_{\rm TV}\to0
       &&\Longleftrightarrow\quad
          d=o(\sqrt\Lambda),\quad U=G,\quad h=1\text{ 最终成立},\\
 &\|\mathrm{Law}_P(n,K_*\bmod d)
        -\mathrm{Law}_P(n)\otimes\mathsf U_d\|_{\rm TV}\to0
       &&\Longleftrightarrow\quad
          d=o(\sqrt\Lambda),\quad h=1\text{ 最终成立}.
 \end{aligned}                                                     \tag{10}
$$
必要的尺度条件从 $K_*$ 的泊松边际和 [ENDPOINT (30)](ENDPOINT.md) 即得。若 $d=o(\sqrt\Lambda)$，则 $D=\mathrm{lcm}(d,r_0)=d e_0$ 也是该尺度，泊松模 D 与均匀的全变差趋零。再乘 (9) 的有界权，对 $K_*\bmod d$ 投影，(2) 所有公式都仍成立，右侧以当前 $V$ 计算，误差 $o(1)$。有限子群的大小只有有限种可能，故得到 (10)。特别在 $q=3,E=\{-1\}$ 时，即使所有固定偶模都泄露奇偶，所有 $d=o(\sqrt\Lambda)$ 的奇模仍可以同余数整数联合等分。

若 $d/\sqrt\Lambda\to t\in(0,\infty)$，沿 $h$ 固定的子列，令
$$
 \Theta_t(x)=\sum_{k\in\mathbb Z}\exp(-2\pi^2 k^2/t^2)e^{2\pi i k x},
 \quad f(x)=\Theta_t(x),\quad
 F_j(x)=\frac1{e_0}\Theta_{e_0t}((x+j)/e_0),\quad 0\le j<e_0 .
$$
有 $\sum_j F_j=f$。取 $(b_0,b_1)=(1,1)$ 或 $(A_0,A_0(1-1/u_0))$，分别对应 (10) 的上、下两行。两个全变差极限同由下式给出
$$
  \frac1{2g}\int_0^1\left[
       (g-u_0)|A_0 f-b_0|
      +(u_0-e_0 w_0)|A_0 f-b_1|
      +w_0\sum_{j<e_0}\left|A_0(f-F_j/w_0)-b_1\right|
                               \right]dx.                          \tag{11}
$$
实际验证时，对目标剩余 $i\bmod d$，可选提升 $i+jd\bmod D$。泊松模 D 的 Fourier 反演同 ENDPOINT (30) 给 $d\Pr(K_*\equiv i+jd\bmod D)=F_j((i-\Lambda)/d)+o(1)$，这里先取 (9) 的独立泊松列，误差对格子一致。这些提升在 $U/W$ 中给 $e_0$ 个不同元素。$N n^{-1}$ 属于某个提升的陪集时，从总量 $A_0 f$ 中减掉 $A_0 F_j/w_0$，每种提升涉及 $w_0$ 个单位类。其余单位类又分 U 内外两组。由 §5 的均匀边际对 n 求和，再对 i 求和即得 (11)。被积函数在 x 增加一时只会循环置换 $F_j$，所以 Riemann 和不受中心位移影响。若 $d/\sqrt\Lambda\to\infty$，两个距离都因计数边际集中在 $o(d)$ 个类上而趋于一。

**固定形状的限制。** 上述变模定价可读整张真实计数表。若再要求 $P^-(m)>N^\eta$，对每个固定 $\eta>0$，大 N 后所有删带计数都等于零。粗表中这个事件的概率趋零，因 $\mathbb Q$ 下可由 (8) 直接上界，$\mathbb P$ 下由 (9) 的有界密度也可上界。所以无论 (8) 里保留的标签多细，现有绝对全变差误差都不控制这个事件上的相对比较。

## 9　平方自由模上，哪一位可以无误恢复

[推过] 将 q 换成任意固定奇平方自由 $M_0>1$，要求 $(M_0,N)=1$。本节重置
$$
 G=(\mathbb Z/M_0)^\times=\prod_{p\mid M_0}G_p,\quad
 g=|G|,\qquad
 T=\{x\in G:x\not\equiv N\pmod p\ (p\mid M_0)\},\quad
 D(x)=\frac g{|T|}1_T(x).
$$
继续按非空 $E\subset G$ 删去相应剩余类的带内素数，$H,U,V$ 如 §1。在 §§1–5 和 §7 的 (1)、(8) 中分别把 $D_q$ 换成 D，$g$ 换成 $\varphi(M_0)$，证明不变。逐项说明所需变化。§2 的固定进程模数是 $M_0$。§3 在 $\mathcal L_Z$ 中先抽出 $p\mid M_0$ 的全部局部因子，再对 $(h,M_0)=1$ 用模 $h M_0$ 的 Siegel–Walfisz。补回来的修正正好是
$\prod_{p\mid M_0}1_{x\not\equiv N\bmod p}/(1-1/(p-1))=D(x)$。
§4 以有限常数 $g/|T|$ 代替 2。§5 对 $n\bmod M_0$ 指定任一单位类，筛条件去掉 $p\mid M_0$。平滑高带的素数定理同样按模 $M_0$ 的指定类处理。这给出下述有限实验。

1. 独立均匀选 $x\in T$ 和 $(u,j)\in H$。
2. 观察 $r=xu^{-1}\in G$，目标为 j。

在真表以 $n\bmod M_0$ 作观察时，联合分布到上述实验的全变差趋零。即使观察整个 n，预测 j 的最优成功率仍收敛到同一实验的最优成功率。事实上 (1) 在给定整个 n 时，$(u,j)$ 的条件权只依赖 $n\bmod M_0$。条件在零质量类上的任意选择不影响平均成功率。若目标是 $\Omega(m)\bmod d$，对预测值加 $\Omega(n)$ 即可。

**无误恢复定理。** 对任意固定 $M_0,E,d\ge2$，由完整 n 预测 $\Omega(m)\bmod d$ 的最优错误率趋零，当且仅当
$$
                d=2,\qquad 3\mid M_0,\qquad
                c\equiv-1\pmod3\quad(c\in E).                     \tag{12}
$$
充分性是 (3) 的逐行恒等式，无需反射输入。必要性在上述有限实验中检验。两个不同目标能导致同一观察，当且仅当有 $(u,j)\in H$ 满足 $j\ne0$ 和 $u\in TT^{-1}$。这是将两种输入逐项相除得到的，反过来可取其中一个群元素为单位。对 $p\ge5$，$G_p\setminus\{N\}$ 的大小 $p-2>(p-1)/2$，任意两次乘法平移都有公共元素。对 $p=3$ 只剩一个元素。因此
$$
      TT^{-1}=G\quad(3\nmid M_0),\qquad
      TT^{-1}=\{u\in G:u\equiv1\pmod3\}\quad(3\mid M_0).
$$
无碰撞要求 H 上的第二投影通过第一坐标模 3 的像分解。第二投影满射，模 3 单位群只有二阶，因而只能是 (12)。若有碰撞，有限实验中每个具体输入都有至少 $1/(|T||H|)$ 的概率，错误率有固定正下界。

**哪些边际可以传递。** 对任一 G 的角色 $\chi=\prod\chi_p$，有
$$
       \frac1g\sum_{x\in G}D(x)\chi(x)
          =\prod_{p\mid M_0,\ \chi_p\ne1}
                     \frac{-\chi_p(N)}{p-2}\ne0.                   \tag{13}
$$
所以与 D 的群卷积可逆。余数 n 的密度在各模类上是 D 对 U 的均匀平均，等于常数当且仅当 $U=G$。给定 j 时的密度同理是对 $c_0^jV$ 的均匀平均。于是 (2) 之后的三个零距离充要条件对 $M_0$ 全部保持，三个具体数值应改由有限实验计算。

特别地，若要求余数整数本身可转移，即 $U=G$，求 $d=2$ 的最优预测率。若不存在 $\chi:G\to\{1,-1\}$ 满足 $\chi(c)=-1\ (c\in E)$，则 $V=G$，最优率趋于 $1/2$。若存在，则唯一，且 $V=\ker\chi$。有限实验中 $(-1)^j=\chi(u)=\chi(x)\chi(r)$，给定 r 以后 x 在 T 中均匀，因 u 在 G 中均匀。所以最优率趋于
$$
     \frac12\left(1+\prod_{p\mid M_0,\ \chi_p\ne1}
                                     \frac1{p-2}\right).             \tag{14}
$$
若 $3\nmid M_0$，这个值至多 $2/3$，$M_0=5,E=\{2\}$ 取等。若含 3，达到一要求 $\chi$ 恰是模 3 非主角色。对满足所述角色条件的 E，(14) 的具体预测器取 $\chi(n)$ 乘 (13) 的符号，再乘 $(-1)^{\Omega(n)}$。其成功率下界本身无需反射输入，见下一节。

## 10　放弃余数转移后，不用模 3 也能恢复任意固定模的计数

[证过，构造与实际成功率下界无条件] 对固定 $d\ge2$、任意 $\varepsilon>0$ 和任意素数下界 $P_0$，可取一个仅含 $p>\max(P_0,3)$ 的固定平方自由模数 $M_0$，选一个剩余类 $E=\{c\}$，使得 $\Omega(m)\bmod d$ 在真表中由完整 n 预测的成功率下极限大于 $1-\varepsilon$。本节只要求 $(N,M_0)=1$，并仍取 §1 的粗表。无需假定 (A)。

选有限多个 $p\equiv1\bmod d$，每个 $p>\max(P_0,3)$。分别选择 $c_p\in G_p$ 恰为 d 阶，通过 CRT 得到 $c\bmod M_0$。给定 n，枚举所有 $0\le j<d$ 并检验
$$
                     (N-nc^j,M_0)=1.                               \tag{15}
$$
真值 $j=\Omega(B)\bmod d$ 一定通过，因为 $m\equiv nc^j$ 且源为大素数。若只剩一个 j，输出 $j+\Omega(n)\bmod d$。

在真表下 $m\bmod M_0$ 渐近均匀于 T 可直接证明。指定 $m\equiv x\bmod M_0$，$x\in T$，相当于指定 $N-m\equiv N-x\bmod M_0$ 的一个单位类。对 $P^-(m)>z$ 重复 §2 的素数端 Bonferroni 截断，筛中省略 $p\mid M_0$，因它们均不整除 x。余下的分布模乘固定 $M_0$，Bombieri–Vinogradov 仍适用。主项与 x 无关，T 外的类无行。这也无条件给出 (14) 所列具体预测器的成功率，因为 $\chi(n)(-1)^{\Omega(B)}=\chi(m)$ 恒成立。

若真值外相差 $k\not\equiv0\bmod d$ 的另一标签通过，则 $m c^k\bmod M_0\in T$。在每个 $p\mid M_0$ 处，$c_p^k\ne1$，因此在原有 $p-2$ 个允许单位类里又排除一个。由刚才的均匀分布，某一特定错标签通过的概率趋于
$$
                       B(M_0)=\prod_{p\mid M_0}\left(1-\frac1{p-2}\right).
$$
出现任何错误候选的概率上极限至多 $(d-1)B(M_0)$。由固定进程素数倒数和发散，取足够多枚即可小于 $\varepsilon$。这是先取任意精度，再固定一套剩余类，最后令 N 增长的量词。$d=2$ 时 $c=-1$，两候选都通过便随机等概率猜一个，错误率趋于 $B(M_0)/2$。在 (A) 下由 §9 有限实验可知这也是最优错误率。任何固定 $3\nmid M_0$ 时它仍严格为正，与 (12) 一致。

**代价。** 真表的 $n\bmod M_0$ 必在 $\bigcup_{j=0}^{d-1} T c^{-j}$ 中。模型 n 模 $M_0$ 渐近均匀于 G。故无需任何反射输入，已有
$$
     \liminf_N \|\mathrm{Law}_P(n)-\mathrm{Law}_Q(n)\|_{\rm TV}
          \ \ge\ 1-d\prod_{p\mid M_0}(1-1/(p-1)).
$$
上述构造沿同一进程增加素数个数时，这个下界趋一。由此得到三种不同资源的对照。只求准确预测时，可舍弃任意有限批小素数后编码任意固定模计数。另要求余数整数与模型全分布相同，且不用模 3 时，(14) 把奇偶成功率压到 $2/3$。要求固定一套模数且误差真正趋零，(12) 只剩模 3 的一位。

## 11　固定紧形状上的无条件实验，所有计数共用一个乘积二倍段

[推过] 本节直接对真实固定和 $p+m=N$ 定价，不使用 (F) 或 (A)。目标是让 §10 的计数判别发生在所有素因子长度均有固定正下界的区域，且删去的因子个数原先各有正质量。余数 n 的**剩余类**作预测输入。这里只对这份有限观察计算成功率。分布估计对整个 n 的任意检验没有给出。

固定 $d\ge2$，$M_0$ 如 §9，$c\in G$。§10 的多素模时，取 c 在每个局部恰为 d 阶。$\epsilon>0$ 任意。可以先选一个足够小的固定 $\beta>0$。令
$$
      Z=N^\beta,\qquad Y=Z^{3/4},\qquad
      P_0=Z^{1/(4d)},\qquad g=\varphi(M_0).
$$
给 $1\le k\le d$，令 $\mathcal B_k$ 为 $Y<B\le 2Y$ 的平方自由整数，恰有 k 个素因子，它们都大于 $P_0$，都 $\equiv c\pmod{M_0}$，且 $(B,N)=1$。在真表中取
$$
    m=Bn,\qquad B\in\mathcal B_k,\qquad P^-(n)>Z,\qquad
                  p=N-m\ {\rm prime}.
$$
由于 $2Y<Z$，B 恰为 m 的全部 $\le Z$ 的素因子之积，k、B、n 都能从实际 m 唯一恢复。所有素因子对 $\log N$ 归一的长度都大于 $\beta/(4d)$。各 k 的 B 有完全相同的取值区间，n 在同一个尺度 $N/Y$。可再要求 m 平方自由。

给定单位类 $x\in T$，记 $C_{k,x}$ 为满足 $m\equiv x\bmod M_0$ 的这些行的 $\log p\cdot w(p/N)$ 总权。设 $a_0=1/(4d)$，
$$
 f_k(s)=\frac1{k!g^k}\int_{\substack{u_1,\ldots,u_k>a_0\\
                                      u_1+\cdots+u_k=s}}
              \frac{du_1\cdots du_{k-1}}{u_1\cdots u_k},\qquad
 f_1(s)=1/(gs)\quad(s>a_0).
$$
$f_k(3/4)>0$，因为 $ka_0\le1/4$。当 $N\to\infty$，有
$$
    C_{k,x}=(1+\theta_{k,x})
          \frac{\mathfrak S(N)e^{-\gamma}N(\int w)\log 2}
               {|T|(\beta L)^2}\, f_k(3/4),\qquad
          \limsup_N\max_{k,x}|\theta_{k,x}|\le\epsilon.            \tag{16}
$$
同式适用于每个预先固定的内段 $aY<B\le bY$，$1\le a<b\le2$，将 $\log2$ 换成 $\log(b/a)$ 即可。源窗也可预先作固定有限次细分。所有行另乘 $1/f_k(3/4)$ 后，$k,x$ 的联合表与独立均匀表的全变差上极限至多 $\epsilon/(1-\epsilon)$。若 $c$ 的阶为 d，模型实验恰是均匀 k 与均匀 $x\in T$ 独立，观察 $x c^{-k}=n\bmod M_0$。

于是对任意固定 d、任意事前指定的素数下界和任意误差目标，可用 §10 的素模选法，再选足够小的 $\epsilon,\beta$，在这张固定紧形状真表上只用 $n\bmod M_0$ 预测 k，错误率小于目标。用整个 n 还能将预测结果加 $\Omega(n)$ 还原 $\Omega(m)\bmod d$。$d=2,M_0=3,c=-1$ 时 k 的预测逐行无误，两个 k 在上述重加权后接近等量。只取整数模型、去掉真素数条件改为 $\sigma_N(m)$ 时，给定 k 后 $n\bmod M_0$ 在 G 中近于均匀，$n\bmod M_0$ 对 k 的预测率至多 $1/d+O(\epsilon)+o(1)$。

### 11.1　主项密度

对 $s=3/4$，有
$$
      \sum_{B\in\mathcal B_k}\frac1{\varphi(B)}
             =(f_k(s)+o(1))\frac{\log2}{\beta L}.                  \tag{17}
$$
先按有序素数排列。固定前 $k-1$ 个乘积 A，最后一枚在 $(Y/A,2Y/A]$，且 $>P_0$。若 $\log(Y/A)/\log Z>a_0$，则固定剩余类的素数定理和分部积分给出
$(1+o(1))\log2/(g\log(Y/A))$，一致于 $Y/A\ge P_0$。穿过 $P_0$ 的边界片段只需 $O(1/\log Z)$ 上界，前 $k-1$ 枚对应的总调和权趋零，因为单个素数的归一对数调和测度在 $[a_0,1]$ 上弱收敛于 $du/(gu)$，且该边界超平面零测。重复素数、整除 N 的素数及将 $1/B$ 换成 $1/\varphi(B)$ 都只损 $O_d(L^{O_d(1)}/P_0)$。再除以 $k!$ 得到 (17)。$k=1$ 时直接用最后一枚的估计。

### 11.2　只用有限层交错截断证明 (16)

给定 B，对 $r\le Z$ 且 $r\nmid M_0 N B$ 的素数筛掉 $r\mid n$。$r\mid M_0$ 已被单位类排除，$r\mid N$ 无法整除 n，因为源大素数大于 Z。$r\mid B$ 时若又整除 n 就使 $m$ 含有大于 $P_0$ 的素数平方，按整数计数总损失 $O(NL/P_0)$，m 的固定长度标记表示数至多只依赖 $\beta,d$ 的常数。这也允许最终只计平方自由 m。

把 $r\le Z$ 分为 $Z^{2^{-j-1}}<r\le Z^{2^{-j}}$，$j=0,1,\ldots$，只取非空片。每片的 $\sum 1/(r-1)$ 均有绝对上界 C，因为 2 整除 N，且用 Mertens 估计即可。该片未命中的指标记 $I_j$，以 $h_j=2(R+j)$ 阶偶截断 $U_j$ 和 $h_j-1$ 阶奇截断 $L_j$ 包住它。R 是待定的正整数。逐行有
$$
      \prod_j U_j-\sum_i (U_i-L_i)\prod_{j\ne i}U_j
         \le\prod_j I_j\le\prod_j U_j.
$$
这是交错截断和 $0\le I_j\le U_j$ 的望远镜不等式。两边展开成平方自由模 $l\mid n$ 的有号项，所有 l 满足
$$
          l\le Z^{\sum_j2^{-j}h_j}=Z^{4R+4}.
$$
单一 l 在上式中的系数绝对值至多 $1+O(\log L)$，因为各片唯一分配，非空片数 $O(\log L)$。

对每个 l，源素数须满足
$\ p\equiv N\bmod Bl,\quad p\equiv N-x\bmod M_0$。
两个单位类给出模 $M_0Bl$ 的单个单位类。先取 R 足够大，再取固定 $\beta>0$ 使 $\beta(4R+5)<.45$。全部模数不超过 $N^{.45}$。同一模数能取的 B 至多常数个，因为 B 的每个因子大于 $N^{\beta/(4d)}$。Bombieri–Vinogradov 对每个模数取最坏单位类，累加后给任意固定对数精度。主项为
$$
      \frac{N\int w}{\varphi(M_0)\varphi(B)}\frac1{\varphi(l)}.
$$
在主项中，各片独立，每个 r 命中的概率为 $1/(r-1)$。每片真未命中概率 $V_j=\prod_r(1-1/(r-1))$ 一致大于 $e^{-2C}$。$U_j-L_j$ 的期望至多 $C^{h_j}/h_j!$。所以两主项相对于 $\prod_j V_j$ 的误差可以统一控制为
$$
         O\left(\left[\prod_j(1+e^{2C}C^{h_j}/h_j!)\right]
                      \sum_j e^{2C}C^{h_j}/h_j!\right)=o_{R\to\infty}(1).
$$
先把它压到所定 $\epsilon$ 以内。恢复的全部局部积为
$$
  \prod_{r\le Z,\ r\nmid M_0NB}\left(1-\frac1{r-1}\right)
       =(1+o(1))\,\frac{\mathfrak S(N)e^{-\gamma}}{\beta L}
                       \frac{\varphi(M_0)}{|T|}.
$$
这里 $(M_0,N)=1$，$r\mid B$ 损失 $O_d(P_0^{-1})$。合计 B 并用 (17) 得到 (16)。

在整数模型上同样逐片截断，$x\in G$ 全部允许，取 $1/r$ 代替 $1/(r-1)$，每个模数地板误差为 $O_w(1)$，总误差省幂。$\sigma_N(m)$ 在这批粗整数上用 $\mathfrak S(N)$ 代替，例外公因子和乘积误差都至多 $O(N^{1-\beta/(4d)}L^{O(1)})$。因 m 到 n 只除以 $c^k\bmod M_0$，给定 k 的各 n 单位类仍等量到所给精度。这证明所述对照。

**同信息复核。** 这项正向估计能在固定紧域制造一个几乎无误的全计数预测器，实际只定价了它的成败。把预测误差中的 $\Omega(n)$ 与真值 $\Omega(m)$ 相减，未知的整段 n 的相位恰好消掉，留下 k。因而 (16) 本身属于短标记估计，不能由它推出 $\Omega(m)$ 的边际等分，也不能排除 [X98 BICYCLE](../X98/BICYCLE.md) 的核。每个 k 都用了 k 枚可读真标记和粗筛，证明的真实价格是 $M_0 B l\le N^{.45}$。要求预测器本身在真表上的期望，就会重新遇到 $(-1)^{\Omega(n)}$ 的未校准满长读数。

## 12　局部可行性可以同时加到 X98 的全部核上

[证过，形状模型] 设 $H_0$ 为 [X98 CYCLE (1)](../X98/CYCLE.md) 中任一有限偏差密度，其单端标记条件为
$$
  \int H_0(t)\sum_{J\subset[k],\ s_J\le1-D}
                    F(t[J])\,d\nu(t)=0
$$
对每个有界 Borel F 成立，$s_J=\sum_{i\in J}t_i$，$D>0$。允许 F 的参数依赖另一端的完整形状。可以将所有以下读数同时加入两端形状模型，而不改变该消去式，故 [BICYCLE](../X98/BICYCLE.md) 的线性组合也全部保留。

* 任一固定模数下，两个整端的剩余类，并要求两端皆单位、和为 N。
* 每个已抽片的素数剩余类，及抽走这些片后的整个余数的剩余类。可对不同片、不同端和各次检验使用不同模数。
* 以上所有局部数据的任意有界联合检验，包括按已有剩余类再选择下一模数，只要最终仍是对同一份允许标记的求和，且已读片的并集满足同一长度限制。

证明。令 $G_*=\prod_p\mathbb Z_p^\times$，每个素数处独立取 Haar 单位 $X_p$，条件在 $N-X_p$ 仍为单位。N 偶数，故每一处条件事件都有正概率。令 $X=(X_p)$，$Y=N-X$。这给出所有固定模数的相容系统。在任一固定模 q 上恰是从满足 $(x(N-x),q)=1$ 的 x 中均匀取一个。此处逐素数分别条件化，不用对无限乘积上的零概率事件作条件化。

给定一端形状 $t_1,\ldots,t_k$ 和整端 X，将标号片的单位标签 $R_i$ 取为乘积等于 X 的均匀分拆。即前 $k-1$ 个独立取 $G_*$ 的 Haar 单位，最后一个由乘积决定。由于测度在置换下不变，任意真子集 J 的标签都是相互独立的 Haar 单位，给定 X 后仍如此。另一端给定 Y 独立作同样分拆。此构造不改变形状分布，也不依赖 $H_0$，故可以同时加到每个候选世界上。

对任意允许的 J，$s_J\le1-D$ 强制 J 为真子集。给定另一端的所有标签和完整形状、X、Y，$R_j\ (j\in J)$ 的联合分布与未选片的个数和片长完全无关。余数的标签恰为 $X/\prod_{j\in J}R_j$。对已抽标签取期望，留下一个只依赖 $t[J]$ 和已经固定参数的 F。应用原消去式即得结论。可直接对 $G_*$ 上的有界可测检验作此步骤；对任意多个固定模可以先取它们的最小公倍数。若一个检验通过筛条件要求每个未抽片满足某个限制，该限制还须有自己的标记展开，不能将它直接当作整端剩余类。

**同信息边界。** 本节是所有固定模数的相容局部世界，能精确保留 (3) 这种局部恒等式和 (15) 的每次候选检验。它没有产生一列真实整数。全部 $R_i$ 在每个固定素数处都是单位，而任一真素因子在等于自身的模处当然是零。先固定模数再让各片素因子增长，才产生这种边界分布。若允许读取一个随真实片长增长的模数，须另核对整数代表能否同时满足长度、整除、相加约束。尤其不能把所有模数的投影相容性解释成对真实 n 的任意联合检验。
