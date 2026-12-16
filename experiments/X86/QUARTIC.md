# 根数的四次精确公式与短单位比值

[B] 2026-12-16。[证过]。对所有导子 q，无条件。记 $\mathcal G_q=(\mathbb Z/q\mathbb Z)^\times$，$h=q/\varphi(q)\ll\log\log q$。对正数 W 置
$$
  \mathcal R(q,W)=
     \{a/b\bmod q: 0<|a|,|b|\le\sqrt q\,W,\ (ab,q)=1\}.
$$
若
$$
                 \frac{h(\log(2W))^2}{W}\longrightarrow0,             \tag{1}
$$
则
$$
       |\mathcal R(q,W)|=(1-o(1))\varphi(q),\qquad
       \mathcal R(q,W)^2=\mathcal G_q\quad(q\text{ 充分大}).           \tag{2}
$$
这里的平方是两两乘积。特别可取 $W=(\log\log q)^{3/2}$。素数 q 情形一次单位比值已经足够，任意一般 q 增加一次。

**相位的影响。** 令 $\xi$ 为奇本原特征。每个 $r\in\mathcal G_q$ 固定一份 $r=a_rb_r/(c_rd_r)$ 的 (2) 表示，符号均放到 $\omega_r=\operatorname{sgn}(a_rb_rc_rd_r)$ 上，再将四个输入下标取绝对值。则
$$
 \varepsilon_\xi=\frac1{i\sqrt q}
     \sum_{r\in\mathcal G_q}\omega_r e(r/q)
       \xi(|a_r|)\xi(|b_r|)
       \overline{\xi(|c_r|)\xi(|d_r|)},\qquad e(x)=\exp(2\pi i x).   \tag{3}
$$
不同 r 若只差符号，可能给同一绝对值四元组，合并后的系数平方和至多 $2\varphi(q)/q$。因此 [SHORT](SHORT.md) 中给相位的第二列输入可以完全删除，换成同一前缀的四次式乘共轭前缀。公式 (3) 仍有 $\asymp\varphi(q)$ 个单项。压缩到多对数个短线性读数见 [GAUSS](GAUSS.md)。以下给 (2) 的直接证明。

## 1　格的短基

令
$$
          \mathcal L_r=\{(x,y)\in\mathbb Z^2:x\equiv ry\pmod q\}.
$$
格行列式为 q，两坐标的投影均为 $\mathbb Z$。固定充分小的 $\delta>0$。除至多 $(4\delta^2+o(1))\varphi(q)$ 个 r 外，格内没有非零向量满足 $|x|,|y|\le T=\delta\sqrt q$。事实上取 r 在 $\mathcal G_q$ 上均匀，给定 y、$d=(y,q)$ 后，$ry$ 在具有同一公因数 d 的余类上均匀，因为单位群到 $\mathcal G_{q/d}$ 的约化满射。非零小向量的两坐标均非零。故向量数期望
$$
  4\sum_{\substack{d\mid q\\ d\le T}}\frac{C_d^2}{\varphi(q/d)},\qquad
  C_d=\#\{1\le y\le T:(y,q)=d\}
       =\frac Tq\varphi(q/d)+O(\tau(q)).
$$
$d\le q^{1/4}$ 时用上式，误差总和 $O(T\tau(q)^2/q+h\tau(q)^3/q^{3/4})=o(1)$。主项至多 $4T^2/q$。较大的 d 用 $C_d\le T/d$，费用
$\ll h(T^2/q)\sum_{d\mid q,\ d>q^{1/4}}d^{-1}=o(1)$。由 Markov 即得。

其余格都可取一组基 $(x_i,y_i)$，$i=1,2$，满足
$$
       x_1y_2-x_2y_1=q,\quad |x_i|,|y_i|\le Y=C_\delta\sqrt q,\quad
                         (y_1,y_2)=1 .                              \tag{4}
$$
确实取最短非零向量，它在格内本原，由抽屉原理其长度 $\ll\sqrt q$，由前段其长度 $\ge\delta\sqrt q$。补作定向基，沿最短向量平移第二枚，使其平行分量至多第一枚长度的一半，垂直分量为 q 除以第一枚长度。y 坐标互素来自投影满射。反过来，每对 $y_1,y_2$ 至多给 $O_\delta(1)$ 个这样的基。因为 (4) 迫使 $\max|y_i|\ge q/(2Y)$，而 x 的解沿 $(y_1,y_2)$ 作整数平移。给定基就定出 r。

下面证明在 $|y_i|\le Y$、$(y_1,y_2,q)=1$ 的所有整数对中，除去 $o(q/h)$ 对，都有
$$
    1\le u,v\le B=\lfloor W/(2C_\delta)\rfloor,\quad
       (u,v)=1,\qquad (u y_1+v y_2,q)=1 .                            \tag{5}
$$
如此对应的短向量 $(u x_1+v x_2,u y_1+v y_2)$ 两坐标都是单位，且绝对值至多 $\sqrt q W$。总漏项比例至多 $4\delta^2+o_\delta(1)$，令 $\delta\downarrow0$ 即得 (2) 的第一式。第二式由 $|\mathcal R|>|\mathcal G_q|/2$ 使每个 $r\mathcal R^{-1}$ 与 $\mathcal R$ 相交。

## 2　把每个小素数给出的一条禁线同时排除

只需取 $W\le(\log\log q)^2$，更大时缩小到此处。(1) 保证 $B\to\infty$。令
$$
     \mathcal C=\{(u,v)\in[1,B]^2\cap\mathbb Z^2:(u,v)=1\},
           \quad J=|\mathcal C|= B^2/\zeta(2)+O(B\log B).
$$
令 $Z$ 为满足 (5) 的 $\mathcal C$ 中的对数。先让 $(y_1,y_2)$ 在模 q 余类对上均匀，条件 $(y_1,y_2,q)=1$。对每个 $p\mid q$，独立的模 p 方向在 $p^2-1$ 个非零向量上均匀。给定一枚 $c\in\mathcal C$，不在其禁线上的概率为 $p/(p+1)$，所以
$$
                  \mathbf E Z=JA,\quad A=\prod_{p\mid q}\frac p{p+1}
                                  \ge1/h.
$$
对两枚 $c,c'$，写 $\Delta=\det(c,c')$。模 p 的禁线在 $p\mid\Delta$ 时重合，否则只交于零点。因此两个都被计入的概率除以 $A^2$ 为
$$
     C_q\sum_{d\mid(q,\Delta)}\frac{\mu^2(d)}{\varphi(d)},\qquad
                   C_q=\prod_{p\mid q}(1-1/p^2).                     \tag{6}
$$
局部比值在重合时为 $1+1/p$，不重合时为 $1-1/p^2$。

$\Delta=0$ 恰为 $c=c'$，在相对二阶矩内贡献 $1/(JA)\ll h/B^2$。其余有 $0<|\Delta|\le B^2$。每个固定 c、平方自由 d，
$$
   \#\{c'\in\mathcal C:d\mid\Delta\}
             =J\prod_{p\mid d}\frac1{p+1}+O(B\log B).               \tag{7}
$$
为此对 $c'$ 的两坐标公因数作 Möbius 反演。抽出 l 后，余下点在边长 $B/l$ 正方形内，单个线性同余的模数为 $m=d/(d,l)$，线性系数互素，格指数为 m。点数等于 $(B/l)^2/m+O(B/l+1)$，误差常数与 m 无关。直接按第一坐标的投影格步长和第二坐标的纤维步长计数，两步长的积是 m。主项延长至无穷产生 $O(B)$ 误差，Euler 积给
$$
    \sum_{l\ge1}\frac{\mu(l)(d,l)}{d l^2}
                     =\frac1{\zeta(2)}\prod_{p\mid d}\frac1{p+1},
$$
即为 (7)。

把 (7) 用于 (6) 非对角项的上界。误差按 $\sum_{d\le B^2}1/\varphi(d)\ll\log B$ 合计，主项可加到所有 $d\mid q$，正好
$$
              C_q\prod_{p\mid q}\left(1+\frac1{p^2-1}\right)=1 .
$$
得到
$$
         \frac{\operatorname{Var}Z}{(\mathbf E Z)^2}
                \ll\frac{(\log B)^2}{B}+\frac h{B^2}=o(1/h) .       \tag{8}
$$

## 3　回到真实小盒

在 $|y_i|\le Y$ 的实整数盒上，每个单项概率、两项联合概率及条件事件 $(y_1,y_2,q)=1$ 的概率，与全余类模型相差至多 $O(\tau(q)^2/Y)$。取条件前，对一条或两条互素限制展开 $\sum_{d\mid q}\mu(d)$。每项对应一个整格，包含 $q\mathbb Z^2$，故全余类概率等于格指数倒数。按 (7) 的两步长计数，在整数盒上误差 $O(1/Y)$。条件事件本身也可直接反演，概率为 $C_q+o(1)\gg1$。所计的任一成功事件自动满足条件，故取条件后误差量级保持。

因此 (8) 仍成立，只多 $O(h^2\tau(q)^2/Y)=q^{-1/2+o(1)}$。若 $Z=0$，其偏离均值至少一个均值，Chebyshev 给该事件概率 $o(1/h)$。盒内总数 $O_\delta(q)$，由此完成 (5)。
