# X65　真素数标记，单边筛上界与不可省掉的低度端

2026-12-16　[证过] (S1) 至 (S8) 为直接估计或条件蕴含。待证的是 (S6) 右边所需的单边输入。目标先取两个实际余因子 $R(n),R(N-n)$ 为素数，最后单列原整数为素数的量词。

## 1　真实边际与比较图

沿用 THINNING 的 $P,Q,A,\mu,\mathcal P,D,R,B,L,H,M$。令 $N$ 偶，
$$
 \mathcal D=\{d\ge1:p\mid d\Rightarrow p\in\mathcal P\},\quad
 J=\sum_{d\in\mathcal D}d^{-1},\quad
 \alpha=\sum_{x\ {\rm prime}}\mu_x,\quad
 S_N=\prod_{p\mid N}\frac p{p-1}
       \prod_{p\nmid N}\left(1-\frac1{(p-1)^2}\right).
$$
则
$$
 J\sim\frac B{83H},\qquad \alpha\sim\frac J L,\qquad
       Q(\mathbb P,\mathbb P)\sim S_N\alpha^2 .                         \tag{S1}
$$
第一式用 Mertens，$p\mid N$ 的删去影响为 $1+o(1)$。另有
$$
   \sum_{d\in\mathcal D} d^{-1+1/B}\ll J,\qquad
   \sum_{d>N^\epsilon,\ d\in\mathcal D} d^{-1}
                        \ll J\exp(-\epsilon L/B).                       \tag{S2}
$$
第一式取欧拉乘积之比并用 $p^{1/B}-1\ll(\log p)/B$。于是 $D(n)>N^\epsilon$ 的样本比例小于任意固定 $L^{-A}$。在 $n=dp$ 中先取 $\log d\le\sqrt{BL}$，尾部同理。素数定理一致给 $\pi((N-1)/d)\sim N/(dL)$，删去 $p\in\mathcal P$ 的误差可忽略。得到第二式。

令 $\kappa=\varphi(M)/M$，$t=\lfloor\sqrt H\rfloor$。真实素数余因子除去 $o(L^{-A})$ 质量后均在 $(x,M)=1$ 组。确实 $x<N^{.9}$ 时或 $n<N^{.95}$，或 $D>N^{.05}$，而大素数中与 $M$ 不互素者至多一个，每个的边际至多 $O(N^{-.9})$。CRT 容斥给一侧单位组质量 $\kappa+N^{-1+o(1)}$、双侧单位组质量
$$
       \prod_{p\mid N}(1-1/p)
       \prod_{\substack{p\le t\\p\nmid N}}(1-2/p)+N^{-1+o(1)} .
$$
二者后者除以前者平方为 $S_N(1+O(1/t))$，且 $\kappa^{-1}\ll H$。比较图在单位组内独立抽取，得 (S1) 末式。

## 2　不用素数相关猜想即可删除低度尾

设 $2\le Z\le e^B$，$T$ 如 THINNING §4，$T_0=T\cap[1,N/Z]$，$A_0$ 为仅在 $T_0^2$ 保留的 $A$。记 $U_x=1_{x\ {\rm prime}}/\alpha$。有
$$
    \mathcal V(D_U(A-A_0)D_U)
                   \ll S_N\frac{H+\log Z}{B}.                          \tag{S3}
$$
比较图端由
$$
 \mu\{x\in\mathbb P:x>N/Z\}
 \ll L^{-1}\sum_{d\in\mathcal D,\ d<Z}d^{-1}
 \ll L^{-1}(1+\log Z/H)
$$
和 (S1) 的单位组计算即得。真实图端先删 $D,D'>N^{.01}$ 的任一情况及 $x,y<N^{.9}$ 的任一情况，用 (S2)。余下每条被删边满足
$$
                     d p+e q=N,\quad d,e\in\mathcal D,\quad
                  d,e\le N^{.01},\quad p,q>N^{.9}
$$
以及 $d< Z$ 或 $e< Z$，少数 $p\mid M$ 或 $q\mid M$ 的点按 §1 删去。$\gcd(d,e)\mid N$ 强迫 $\gcd(d,e)=1$。对固定 $d,e$，解数
$$
                     \ll \frac{N S_N}{de\,L^2}.                        \tag{S4}
$$
对 $d<Z$ 求和给 $(1+\log Z/H)J$，对称项相同。除以 $N-1$ 并按 (S1) 归一，得 (S3)。

为给出 (S4) 的全部参数，写 $p=p_0+e h,\ q=q_0-dh$，$h$ 位于长度至多 $X+1$ 的区间，$X=N/(de)\ge N^{.98}$。乘积在模素数 $\ell$ 的根数 $\nu(\ell)$，当 $\ell\mid Nde$ 时是 1，其余为 2。因 $N$ 偶，总有 $\nu(\ell)<\ell$。取 $z=N^{.05}$，平方自由数上定义乘法权 $g(\ell)=\nu(\ell)/\ell,\ h_0(\ell)=g(\ell)/(1-g(\ell))$。设 $G=\sum_{r\le z}\mu_{\rm Mob}^2(r)h_0(r)$。仅对平方自由 $r\le z$，倒推实权 $\lambda_d$ 使
$$
        \sum_{d\le z,\ r\mid d}\lambda_d g(d)
          =\mu_{\rm Mob}(r)h_0(r)/G .
$$
由 Möbius 反演 $\lambda_1=1$ 且 $|\lambda_d|\le h_0(d)/g(d)\le d$。将 $1_{p,q\ {\rm prime},\ p,q>N^{.9}}$ 用 $(\sum_{r\le z,\ r\mid pq}\lambda_r)^2$ 控制。各同余类计数给主系数
$$
 \sum_{d,e\le z}\lambda_d\lambda_e g([d,e])
 =\sum_{r\le z}\frac{1}{h_0(r)}\Big(\sum_{r\mid d}\lambda_d g(d)\Big)^2
 =1/G
$$
和总误差 $O(z^6)$，因根数至多 $de$。上式内的字母 $d,e$ 只作筛权求和。为估 $G$，在 $\ell\le z^{1/10}$ 的平方自由积上以 $h_0$ 为权，各素数独立出现，概率 $g(\ell)$，故对数质量期望至多 $(1/5)\log z+O(1)$。Markov 即得
$$
 G\gg\prod_{\ell\le z^{1/10}}(1-g(\ell))^{-1}
   \gg L^2\prod_{\ell\mid Nde}(1-1/\ell)\gg L^2/S_N .
$$
末步用 $d,e$ 的素因子均超过 $L^{83}$，且 $S_N\asymp N/\varphi(N)$。$z^6\le N^{.3}$ 可吸收，得 (S4)。

## 3　只含单侧非负筛权的充分条件

以 $\mu$ 为底测度，取自伴算子
$$
       (\mathcal B h)(x)=\mu_x^{-1}\sum_y (A_0)_{xy}h(y)
$$
在零质量行取零。$\mathcal B$ 的 $\ell^\infty\to L^1(\mu)$ 范数至多 $\delta$。任选一个非负筛权 $\lambda(x)$，在 $T_0$ 内满足 $\lambda(x)\ge U_x$。例如可取
$$
 \lambda(x)=\alpha^{-1}1_{\{x\text{ 没有 }\ell\le N^{.05}\text{ 的素因子}\}}
$$
或任意 $\lambda(x)=\alpha^{-1}(\sum_{d\le N^{.05},\ d\mid x}\rho_d)^2$，$\rho_1=1$。$\alpha$ 可用可知量 $J/(2L)$ 替换在分母以保证最终上界。定常数 $C\ge1$，设
$$
 \epsilon=\sup_{\|h\|_{L^2(\mu)}\le1}
       \left(\int\lambda\,|\mathcal B h|\,d\mu
                               -C\int|\mathcal B h|\,d\mu\right).       \tag{S5}
$$
则确定性地
$$
 \boxed{\displaystyle
  \mathcal V(D_U A D_U)
  \ll S_N\frac{H+\log Z}{B}+C^2\delta+
                         (C+\alpha^{-1/2})\epsilon .}                 \tag{S6}
$$
先对有界 $|g|\le1$ 取 $h=Ug$，$\|h\|_2\le\alpha^{-1/2}$，故
$$
 \int U|\mathcal B(Ug)|d\mu\le
 C\|\mathcal B(Ug)\|_1+\epsilon/\sqrt\alpha .
$$
再对偶 $\|\mathcal B(Ug)\|_1$，用自伴性把测试换到另一端，得
$$
 \|\mathcal B(Ug)\|_1\le
 \sup_{|f|\le1}\int U|\mathcal B f|d\mu\le C\delta+\epsilon .
$$
加 (S3) 即得。故在 $\delta=o(1)$ 的输入下，取 $\log Z=o(B)$，只要某个固定 $C$ 的单侧 (S5) 满足 $\epsilon=o(S_N\sqrt\alpha)$，就有
$$
 P(\mathbb P,\mathbb P)\sim S_N \alpha^2
$$
且同尺度对任意两个分别读素数余因子的集合成立，误差按全体素数余因子对的预测质量归一。这里右侧绝对值内的函数可以依赖整张数表和筛权。尚未证明真素数筛的 (S5) 达到这个精度。

作为尺度检验，对独立 Bernoulli 标记 $\lambda_x\in\{0,1/\alpha\}$，$C=1$，有
$$
 \mathbb E\epsilon
 \le 2\Big(\alpha^{-1}\sum_{x,y}(A_0)_{xy}^2/\mu_y\Big)^{1/2}
 \ll 1/\sqrt{\alpha Z}.                                              \tag{S7}
$$
用独立副本交换、绝对值的标量收缩和 $L^2(\mu)$ 对偶。末步用每格 $O(1/N)$，每列绝对质量至多 $2\mu_y$，至多 $N/Z$ 列。取 $Z=L^4$ 即可满足 (S6) 的尺度。这个单边条件只需任意作用在 $\mathcal B$ 像集上的 $L^1$ 上界，弱于要求对每个输入精确匹配抽样结果。

## 4　为什么不能用同一判据直接吃掉真正的双素数

若 (S5) 不删低度端，取 $A$ 本身替代 $A_0$。对每个固定 $C$ 及任何在全部实际素数上 $\lambda\ge U$ 的非负筛权，存在无限多个偶数 $N$，使该上确界
$$
     \epsilon\gg \frac{H^{3/2}\sqrt L}{B^{3/2}}                        \tag{S8}
$$
至少对 $B=5L^{.09}$ 或同类固定幂成立。即便只要求这个条件在固定 $C$ 下趋零也会失败。

证明取 $X$ 大，数所有 $p\in[.55X,.60X]$ 的素数，以及 $m\in[.40X,.45X]$ 的奇数，其素因子避开所有 $N\in[.95X,1.05X]$ 对应的 $\mathcal P$ 的并集。用略扩的公共上下端即可，按 THINNING §3 在奇数进程中容斥得到 $\gg XH/B$ 个 $m$。素数有 $\gg X/L$ 个。按 $N=p+m$ 分组，某一偶数 $N$ 至少有 $\gg NH/(BL)$ 对。各对有 $x=p>N/2$，$y=m>N/3$，且 $R(p)=p,R(m)=m$。因删除素数的下端超过 3，这些行列各只有一个原像。

设这些列的集合为 $Y$，$a=\mu(Y)$，则 $H/(B L)\ll a\ll1/L$。其对应行均在 $d_1=1$ 组。给定其中任一行，比较图的列条件概率对 $Y$ 至多 $a/\Pr(d_1=1)\ll aH=o(1)$，用列边际和同组各行条件概率相同。令 $h=1_Y/\sqrt a$，则 $\|h\|_2=1$，对应素数行上 $|\mathcal B h|\ge(1-o(1))/\sqrt a$，且 $\int|\mathcal B h|d\mu\le2\sqrt a$。代入即有
$\epsilon\ge(1-o(1))\sqrt a/\alpha-2C\sqrt a$，由 (S1) 得 (S8)。

因此单边条件可用来瞄准 $D p+D'q=N$ 的素数余因子混合。若目标是 $p+q=N$，两端都在 $D=D'=1$，沿上面使用的固定内窗时全部被低度截断删去。低度端允许任意自适应测试时已经有确定失配，必须额外利用目标测试的结构，不能把 (S6) 的结论转述成二元哥德巴赫结论。
