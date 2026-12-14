# M51 · 同时抹去低阶单位与有理方向

[推过] 设 $0<\delta<1/4$ 固定，$L=\log X$。取二的幂 $m\ge4$，整数 $V,R\ge1$，满足
$$
 R\le c_\delta L,\qquad m V R\le c_\delta L^2 .
$$
$c_\delta>0$ 充分小。对充分大的 $X$，有 $\gg_\delta X/L^2$ 个素数 $P\in[X,2X]$ 使 $N=mP$ 具备下列性质。

* 模 $N$ 的 2-Sylow 子群有 $m$ 个单位，里面没有一对素数加成 $N$。任何表示 $p+q=N$ 中，两端的乘法阶共用一个至少为 $X^\delta$ 的奇素因子。
* 对任何这样的表示，**同时**有
$$
 \min_{1\le v\le V,\ a\in\mathbb Z}|vp-aP|>R.
$$
因此 $u,w\ge0,\ 1\le u+w\le V$ 时 $|up-wq|>R$，取 $v=u+w,\ a=mw$ 即可。

例如 $m=4$ 可以令 $V,R$ 都与 $\log X$ 同阶。专攻乘法阶则取 $V=R=1$，让 $m$ 与 $\log^2 X$ 同阶。下面的平均只在造候选时用，两个结论落在同一个 $N$ 上。

## 先选奇因子

按 $P\equiv3\bmod4$ 筛 $J=(P-1)/2$，要求 $J$ 无小于 $X^\delta$ 的奇素因子。奇平方自由 $d\mid J$ 对应模 $4d$ 的一个既约类，相对于 $P\equiv3\bmod4$ 的局部密度是 $1/\varphi(d)$。用 [Bombieri–Vinogradov](https://arxiv.org/pdf/math/0412220#page=13) 至 $D_0=X^{1/2}/\log^C X$，取 $d\le D_0/4$。由 [线性筛下界，定理 2](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)，$\log(D_0/4)/\log(X^\delta)>2$ 且与 2 有固定间隔，留下 $\gg_\delta X/L^2$ 个 $P$。

表示中素数不能是 $2$ 或 $P$。中国剩余定理给模 $N$ 的 2-Sylow 子群正好是 $\bmod\,P$ 取 $\pm1$ 的单位，大小 $2\varphi(m)=m$。两端在模 $P$ 下互为负数，模 $m$ 下的单位阶均为二次幂，故两阶的奇部相同。一旦排除 $p\equiv\pm1\bmod P$，奇部是 $J$ 的大于 1 的因子。下面一次性排掉更大区域。

## 在有理方向计失败的代价

若有越界者，交换两端使 $vp=aP+r$，其中 $1\le r\le R$。零余数会迫使 $p=P$。除去 $v,r$ 的公因子时 $a$ 也被同除，因为 $P>V$。现在 $(v,r)=(v,a)=1$，写 $d=mv-a$，有
$$
 0\le a<mv,\qquad vq=dP-r .
$$
在 $a,d>0$ 且 $d\ne r$ 时，$P$ 被钉在模 $v$ 的一个类，长度 $O(X/v)$。四项
$$
 P,\quad P-1,\quad aP+r,\quad dP-r
$$
不能有不整除 $2v$ 且低于 $X^\eta$ 的素因子，其中 $\eta>0$ 充分小并低于 $\delta$。后两项的素商至少 $(X-R)/V$。

记 $H(t)=\prod_{\ell\mid t,\ \ell>2,\ \ell\ {\rm prime}}(1-1/\ell)^{-4}$，仅对正整数定义。除去整除 $2vadr(a+r)(d-r)$ 的素数，四根 $0,1,-r/a,r/d$ 互异。后两根碰撞会有 $\ell\mid rmv$，而 $m$ 是二次幂。由 [筛法基本引理，Lemma 17](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)，每组损失至多
$$
 C_\delta\frac{X}{v L^4}\ H(v) H(a)H(d)H(r)H(a+r)H(|d-r|).
$$
具体可忽略 $\ell\le5$ 和所有异常素数，只筛其余四根。取水平 $X^{1/3}$ 和足够小的固定 $\eta$，模数 $e$ 的舍入费至多 $4^{\omega(e)}$，总费 $X^{1/3+o(1)}$ 在 $v\ll L^2$ 时吸收。异常素数处删去局部因子的上浮由 $H$ 支付，常数吸收 $\ell\le5$。

对任意固定 $j$，$\sum_{t\le Y}H(t)^j\ll_jY$，展开后用 $\prod_{\ell>2}(1+((1-1/\ell)^{-4j}-1)/\ell)<\infty$。固定 $v$，令 $A=mv$，在 $a<A,r\le R$ 上用五项 Hölder。$a,d,r$ 三项的五次和都为 $O(AR)$。另两项每个值重数至多 $2\min(A,R)$，值域长至多 $A+R$，五次和仍为 $O(AR)$。所以总损失
$$
 \ll_\delta X L^{-4} \sum_{v\le V} H(v)mR
 \ll_\delta m V R X/L^4 .
$$

## 两个退化面

* $d=r$ 时 $v\mid P-1$。因 $v\ll L^2$ 且 $J$ 为奇、每个素因子都大于 $V$，只能有 $v=1,2$。$q=r(P-1)/v$ 为素只可能 $v=2,r=1$。筛 $P,P-1,(2m-1)P+1$ 三根，代价 $\ll XH(2m-1)/L^3=o(X/L^2)$。
* $a=0$ 时 $v=1,r=p$ 为素数。筛 $P,P-1,mP-r$，代价 $\ll XH(r)H(|m-r|)/L^3$。$m\ne r$，$H(r)$ 有界。若 $R\ge\sqrt m$，把 $H(|m-r|)$ 展成 $\sum_{e\mid m-r}h(e)$，$h$ 支撑在奇平方自由数且 $h(e)\ll_\epsilon e^{-1+\epsilon}$。$e\le\sqrt R$ 用 [Brun–Titchmarsh](https://www.numdam.org/item/10.5802/jtnb.1024.pdf#page=6) 估 $r\equiv m\bmod e$ 的素数，$\sum h(e)/\varphi(e)$ 有界。大 $e$ 对每个 $r$ 只费 $R^{-1/2+o(1)}$，因为 $|m-r|\le R^2+R$。总和 $\ll R/\log(2R)$。若 $R<\sqrt m$，可直接用 $\sum_{1\le t\le Y}H(t)^2\ll Y$ 的短区间版本 $\sum_{m-R\le t<m}H(t)^2\ll R+m^{o(1)}$，将同一展开中每个 $e\le m$ 的次数上界写成 $R/e+1$ 即得。总和 $\ll R+m^{o(1)}$。因此端点代价 $\ll_\delta (R+L^{o(1)})X/L^3$。

取 $c_\delta$ 充分小可同时支付。事实上端点用展开直接数全体 $1\le r\le R$ 就能在两段统一得到 $O(R+(m+R)^{o(1)})$。保留素数版是因为它还允许在 $R\ge\sqrt m$ 时将第一项预算改为 $R\le c_\delta L\log L$，第二项仍照旧。

## 这条线能向反例推进到哪一步

一个固定 $v$ 上要打掉全部模 $P$ 的余数，$R$ 取到 $(P-1)/2$ 就够。多个 $v$ 合起来，鸽巢保证每个 $p$ 有某个 $1\le v\le V$ 使 $\|vp/P\|\le1/(V+1)$。所以 $R\ge\lfloor P/(V+1)\rfloor$ 也是全反例的充分门槛。上面给的是 $mVR$ 的对数平方预算，离 $mP$ 的线性尺度还有缺口。**下一变异**把方向选成一个集合，让 $vp\bmod P$ 的小余数事件高度重合于需要付费的坏素数 $P$，同时在每个固定 $P$ 上覆盖大量不同的 $p$。这两个重合量的取平均顺序相反。
