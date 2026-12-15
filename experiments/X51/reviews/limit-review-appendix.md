# [B] X51 · 附录：指数因子的全局锐界与全部系数的积分式

[推过] 沿用 [两侧全阶展开](limit-review-tail.md) 的 $\phi,A,B,h,\beta,b_{2j+1}$。有
$$
 \boxed{\quad e^{2x^{3/2}/3}h(x)\text{ 在 }[0,\infty)
          \text{ 上严格递减，由 }h(0)\text{ 降至 }1/2 .\quad}
$$
特别地，每个 $x>0$ 满足
$$
 \tfrac12 e^{-2x^{3/2}/3}<F(x)< h(0)e^{-2x^{3/2}/3}.
$$
两常数均最佳，且前稿 (1) 的首修正 $b_1>0$。以下证明同时给出所有 $b_{2j+1}$ 的积分式。只用前稿的复分析结论。

## 1　把扇区的射线移到真实等位线

置 $a=\sqrt{-\beta}>0$，写 $\phi=P+iQ$。按前稿 (4)，对每个 $y>0$ 有唯一 $X(y)<\beta$ 满足 $Q(X(y)+iy)=0$。和前稿正整数层的证明一样，$X(y)\to\beta$ 当 $y\downarrow0$，而且沿此弧 $P$ 严格递增。由 $\phi(z)=-\tfrac23z^{3/2}+O(1)$ 在远离负轴的闭子角内成立，对两条辐角 $2\pi/3\pm\delta$ 的射线比较 $Q$ 的符号，知其无穷端辐角趋 $2\pi/3$，$P\to+\infty$。

定义第一象限的弧 $w(t)$ 由
$$
 w(t)^2=X(y)+iy,\quad \phi(w(t)^2)=t>0,
 \quad w(t)=r(t)+i\,b(t).
$$
因此 $w(0)=ia$ 按连续性定义，且
$$
 b(t)^2=\frac{|X(y)+iy|-X(y)}2>a^2.
$$
近起点 $\phi'(\beta)=0,\ \phi''(\beta)<0$，故 $|w'(t)|=O(t^{-1/2})$。远端 $w(t)\sim e^{i\pi/3}(3t/2)^{1/3}$，$w'(t)=O(t^{-2/3})$，后者由前稿的闭子角估计和 Cauchy 微分得到。

将前稿四片函数 $D$ 延伸到整张分割平面。在第一象限，$Q(v^2)<0$ 用 $B(v)$，$Q(v^2)>0$ 用 $A(v^2)+\tfrac23v^3$。前稿 §3 证明对任意上半平面内 $Q>0$ 的点都有 $h\notin[-1,1]$。所以这个延伸合法，在实轴 $z<\beta$ 上也照旧反射。其余象限按 $D(\bar v)=\overline{D(v)}$ 和 $D(-v)=-D(v)$ 定义。割线为 $[-ia,ia]$ 和上述弧的四个对称副本。各端点处 $D$ 有界。圆周趋于无穷时 $D=O(1/|v|)$ 一致成立。确实，前稿 §4 在避开原接缝的角内已给此界；在接缝附近可另选角度，而且两片的差在 $\arg v$ 接近 $\pi/3$ 时指数小。这也处理了现在移动的弧。

## 2　对数和反双曲余弦的跳跃

对 $0\le s\le a$、$t>0$，记
$$
 L(s)=\log(2h(-s^2)),\qquad
 W(t)=\log\frac{2}{1+\sqrt{1-e^{-2t}}}.
$$
则 $L(a)=W(0)=\log2$，$L'(s)>0$ 对 $0<s<a$，且 $L'(s)=O(s)$ 当 $s\downarrow0$。$W$ 严格递减，并令
$$
 dM(t)=-W'(t)\,dt=\left(\frac1{\sqrt{1-e^{-2t}}}-1\right)dt,
 \qquad dN(s)=L'(s)\,ds .
$$
两者均为有限正测度。$M$ 在无穷端指数衰减。

沿中线由下向上，$D$ 的左边值减右边值为 $-2L(s)$，这里 $L$ 偶延拓。沿 $w(t)$ 由内向外，左减右为 $-W(t)$，由前稿 (6) 直接代入 $h(w(t)^2)=e^t$。对实数 $v>0$，在各片上用 Cauchy 公式，外圆趋于无穷时消失，中线与四条弧合起来给
$$
 \frac\pi2 B(v)=
     v\int_0^a\frac{L(s)}{v^2+s^2}\,ds+
     \operatorname{Im}\int_0^\infty W(t)\frac{v w'(t)}{v^2-w(t)^2}\,dt. \tag{1}
$$
具体地，中线贡献 $4iv\int L/(v^2+s^2)$，第一象限弧及其关于原点的对称弧贡献 $2v\int Ww'/(v^2-w^2)$，其余两弧贡献后一量的负共轭，最后除以 $2\pi i$。端点小圆因有界不贡献。

令 $\Theta_v(w)=\tfrac12\operatorname{Im}(\log(v+w)-\log(v-w))$，取主支。对弧上点它有界，$\Theta_v(ia)=\arctan(a/v)$。两项分部积分后，边界的 $\log2$ 贡献精确相消，得
$$
 \frac\pi2 B(v)=
  \int_0^\infty\Theta_v(w(t))\,dM(t)
       -\int_0^a\arctan(s/v)\,dN(s). \tag{2}
$$

## 3　由零点斜率抵消到全轴严格下降

写
$$
 K_v(w)=\operatorname{Im}\frac{w}{v^2-w^2}
       =\frac b2\left(\frac1{(v-r)^2+b^2}+\frac1{(v+r)^2+b^2}\right)
       \qquad(w=r+ib,\ b>0).
$$
由 (2) 得
$$
 -\frac\pi2 B'(v)=\int K_v(w(t))\,dM(t)
                         -\int K_v(is)\,dN(s). \tag{3}
$$
$K_v(w(t))\le 1/a$，$K_v(is)\le1/s$，后者对 $N$ 可积。取 $v\downarrow0$，因 $B(v)=\log(2h(v^2))+\tfrac23v^3$ 在 0 处导数为零，
$$
 \int K_0(w(t))\,dM(t)=\int K_0(is)\,dN(s)>0. \tag{4}
$$
但对 $v>0$，有
$$
 \frac{K_v(w)}{K_0(w)}
   =\frac{|w|^2(v^2+|w|^2)}{(v^2+|w|^2)^2-4v^2r^2}
   \ge\frac{|w|^2}{v^2+|w|^2}
   >\frac{a^2}{v^2+a^2}
   >\frac{s^2}{v^2+s^2}=\frac{K_v(is)}{K_0(is)}
$$
对弧上 $t>0$ 及 $0<s<a$ 成立。由 (3)–(4)，$B'(v)<0$。再用 $B(v)\to0$ 得所称最优常数。

## 4　系数

比较 (3) 与前稿全阶展开的导数，逐项得
$$
 \boxed{\displaystyle
 b_{2j+1}=\frac{2}{(2j+1)\pi}
  \left(\int\operatorname{Im}(w(t)^{2j+1})\,dM(t)
                -(-1)^j\int s^{2j+1}\,dN(s)\right).}
$$
任意有限阶截断都可直接用 $w/(v^2-w^2)$ 的几何展开。余项含 $v^2/|v^2-w^2|$，弧上它不超过 $1+|w|^2/a^2$，因为 $|v\pm w|\ge a$。其余有限次幂对 $M$ 全部可积。中线的展开在大 $v$ 时一致。

特别地，
$$
 \frac\pi2 b_1=
 \int |w(t)|^2 K_0(w(t))\,dM(t)
        -\int s^2 K_0(is)\,dN(s)>0
$$
由 (4) 和两侧半径严格分离得出。这给出了远右端首修正的符号及积分值，未对高阶系数预设符号。

