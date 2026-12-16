# X109 · 一条射线的指数衰减迫使两侧各有线性多个互异根

[B] [推过] **成立，按互异根数，上下半平面分别成立。** 设非零整函数 R 的指数型至多 $\sigma<1$。有 $c,\eta>0$ 仅依赖 $\sigma$，对每个充分大的 T，$e^z+R(z)$ 在 $|z|<T,\ \pm\Im z>\eta T$ 的两块区域各有至少 $cT$ 个不同的根。开始适用的 T 可依赖 R。

## 两个半径的 Carleman 公式相减

令 $F=1+e^{-z}R$，$A=F'/F$。F 和 $F'\not\equiv0$ 都是型至多 2 的整函数。A 的极点正好是所求根，每个都为简单极点。Cauchy 估计给
$$
 \log |A(x)|\le-\delta x\quad(x\gg_R1),\qquad \delta=(1-\sigma)/2 .
$$
另一侧用 [Goldberg–Ostrovskii 第三章 §3 定理 3.1](https://www.math.purdue.edu/~eremenko/dvi/GOmainfile.pdf#page=116) 的角域对数导数引理。对上半平面 $k=1$，F 有限阶，故[第一章 §5 的边界项](https://www.math.purdue.edu/~eremenko/dvi/GOmainfile.pdf#page=36) 有界，单调收敛给
$$
       \int_1^\infty x^{-2}\log^+|A(-x)|\,dx<\infty .
$$

固定 $0<a<1/2$，令 $D(r)=(r^{-2}-T^{-2})_+-(r^{-2}-(aT)^{-2})_+$，$K(z)=(\Im z)_+D(|z|)$，在零点连续延拓。对 A 作 [Carleman 公式](https://www.math.purdue.edu/~eremenko/dvi/GOmainfile.pdf#page=21) 在 T 和 $aT$ 的差，得
$$
 \sum_{\text{极点}}K-\sum_{\text{零点}}K
 =-\frac{1}{2\pi}\int_0^T D(x)\log|A(x)A(-x)|\,dx+O(1).
$$
这里的零点按 A 的重数计。为看清常数，直接将 $\Delta\log|A|$ 与 K 配对。K 在内盘上半部是 y 的常数倍，原点无内圈项。$\Delta K$ 的实轴线密度为 D，半径 $s=T,aT$ 的上半圆线密度依次为 $\pm 2\sin\theta/s^2$。边界上的对数奇点可积，挖去小圆取极限即得。对 $G=F,F'$，型界和 Jensen 公式给充分大 s 时 $\int|\log|G(se^{i\theta})||\,d\theta\le C s$，C 绝对，故两个圆项是绝对常数阶。Jensen 同样给 $n_F(T)\le C T$。

$0\le D(x)\le x^{-2}$，且逐点趋零，所以上述负实轴的正部费用为 $o(1)$，原点附近也因 D 在固定段上为 $O_a(T^{-2})$ 而无碍。用 $\int_0^T xD(x)\,dx=\log(1/a)$ 得
$$
 \sum_{\text{极点}}K\ge \frac{\delta}{2\pi}\log(1/a)-C-o(1).
$$
先取 a 使右端最终超过 2。因 $K\le (\Im z)_+/(aT)^2$，取 $\eta$ 使 $C\eta/a^2<1$，近轴极点的总权少于 1。其余每点 $K\le1/(aT)$，得到所求。下半面反射即可。

## 边界与用途

* $R=e^{-M+\sigma z}$ 的根全在 $\Re z=-M/(1-\sigma)$，排除了统一起始尺度。$R=e^{\sigma z}$ 说明 $\sigma\uparrow1$ 时密度下界不能统一。$\sigma=1$ 取 $R=e^z$ 完全无根。
* 互异不能加强为单根。$(e^{z/2}+e^{-z/6})^2=e^z+2e^{z/3}+e^{-z/3}$ 的根全为二重。
* [Heittokangas–Wen 定理 2.1](https://arxiv.org/pdf/1905.08919#page=4) 对有限指数多项式给临界射线附近更细的渐近数，未覆盖任意低型整函数 R。这里直接复用两条经典定理。值得留作工具的是更宽的输入条件，任一非恒定有限指数型整函数 F 若 $F'/F$ 在某射线上指数衰减，就能在该射线所定直线两旁强迫远轴互异根。常数只看型上界和衰减率。若 R 随尺度变动，还要给统一的起始尺度控制。
