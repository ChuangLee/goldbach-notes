# 首周期的精确耗能与尾部的双参数互换

2026-12-16 [B] X86。[推过]。输入为奇狄利克雷特征、函数方程和 Dirichlet GRH。首周期算术极限本身无须 GRH。Suzuki 在 [式 (1.7)–(1.11)](https://arxiv.org/pdf/1204.1827#page=4) 和定理 2.2 使用完成 ζ 函数的移位商作为内函数。[Gou–Wang–Xu](https://arxiv.org/pdf/2611.18825#page=2) 假设特征族的 2/2 比值平均，在实部和高度一致的区域获得幂节省，用于哥德巴赫。这里仅从同一个输入的输出能量开始。

## 1　信号与算术

令 $Q>2,\ L=\log Q$，奇特征取模 Q 的全部奇特征，期望写 $\mathbf E_-$。每个 $\chi$ 由模 $q\mid Q$ 的本原 $\chi^*$ 诱导。对固定 $k>0$，用 $d=k/(2L)$，在 $\Re s>0$ 写
\[
 U_{\chi,k}(s)=
    \left(\frac\pi Q\right)^d
    \frac{\Gamma((3/2+s-d)/2)}{\Gamma((3/2+s+d)/2)}
    \frac{L(1/2+s-d,\chi)}{L(1/2+s+d,\chi)} .
\]
这里 L 有参数时记 L 函数。只讨论 Q 足够大使 $d<1/2$。若 $\chi$ 本原，这是完成函数之比。取
$\Xi(z,\chi)=(q/\pi)^{(z+1)/2}\Gamma((z+1)/2)L(z,\chi)$。
函数方程给 $|\Xi(1/2-x+it,\chi)|=|\Xi(1/2+x+it,\chi)|$。由 GRH 和一阶整函数的 Hadamard 分解，$|U_{\chi,k}(s)|\le1$，在 $\Re s=0$ 为一。具体地，固定 t，完成函数对 x 的模为偶函数。取关于临界线的坐标，Hadamard 分解中每个零点因子在实部 x 上的模比只含
$\sqrt{x^2+(t-\gamma)^2}$，正则化因子的模与 x 无关。余下一次指数的实部线性系数由偶性为零。比较 $x=\Re s\pm d$ 即得。

一般情形写 $U_{\chi,k}=U^*_{\chi,k} V_{\chi,k}$，星号表示 Q 换 q，$\chi$ 换 $\chi^*$，但 d 仍按外部 L 取。则
\[
 V_{\chi,k}(s)=
  (q/Q)^d\prod_{p\mid Q,\ p\nmid q}
        \frac{1-\chi^*(p)p^{-1/2-s+d}}{1-\chi^*(p)p^{-1/2-s-d}} .
\]
每个商最大模至多
$(1+p^{-1/2+d})/(1+p^{-1/2-d})\le p^d$，故仍收缩。并且在 $\Re s\ge0$ 上
\[
  V_{\chi,k}(s)=(q/Q)^d(1+o_k(1)),\qquad
  \mathbf E_- |V_{\chi,k}(s)-1|=o_k(1)                              \tag{1}
\]
一致成立。第一式因对数误差
$\ll_k d\sum_{p\mid Q}(\log p)/\sqrt p=o(1)$，
可按 $p\le L$ 与大于 L 分开。第二式用
$\mathbf E_-\log(Q/q)\ll\sum_{p\mid Q}\log p/(p-1)\ll\log(2L)$。
确实，在全体模 Q 特征中，若 $p^a\parallel Q$，局部导子指数至多 $a-j$ 的比例为 $\varphi(p^{a-j})/\varphi(p^a)$，奇特征中至多乘二。累加并在 $p=L^2$ 分开即可。

固定 $f\in C_c^\infty((0,\infty))$，$\|f\|_2=1$。以 $\widehat f(s)=\int_0^\infty f(t)e^{-st}dt$，令输出 $Y_{\chi,k}$ 的 Laplace 变换为 $U_{\chi,k}\widehat f$。由半平面 Hardy 等距，它支撑在非负时间，总平方能量至多一。定义
\[
   \nu_{Q,k}(A)=\mathbf E_-\int_{t/L\in A}|Y_{\chi,k}(t)|^2\,dt .
\]
由 (1) 其总质量趋于一。可对任一固定 k 换用星号传递，输出平均平方差 $o_k(1)$，相应测度总变差 $o_k(1)$。

在任意有限时段有精确算术式
\[
 Y_{\chi,k}(t)=\left(\frac\pi Q\right)^d
   \sum_{n\le e^t}\chi(n)c_d(n)(g_d*f)(t-\log n),\qquad
 c_d(n)=n^{-1/2+d}\prod_{p\mid n}(1-p^{-2d}),
\]
\[
 g_d(x)=\frac2{\Gamma(d)}1_{x>0}
          e^{-(3/2-d)x}(1-e^{-2x})^{d-1}.                            \tag{2}
\]
从 $\Re s>1/2+d$ 的绝对级数及 Beta 积分可见。$g_d$ 非负，总质量趋一，质量集中到零，故 $g_d*f\to f$ 于 $L^2$。对 $n>1$，当 d 趋零时 $c_d(n)/(2d)\to\Lambda(n)/\sqrt n$。首周期 $e^t<Q$ 内，奇特征正交给
\[
 \mathbf E_-\chi(n)\overline{\chi(m)}
       =1_{(nm,Q)=1}(1_{n=m}-1_{n+m=Q}) .                            \tag{3}
\]
由此首周期的非对角项确是同一中心的负配对。在固定 Q 先取 $d\to0$，对非端点行除以 $4d^2$ 即取出素数幂配对。
## 2　每一个单输入检验的精确缺口

对 $0<r\le1$，有
\[
                \nu_{Q,k}([0,r])\longrightarrow e^{-k}\cosh(kr).    \tag{4}
\]
并且对**全部公共输入** $\|f\|_2=1$ 取上确界后，仍有相同极限。输入与特征相互独立，允许依 Q、k 改变形状。特别在首周期末，最优收集比例为 $(1+e^{-2k})/2$。若把 (3) 中的反射项完全删去，极限相同。

证明。先看无 $(n,Q)=1$ 限制的测度 $\sum c_d(n)^2\delta_{\log n/L}$。其参数 $v>k$ 的 Laplace 变换等于
\[
 \prod_p\frac{1-2p^{-1-v/L}+p^{-1-(v+k)/L}}{1-p^{-1-(v-k)/L}}
 =
 \frac{\zeta(1+(v-k)/L)\zeta(1+(v+k)/L)}
      {\zeta(1+v/L)^2}\,(1+o(1))\ \longrightarrow\
       \frac{v^2}{v^2-k^2}.
\]
提取一次项后的因子一致为 $1+O_{k,v}(p^{-2})$，逐个趋一。删去 $p\mid Q$ 只花
$O_{k,v}(L^{-2}\sum_{p\mid Q}(\log p)^2/p)=o(1)$
的对数误差。先加一个固定 $v_0>k$ 的指数阻尼，由非负测度的 Laplace 连续性定理，再在紧区间去掉阻尼。得到的局部极限为
\[
                      \delta_0 + k\sinh(ku)\,du .
\]
经 (2) 的 $g_d*f$ 平滑后，对角项在 $[0,r]$ 的上界趋至 (4) 右侧，因 $\|g_d*f\|_2\le\|g_d\|_1\|f\|_2$。固定 f 时常数时间段可收集 $g_d*f$ 的任意高比例质量，故取 $u\le r-\varepsilon$ 后令 $\varepsilon\downarrow0$ 得匹配下界。若 $r<1$，反射项最终不存在。$r=1$ 时一端至少 $Q/2$。将反射和在这一侧用 Cauchy，只付
\[
 O_k(1)\left(\sum_{Q/2\le n<Q}c_d(n)^2\right)^{1/2}=o(1)
\]
一致成立，因极限在 1 处无原子。这同时说明任意一一配对，只要每对一端在 $[Q/2,Q)$，都给相同极限。

故在任何固定 $k>0$，只用平均收缩性对一份公共输入作检验，即使任意选择该输入，也留有
$\tau_k=(1-e^{-2k})/2>0$
的固定空余。最优归一临界误差趋零才有希望直接用这一不等式读出素数对。此结论不涵盖随特征改变的输入。

## 3　两个正参数交换

置 $\mathcal F_Q(k,v)=\int e^{-v u}\,d\nu_{Q,k}(u)$，其中 $v>0$。换用星号输出后有**精确等式**
\[
 \mathcal F_Q^*(k,v)=
 \mathbf E_-\int_{\mathbb R}
 \left|\frac{\Xi(1/2+(v-k)/(2L)+it,\chi^*)}
              {\Xi(1/2+(v+k)/(2L)+it,\chi^*)}\right|^2
               |\widehat f(v/(2L)+it)|^2 \frac{dt}{2\pi} .           \tag{5}
\]
这是 Plancherel。把 $|\widehat f|^2$ 中的实部改成零，代价 $O_{f,k,v}(1/L)$。此时被积式关于 $k,v$ **完全对称**，因函数方程只改变分子实部。由 (1)，
\[
                   \mathcal F_Q(k,v)-\mathcal F_Q(v,k)=o(1).         \tag{6}
\]
不用所有模数具有相同原始导子。

取任意包含所需参数的可数正数集，要求其中有趋零子列。可抽同一 Q 子列，使每个参数的测度在 $[0,\infty]$ 弱收敛，写作 $\nu_k$。它们在无穷处没有质量。事实上令 $v\downarrow0$ 通过此集，$\mathcal F(v,k)\ge e^{-v}$ 由 (4) 的零时刻原子得到，而 $\mathcal F(k,v)$ 趋于有限部分的质量。又由 (4) 的开区间极限，$\nu_k$ 在 $[0,1)$ 限制为
$e^{-k}(\delta_0+k\sinh(ku)du)$。**此处先允许右侧逼近 1 的质量在 1 聚集**。记 $R_k$ 为 $[1,\infty)$ 部分向左移动一单位，它的质量为 $\tau_k$。

归一的参考解是
\[
 R_k^0(dt)=\tau_k k e^{-kt}\,dt,\quad t\ge0,\qquad
 \Delta_k=R_k-R_k^0 .
\]
则 (6) 等价于
\[
         \boxed{\quad
       e^k\int_0^\infty e^{-vt}d\Delta_k(t)
        = e^v\int_0^\infty e^{-kt}d\Delta_v(t).
                     \quad}                                         \tag{7}
\]
确实，令
$D(k,v)=e^{-k}(1+\int_0^1 k\sinh(ku)e^{-vu}du)$，
直接积分得
\[
 D(v,k)-D(k,v)=
         e^{-v}\frac{k\tau_k}{k+v}-e^{-k}\frac{v\tau_v}{k+v}.
\]
$k=v$ 处由连续性。这样从函数方程直接取出一份首周期之后的对称余量。若 $k$ 很大、v 固定，(7) 的右端至多 $2e^v\tau_v$。故相应余项的 Laplace 变换以 $e^{-k}$ 衰减。

## 4　双参数守恒的自由度

令 $0<b<1$，$\varphi$ 是支撑在 $[0,b]$ 的有界实函数且
$\int\varphi=\int t\varphi(t)dt=0$。对每一个 $k>0$ 置
\[
   R_k(dt)=R_k^0(dt)+c e^{-k}\widehat\varphi(k)\varphi(t)dt,\qquad
          \widehat\varphi(k)=\int e^{-kt}\varphi(t)\,dt .
\]
这给出满足 (4)、总质量和所有 (7) 的非负测度族，只须 $|c|$ 足够小。因为在 $k\downarrow0$ 时 $\widehat\varphi(k)=O(k^2)$，$\tau_k k\asymp k^2$。在 $k\to\infty$ 时扰动至多 $O(e^{-k})$，而支撑内参考密度至少 $\tau_k k e^{-kb}$。中间紧段直接比较。(7) 两侧同时等于 $c\widehat\varphi(k)\widehat\varphi(v)$。可取 $\varphi(t)=1_{[0,b]}(1-6t/b+6(t/b)^2)$，使尾密度在右端点 $t=0+$ 的取值发生变化。

这是对指定能量条件的反例。真实输出仍同时满足不同输入之间的内积约束、同一特征各移位之间的乘积约束和 Euler 积。要从总能量再向前，必须保留至少一项此处尚未约束的关系。
## 5　保留所有伯努利阶仍然不够

可以从 (5) 恢复一族比互换更细的正性。设 $w=k+v,\ r=v-k$，零点高度为 $\gamma$，$z_\gamma=2L(t-\gamma)$。逐个特征和高度，(5) 内的比值平方等于
\[
                 \prod_\gamma\frac{z_\gamma^2+r^2}{z_\gamma^2+w^2} . \tag{8}
\]
固定 w 后，这是 $r^2/w^2$ 的概率母函数，成功次数是独立伯努利变量之和，成功概率 $w^2/(z_\gamma^2+w^2)$。因概率可和，该次数几乎必然有限。更强地，把它按 $r^{2j}$ 展开，每个系数都是 $w^2$ 的非负 Laplace 变换。事实上分母对应指数随机变量之和的 Laplace 变换，分子是非负系数多项式的极限。若某 $z_\gamma=0$，该项提供 $r^2/w^2$，其中 $1/w^2$ 也是非负测度的 Laplace 变换。无此例外时可先把 (8) 写成
$\prod(1+r^2/z_\gamma^2)/\prod(1+w^2/z_\gamma^2)$。

对参考解及 §4 的反例，直接证出**平均后的每阶非负 Laplace 条件**。参考解总变换为
\[
 F_0=\frac{v^2e^{-k}-k^2e^{-v}}{v^2-k^2}
   =e^{-w/2}\left(\cosh(r/2)+\frac{w^2+r^2}{2wr}\sinh(r/2)\right)
\]
在 $r=0$ 取连续值。$r^{2j}$ 的系数乘 $2^{2j}(2j)!$ 为
\[
        e^{-w/2}\left(1+\frac{w}{4(2j+1)}+\frac{2j}{w}\right).
\]
令 $l_a(t)=a(2\sqrt\pi\,t^{3/2})^{-1}e^{-a^2/(4t)}$，则相对 $w^2$ 的变换为 $e^{-aw}$。对 a 微分及积分，上式对应
\[
        l_{1/2}(t)
        \left(1-\frac1{2(2j+1)}+\frac1{16(2j+1)t}+8jt\right)
             \ge\tfrac12 l_{1/2}(t).
\]
§4 的扰动为 $c e^{-w}\widehat\varphi(k)\widehat\varphi(v)$。同一系数同一倍数对应的有号密度是
\[
            c\int_0^b\int_0^b
                \varphi(x)\varphi(y)(x-y)^{2j}
                 l_{1+(x+y)/2}(t)\,dx\,dy .
\]
因 $b<1$，密度绝对值至多 $2(1+b)|c|\|\varphi\|_1^2l_{1/2}(t)$，对所有 j 一致。故取同一个非零小 c，所有阶仍满足上述非负性。并且 $r^2=w^2$ 时总和一，给出平均概率母函数。这里只要求平均系数具有指定完全单调性。对于一个固定零点组，(8) 还要求同一批 $z_\gamma$ 同时生成所有参数的乘积。下一层检验用真正的酉矩阵逐个实现旋转，见 [ROTATE](ROTATE.md)。
