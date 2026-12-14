# X21 · 用短除数把二阶矩的背景从对数级压到常数级

[B] [推过 · 待复核] 沿用[主稿](research-rows.md)的 $N,I,S,L,W,Q_w,B_w,F_w,h_w,H$。全列版的 $Y_1$ 在 $N$ 为二的幂时与 $L$ 同阶。要从 $P_1$ 里分辨固定常数，就需要相对 $1/L$ 级的单边控制。现在允许给 $w$ 一个预选的[Selberg 平方权](https://arxiv.org/abs/math/0405581)。

### 共同的主项

令 $D=N^{1/500}$。用平方自由 $d\le D,\ (d,N)=1$，取实 $\lambda_1=1,|\lambda_d|\le1$，
$$
 \rho_w=\left(\sum_{d\mid w}\lambda_d\right)^2 .
$$
在 $H$ 上恰为 1。全列版只需 $\lambda_{d>1}=0$。以下估计对这些系数一致。写
$$
 a_\ell=\frac1{\ell-2},\quad b_\ell=2a_\ell+a_\ell^2,\quad
 \beta_\ell=\frac{(1+a_\ell)^2}{\ell+b_\ell}
             =\frac{1+a_\ell}{\ell-1+a_\ell}\qquad(\ell\nmid N),
$$
在与 $N$ 互素的平方自由数上作乘法延拓。记
$$
 \alpha=\frac{\varphi(N)}N\prod_{\ell\nmid N}(1+b_\ell/\ell),\quad
 Z(\lambda)=\sum_{d,e}\lambda_d\lambda_e\beta([d,e]),\quad
 I_q=[N^{1-\theta},bN/z]\cap(aN/q,bN/q].
$$
$|I_q|$ 表实长度。$a,b$ 不带下标时为主稿的区间端点。目标为
$$
 Y_\rho=\frac L X \sum_q |I_q|\,\alpha Z(\lambda)+o(1),\qquad
 M_\rho\ge\frac L X \sum_q |I_q|\,\alpha Z(\lambda)-o(1). \tag{B}
$$

**普通侧**。对 $r=[d,e]$ 计 $r\mid w$。在 $h_w^2$ 展开 $\sum_{k\mid w} b_k$ 和互素指示 $\sum_{l\mid(w,N)}\mu(l)$。直接数倍数的局部平均为 $\alpha\beta(r)$。对 $k\le N$ 的取整误差，每个 $r,q$ 至多 $\tau(N)\sum_{k\le N} b_k=N^{o(1)}$。把主项延到无穷的 $k>N$ 部分用 $[r,k]\ge k$ 和 $\sum b_k/k^{1/2}<\infty$，相对区间长最多 $O(\tau(N)N^{-1/2})$。有 $O(N^\theta D^2)$ 组，$\sum_q|I_q|\ll X$，乘 $L/X$ 后足够。这里和下文的 $q$ 只跑素数。

**交叉侧**。若 $N-qw$ 为素数，自动有 $(w,N)=1$ 且 $q\nmid N$。把 $h_w$ 的正系数和下截为 $\sum_{k\mid w,k\le L^{40}}a_k$，此时 $\rho_w$ 仍是整个非负平方。现在展开 $\rho$。每项在 $I_q$ 里查 $[r,k]\mid w$，等价于素数 $p=N-qw$ 在模 $q[r,k]$ 的单位类 $N$ 上。因为 $q\gg z$ 且 $q>D,L^{40}$，主项是
$$
 \frac{q}{q-1}\frac{|I_q|}{\varphi([r,k])}.
$$
模数至多 $N^{.495+.004} L^{40}$。[最大端点 BV](https://arxiv.org/pdf/math/0412220#page=13) 对其和给任意固定对数节省。每个模数的重数至多除数函数的固定幂，用 Cauchy，配合平凡单模误差 $\ll NL/\varphi(m)$ 和 $\sum_{m\le N}\tau(m)^A/\varphi(m)\ll_A L^{O_A(1)}$ 吸收。两端用实端点取差，素数幂用同一 BV 的素数形式。

补回主项的 $k>L^{40}$，先取绝对值。$r$ 的系数至多 $3^{\omega(r)}$。用 $1_{k>L^{40}}\le k^{1/4}/L^{10}$，对 $\ell\le D$ 的局部上界为 $1+3/(\ell-1)+4a_\ell\ell^{1/4}/(\ell-1)$，对更大素数只保留 1 和最后一项。乘积 $\ll L^3$。同理把 $q/(q-1)$ 换为 1、补回 $q\mid N$ 时误差可忽略，因为 $q\gg z$，且这种 $q$ 只有有界个。因
$$
 \frac1S\prod_{\ell\nmid N}\left(1+\frac{a_\ell}{\ell-1}\right)=\alpha,\qquad
 \frac{(1+a_\ell)/(\ell-1)}{1+a_\ell/(\ell-1)}=\beta_\ell,
$$
每个 $r$ 收到相同的因子 $\alpha\beta(r)$。这给出 (B) 的单边方向。

### 给权选择最小背景

[推过] 取 $g_\ell=\beta_\ell/(1-\beta_\ell)$，延拓如前。记 $G_D=\sum_{d\le D}g_d$，只在上述平方自由互素支撑上求和。标准 Selberg 对角化给出
$$
 \lambda_d=\frac{\mu(d)}{G_D}\prod_{\ell\mid d}(1+g_\ell)
             \sum_{\substack{u\le D/d\\(u,d)=1}}g_u,\qquad Z(\lambda)=1/G_D .
$$
分子绝对值由 $G_D$ 中的 $uv,\ v\mid d$ 覆盖。$g_\ell\ge1/(\ell-1)$，故 $G_D\ge(\varphi(N)/N)\log D$。可先把 $n\le D$ 的 $1/n$ 按根基分组，再容许任意 $N$ 的素因子。另一方面 $\alpha\ll\varphi(N)/N$。因此 (B) 给 $Y_\rho\ll L/\log D=O(1)$。

[灵感] **RFweighted** 对上面的指定权，问 $\limsup(P_\rho-Y_\rho)\le1/10$。若成立，经 (B) 和[主稿 (R)](research-rows.md) 到达 $0.07698$。原始相关的允许误差现在是常数级。代价是 $w$ 上多了 $\lambda_d\lambda_e$，展开后要控制 $[d,e]\mid w$ 上的两素数相关，不能调用无权结论替代。若直接估计居中平方，可略去 (B)。

### 正反两个世界的新操作

[推过] 把局部预测选出的 $\lambda$ 放开。用实际**合数**表给非负质量
$$
 \mu_w=B_w(F_w-h_w)_+^2,\qquad
 E_D=\inf_{\lambda_1=1}\sum_w\mu_w\left(\sum_{d\mid w}\lambda_d\right)^2.
$$
这里 $d$ 仍取同一短支撑，系数允许任意实数。只有这个版本允许自适应。它使用居中单侧平方，故不需要对自适应系数应用 (B)。若 $\limsup E_D\le1/10$，主稿结论保持。反过来，若 $G=o(SX/L^2)$，则 $E_D\ge0.12747-o(1)$。

计算时把常函数 1 在 $L^2(\mu)$ 中投影到 $1_{d\mid w},d>1$ 的张成空间，残差为 $r_w$。于是 $z_w=\mu_w r_w$ 给
$$
 \sum_{\substack{w\in W\\d\mid w}} z_w=0\quad(1<d\le D\text{ 在支撑上}),\qquad
 \sum_w z_w=\sum_{\mu_w>0} z_w^2/\mu_w=E_D .
$$
第一式表示对固定 $d$ 求所有 $w$ 的和。任意满足这些消去条件、支撑在正质量上的有符号表 $z$，都由 Cauchy 给 $E_D\ge(\sum z)^2/\sum(z^2/\mu)$。这提供可交接的下界见证。

**继续拆**。所有短除数都没命中的行上 $r_w=1$。其余行仍可因除数重叠留下正代价。`python3 x/rev/gen/X21/relay.py` 对 $w=2,3,6,7$ 四个单位质量、短除数 $2,3$ 得到 $z=(1/3,1/3,-1/3,1)$。第一笔不可动质量为 1，另一笔为 $1/3$。加入交集 6 就能消除后一笔。接 [M46](../../experiments/M46/RESULTS.md) 的联合整除限制，下一步优先挑**两个短除数首次共同命中的列**。若不可动质量已耗尽预算，直接改读更长的余因子带。

### 下一枚该补哪一个交集

[推过] 让 $U$ 为现有列空间，$v_e=1_{e\mid w}$，$v_e^\perp=v_e-P_Uv_e$。加入列 $e$ 后，最优代价恰好下降
$$
 \Delta(e)=\frac{(\sum_{w:e\mid w}z_w)^2}{\|v_e^\perp\|_{L^2(\mu)}^2}
$$
分母为零时记零。分子由反向见证直接读出，分母扣掉已经解释过的部分。只用原列范数会低估某些重要交集。`relay.py --project FILE` 自动枚举两两最小公倍数和外给候选，报前三项及加入后的精确代价。例如 `{"weights":{"2":1,"3":1,"6":1,"7":1},"divisors":[2,3]}` 选 6，代价从 $4/3$ 降到 1。

[推过] 这一动作可以跨过 $D$。只要新增 $e$ 有一个素因子 $\le z$，它就不会命中 $H$，主稿 (R) 仍然适用。对任意给定小素数集，允许它们的全部非空交集后，常函数的残差恰是“未被任何一枚命中”的指示。理由是容斥给出命中并集，列空间在未命中行恒为零。故**全交集极限等于粗余因子的正超额平方**。若对所有 $\ell\le z$ 完成闭包，无解子列必须有
$$
 \sum_{\substack{w\in W\\P^-(w)>z}} B_w (F_w-1)_+^2\ge 0.12747-o(1).
$$
非互素列 $F_w=0$，其余粗列上 $h_w=1+O(1/z)$，由 $F_w\ll L,\sum B_w\ll L$ 可替换。反方向，若上极限至多 $1/10$，仍得同一正下界。这个压缩只针对自适应居中读数。原始块的 BV 计算仍保留 $D=N^{1/500}$。有限表上的候选若要用于 (R)，需另核每个新增列在 $H$ 上消失。
