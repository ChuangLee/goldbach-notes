# X83　移动谱只付任一侧的熵

2026-12-16 [B]。推过。加强 [SHARP.md](SHARP.md) (8) 和 [ASYMMETRIC.md](ASYMMETRIC.md) A1。此处不要求后验分裂最优，只需 $p_n,q_n$ 为同一信息流下有限概率单纯形中的两个鞅。任意 $u_n=u_0 2^{-n}$ 都有
\[
 \sum_{n\ge0} E\,\mathcal B_{u_n}(p_n,q_n)
 \lesssim 1+\min\!\left(\sum_{n\ge0} E D(p_n\|p_{n-1}),
                         \sum_{n\ge0} E D(q_n\|q_{n-1})\right),       \tag{S1}
\]
其中
\[
 \mathcal B_u(p,q)=\sum_{\lambda}\min(u,\lambda^2/u),\qquad
 \lambda=\mathrm{sing.val.}(\sqrt Q V\sqrt P)^2.
\]
将 $(p_n,q_n)$ 换成 $(p_n,q_{n-1})$ 结论也成立。右端用任一侧总熵，写到最小值只为强调对称。

## S2　每行单独的残差

令 $K=VPV^*$，$R(p,q,u)=K(I+QK/u)^{-1}$，$r_i=R_{ii}$。等价地
\[
 R=V\sqrt P(I+\sqrt P V^* Q V\sqrt P/u)^{-1}\sqrt P V^* .
\]
对 $q$ 也允许非负次概率。$0\preceq R\preceq K$，$0\le r_i\le1$，$\sqrt Q R\sqrt Q\preceq uI$，且 $RQR\preceq uR$。固定 $q,u$ 时 $R$ 对 $p$ 在 Loewner 序下凹，由以下对任意 $x$ 的最小二乘式即见。
\[
 x^* R x = \min_z \big\{ (x-\sqrt Q z)^*K(x-\sqrt Q z)+u \|z\|^2\big\}.
\]
固定 $p$ 时 $R$ 随 $u$ 单调递增，随 $q$ 逐项递增而在矩阵序下递减。

定义
\[
 h(x)=x-x^2/4,\qquad \mathcal T_u(p,q)=\sum_i q_i h(r_i).
\]
这是区间 $[0,1]$ 中的量，$1/2\le h'\le1$ 于所用区间。上一层 $(p,q)=(p_{n-1},q_{n-1})$ 的尺度为 $2u=2u_n$，当前 $(p',q')=(p_n,q_n)$。按 $p\to p'$、$2u\to u$、$q\to q'$ 依次更新。记起点行残差为 $r^0$，第二步结束时为 $r^1$。

## S3　两步下降

条件于起点，$E R(p',q,2u)\preceq R(p,q,2u)$。固定 $p',q$ 下降尺度，迹下降为
\[
 \sum_i q_i(R(p',q,2u)-R(p',q,u))_{ii}
 =\sum_{\lambda}\frac{u\lambda^2}{(u+\lambda)(2u+\lambda)}
 \ge \tfrac16\mathcal B_u(p',q).
\]
故由 $h$ 的精确二阶展开，
\[
 E\sum_i q_i(h(r_i^1)-h(r_i^0))
 \le -\tfrac1{12}E\mathcal B_u(p',q)
      -\tfrac14 E\sum_i q_i(r_i^1-r_i^0)^2.                       \tag{S3}
\]
接着先换外权。$\sum (q_i'-q_i)h(r_i^0)$ 的条件期望为零。其余项用
\[
 |q_i'-q_i|\,|r_i^1-r_i^0|
 \le \tfrac18 q_i(r_i^1-r_i^0)^2+C(\sqrt{q_i'}-\sqrt{q_i})^2 .
\]
由 $q'_i-q_i=2\sqrt{q_i}(\sqrt{q'_i}-\sqrt{q_i})+(\sqrt{q'_i}-\sqrt{q_i})^2$ 即见。此费用由 (S3) 的第二项和 $CD(q'\|q)$ 支付。

## S4　改变残差所用的权

令 $\tilde q=\min(q,q')$ 逐坐标取小者，写 $R=R(p',q,u)$，$\tilde R=R(p',\tilde q,u)$，则
$R(p',q',u)\preceq \tilde R$ 且 $\tilde R\succeq R$。记 $d_i=(\tilde R-R)_{ii}\in[0,1]$。故
\[
 \begin{split}
 \sum_i q'_i\left(h(R(p',q',u)_{ii})-h(r_i^1)\right)
 &\le\sum_i q'_i d_i\\
 &\le 2\sum_i \tilde q_i d_i +2\sum_i(\sqrt{q_i'}-\sqrt{q_i})^2 .
 \end{split}
\]
精确逆矩阵恒等式 $\tilde R-R=\tilde R(Q-\tilde Q)R/u$ 给
\[
 \begin{split}
 \sum_i\tilde q_i d_i
 &\le \sum_{ij}\tilde q_i(q_j-\tilde q_j)|\tilde R_{ij}R_{ij}|/u\\
 &\le \epsilon \sum_{ij}q_i q_j R_{ij}^2/u
     +\frac{1}{4\epsilon}
       \sum_{j:q_j>0}\frac{(q_j-\tilde q_j)^2}{q_j}
           \left(\sum_i\tilde q_i\tilde R_{ij}^2/u\right)\\
 &\le\epsilon\mathcal B_u(p',q)+C_\epsilon D(q'\|q).
 \end{split}
\]
末行使用 $\sum q_i q_j R_{ij}^2/u=\sum u\lambda^2/(u+\lambda)^2$、$\tilde R\tilde Q\tilde R/u\preceq\tilde R$ 以及 $(q_j-\tilde q_j)^2/q_j\le4(\sqrt{q_j}-\sqrt{q'_j})^2$。所以取 $\epsilon=1/48$，由 (S3) 保留 $1/24$ 的谱下降。望远镜得到错位谱和至多 $C(1+\sum E D(q'\|q))$。

## S5　同步、转置、错位

奇异值逐项函数 $x\mapsto\min(\sqrt u,x^2/\sqrt u)$ 在非负轴 2-Lipschitz，平方和为 $\mathcal B_u$。于是
\[
 \mathcal B_u(p',q')\le 2\mathcal B_u(p',q)+8D(q'\|q).
\]
这给同步版本的 $q$ 侧界。转置 $V$ 交换两侧，即得同步的 $p$ 侧界。欲回到错位的 $p$ 侧界，改用 $\mathcal B_u(p',q)\le 2\mathcal B_u(p,q)+8 D(p'\|p)$；同步起点序列按尺度整体平移一次仍可用，初项至多一。故 (S1) 全部成立。
