# X83　两侧字母表不同时，行侧较大的一半域达到乘积

2026-12-16 [B]。推过。沿用 [SHARP.md](SHARP.md) 的记号与公式编号，取 [CONVEX.md](CONVEX.md) 的后验分裂。写
\[
 H=\log(2B),\quad D=\log(2m),\quad H\le D,\quad
 c=\sqrt{H/D},\quad a=c^2 .
\]
有
\[
 E\sup_F\sum_i g_i Z_i(F)\ \lesssim\ \sqrt{s H D}.
\]
取常数坐标平移后绝对值同阶。$B=1$ 时原单边期望为零。由 [LOWER.md](LOWER.md) 的 L1，$B\ge2$ 时加上平凡 $s$ 截断，以上界所给的量级为最坏情况下的真实大小。以下只列替换证明中的步骤。

## A1　分别凹的谱势

仍用 $\Phi_u(M)=\sum u\lambda/(u+\lambda)$，$M=\sqrt QV\sqrt P$。对 $p,q$ 分别凹。确实 SHARP 第 3 节对 $R$ 的变分公式中，固定 $p,R$ 时为 $q$ 的仿射式，取下确界即凹。转置同理。

有绝对常数满足
\[
 \left|\Phi_u(p',q')-\Phi_u(p',q)-\Phi_u(p,q')+\Phi_u(p,q)\right|
 \le 4\sqrt{h_p h_q},\qquad h_p=\|\sqrt{p'}-\sqrt p\|_2^2 .
\]
证明。以 $x=\sqrt p$、$y=\sqrt q$ 作独立线段插值，范数均至多一。写 $M(x,y)=\operatorname{diag}(y)V\operatorname{diag}(x)$。其两个方向导数的 HS 范数至多 $\sqrt{h_p}$、$\sqrt{h_q}$，混合导数至多 $\sqrt{h_p h_q}$。$\nabla_M\Phi_u=2M(I+M^*M/u)^{-2}$ 的 HS 范数至多二，且这一梯度在 HS 范数下为 2-Lipschitz。后一事实可对实对称扩张 $\left(\begin{smallmatrix}0&M\\M^*&0\end{smallmatrix}\right)$ 用标量函数 $f(x)=2x/(1+x^2/u)^2$。其导数绝对值至多二。对两个对称矩阵，分别取左右特征基，在混合基下按每对特征值应用标量 Lipschitz 界，再求平方和。扩张的两个非零块抵消同一倍数。链式法给混合导数至多 $4\sqrt{h_ph_q}$，积分即得。

对两个单边增量先条件期望，分别凹给非正。交叉项由 Cauchy 和 (9) 支付，故
\[
 \sum_{n\ge0}E\sum_\lambda\min\{At_n,\lambda^2/(At_n)\}
 \lesssim 1+\sqrt{HD}\lesssim \sqrt{HD}=:\Gamma
 \qquad(A>0).
\]
错位矩阵 $\widehat M_n=\sqrt{Q_{n-1}}V\sqrt{P_n}$ 应与 $M_{n-1}$ 比较，按奇异值 2-Lipschitz 的平方费用只付 $8h_p$，可和至 $8H$。同步谱的时刻向前移一格把 $A$ 改成 $A/2$，另计 $n=0$ 至多一。因此同样成立。(10) 可用任意 $u_n=A t_n$ 替代所有出现的 $t_n$，右端 $L$ 换成 $\Gamma$。以下用 $u=t/c$。

## A2　不对称分裂

将 CONVEX 中 $\Psi$ 改成
\[
 J(\pi)-t^{-1}J(p(\pi))-(a/t)J(q(\pi))
 -\frac a{2t^2}\|\sqrt{Q_{n-1}}V p(\pi)\|^2 .
\]
故 (4) 不变，(5) 右端 $t^2/a$，(6)、(7) 右端信息的系数改为 $t/a$。两个熵总费用各为 $H,D$ 的上界。给定当前码，$D_0=D(p'\|p)$，$W=V\Delta/\sqrt t$ 仍如前。

预测能量切在 $\lambda=u$。高部由 (5) 每维付 $t/a=u/c$，总量至多 $C\Gamma/c=CD$。低部在 SHARP 第 4 节取 $h=cK\Delta$，$|cK_{j\ell}|\le1$。因为 $\| \sqrt{Q_{n-1}}V e_j\|^2\le1$，有
\[
 b_j=\frac{c^2}t\sum_\ell p_\ell K_{j\ell}^2\le c^2 u/t=c\le1.
\]
对应低部总量至多
\[
 \sum_n E\left[D_0/c +2c\, t^{-1}\sum_{\lambda\le u}\lambda^2\right]
 \lesssim H/c+\Gamma.
\]
换 $q_{n-1}$ 至 $q_n$ 付 $O(D)$，所以预报总量为 $O(D)$。与不分裂比较，$q$ 熵收费 $aD$，二次项收费至多 $O(aD)$，故 $\sum t_n I(F;C_n)\lesssim H$。

## A3　同一步目标权

保留 SHARP §5 的 $R,\eta,D_0,\delta,b$、小档及大增长支付法。谱的所有切口改用 $u=t/c$。各项核对如下。

1. (13) 改为 $t\|v_k^m\|_\infty^2\le c e^{5\eta R}\sigma_k$，更强。中谱迹和至多 $C(1+R)\Gamma$。大 $\sigma$ 行和中部的两个随机失误界都仍成立。低部 (16) 右端多因子 $1/c$，对 $R,n$ 总费用至多 $CH/c$。
2. 索引、原始行与中部两次抽样均完全不改，仍以 $tR$ 为费用系数。其信息总费用至多 $CH$。原始行抽样的直接误差成本至多 $CH$。
3. 高斯噪声方差改为 $u^2/\lambda$，参考方差 $u e^{8\eta R}$。估计误差的 $q$ 权平方和为 $(u^2/t)\#\mathcal H=(u/c)\#\mathcal H$，所以经 $e^{\eta R}$ 加权后的超阈费用至多 $C\Gamma/c$。信息成本乘 $tR$ 后至多
\[
 C cR\,u\sum_{\lambda>u e^{8\eta R}}\log(\lambda/u)
       + C cR e^{-7\eta R} D_0 ,
\]
于是总费用为 $O(c\Gamma+cH)=O(H)$。
4. 因 (7) 系数为 $t/a$，上述所有观测总信息费用变成 $O(H/a)=O(D)$。预报与误差亦至多为 $O(D)$。得 (12) 的目标权能量总和至多 $CD$。

SHARP 第 6 节的交叉项只涉及预报费用和 $q$ 熵，均为 $O(D)$。因此
\[
 \sum_n t_n^{-1}E\|z_n-z_{n-1}\|^2\lesssim sD ,
 \quad\sum_n t_n I(F;C_n)\lesssim H.
\]
加权 Cauchy 即所需。

## A4　方向边界

若 $H>D$，此替换会使低部 $|c K_{j\ell}|\le1$ 和 $b_j\le1$ 同时失去，(13) 所需的上界也变弱。仅有转置谱势的对称性不能交换随机抽取的一端。此前 SHARP 在这个参数域仍可直接使用。
