# X71　同一批点，整条自由能曲线与多个哈密顿量

2026-12-16 [B]　[推过]。独立于 [Bei–Wu 的产品态引理](https://arxiv.org/pdf/2611.03468#page=29)。共用标签的极小极大与局部交换见 [SAMPLING](SAMPLING.md)。高维迹误差借用 [球面三阶矩](DIMENSION.md) 的 (D10)。

## 1　归一化

$N$ 个 $d$ 维系统，$2\le k\le q\le N$，$d\ge2$。给 $L$ 份有序 $k$ 体 Hermitian 作用表 $W^\ell(\mathbf x)$，算子范数至多一，有重合顶点时取零。作用项按给定元组的顺序放回相应的张量因子，其余位置补单位阵。对非空 $A$ 定义
$$
 H_A(\beta)=|A|^{-k}\sum_{\mathbf x\in A^k}\sum_{\ell=1}^L
    \beta_\ell W^\ell(\mathbf x),\qquad \beta\in\mathbb R^L,\quad\|\beta\|_1\le1 ,
$$
$$
 F_A(\beta,T)=\max_\rho\{\operatorname{tr}H_A(\beta)\rho+T S(\rho)/|A|\},
              \qquad 0\le T<\infty .
$$
这里按每个粒子计算熵，使用自然对数。选择正号方便用支持函数。换成通常的极小化只需对 $H$ 及最终数值取负。$P_A$ 表示把 $\rho$ 限于任意混合局部态的张量积后的值。$S$ 在下标位置表示均匀无放回的 $q$ 元样本。

**定理。** 对同一份样本，有绝对常数 $C$，使得
$$
 \mathbb E\sup_{\beta,T}|P_S(\beta,T)-P_V(\beta,T)|
 \le C k^{3/2}\sqrt{\frac{d\log(2Ld^{k-1})}q} .                        \tag{T1}
$$
换成 $F$ 也有
$$
 \boxed{\mathbb E\sup_{\beta,T}|F_S(\beta,T)-F_V(\beta,T)|
 \le C k^{3/2}\sqrt{\frac{d\log(2Ld^{k-1})}q}.}                       \tag{T2}
$$
此处 $V=[N]$。$T=0$ 时有同一上界控制实际乘积态输出的 $L$ 维向量集在 $\ell^\infty_L$ 下的 Hausdorff 距离。全态的输出集为凸集，(T2) 在 $T=0$ 已经给出同样结论。事实上对乘积态还有一个更强的单边匹配。给定任一乘积态，另一侧可同时匹配它的全部能量并使平均单点熵至少一样大，若容许在能量和熵上各加一个同阶误差。见 §5。

$L=1$ 的精度为 $\epsilon$，所需样本数为 $O(k^4 d\log(2d)/\epsilon^2)$，不足此数时取全体。以期望换固定成功率可直接用 Markov。无序表可只在增序元组上填值，得到按 $|A|^k$ 的原口径。若按互异有序元组数归一，需再加 $k(k-1)/q$，这已由右端或平凡范围控制。无序表若要按 $\binom{|A|}k$ 归一，则每个排列上同填一个经过相应因子置换的局部项，再用互异元组版本。

## 2　局部反应

先固定 $\beta,T$。标签由概率向量换成局部密度矩阵 $\tau_x$，分数扩充时允许迹至多一。用 [SAMPLING §2](SAMPLING.md) 的逐位置替换，每个测试 $h(x)$ 为 Hermitian 矩阵。给定一份表、一位置 $u$、其余元组 $\mathbf y$ 及各自标签，测试由下式定义
$$
 \operatorname{tr}(h_u(x)\tau)
 =\mathbb E_{\mathbf y}\sum_{\ell=1}^L\beta_\ell
      \operatorname{tr}\big[W^\ell(\operatorname{ins}_u(\mathbf y,x))
                 \bigotimes_{a=1}^k R_a\big],
 \qquad R_u=\tau,\quad R_a=\tau_{a,y_a}\ (a\ne u).
$$
其余标签可以按位置变化。先取任意上述 $h_u$ 的和，再取凸包 $\mathcal H$，且允许 $\|\beta\|_1\le1$ 独立变化。标签在比较两端时仍为同一个 $\tau_x$。固定样本标签，求总体标签的下确界时多出负的熵项，它是凸的。紧凸极小极大仍允许与测试的上确界交换。换向同理。记 $\mu_A$ 是顶点平均，则与 (S3) 完全相同的推导给
$$
 \sup_{\beta,T}|P_S-P_V|
 \le \sup_{h\in\mathcal H,T\ge0}|(\mu_S-\mu_V)\psi_T(h)|,
 \quad
 \psi_T(H)=\max_{\tau}\{\operatorname{tr}H\tau+T(S(\tau)-\log d)\}.
                                                                      \tag{T3}
$$
$\psi_T(H)=T\log(d^{-1}\operatorname{tr}e^{H/T})$，$\psi_0(H)=\lambda_{\max}(H)$。减去常数 $T\log d$ 不影响平均差。取 $T=0$ 时若从各格能量向量的 $\ell^\infty$ 距离出发，取对偶即为 $\beta$，故 (T3) 同时控制未凸化的乘积态读数集合。

如 (S4) 随机选 $s=\lceil M_0/k\rceil$ 对来交换，扩充早期坐标的平均域。得到上界
$$
 \frac{4M_0}{sq}\mathbb E_\epsilon\sup_{h\in\mathcal H^+,T\ge0}
                         \sum_{i=1}^s\epsilon_i\psi_T(h(X_i))            \tag{T4}
$$
再对样本、配对取平均。$M_0=0$ 取零。每个 $h$ 的算子范数至多 $B=e^2 k$，来自每个迹至多一和扩充损失。

## 3　温度连续变化只用一个额外方向

固定 $T$ 时 $\psi_T$ 对算子范数为 1-Lipschitz。对 $\|H\|_{\rm op}\le B$，
$$
      -\partial_T\psi_T(H)=D(\tau_T\|I/d)
          \le\min(\log d, B^2/(2T^2)),\qquad
          \tau_T=e^{H/T}/\operatorname{tr}e^{H/T}.
$$
第一界由熵非负。第二界令 $f(t)=\log(d^{-1}\operatorname{tr}e^{tH})$。相对熵为 $tf'(t)-f(t)$，$t=1/T$。其导数 $tf''(t)$ 等于 $t$ 乘一个取值在 $[-B,B]$ 上的方差。对 $t$ 从零积分即得。记 $u(T)$ 是上述最小值从零到 $T$ 的积分，则 $u(\infty)=B\sqrt{2\log d}$。有
$$
 |\psi_T(H)-\psi_{T'}(H')|\le \|H-H'\|_2+|u(T)-u(T')|.
$$

令 $g_i,g_0,g_{ia}$ 独立标准实高斯，$E_a$ 为 Hermitian 矩阵的实 Hilbert–Schmidt 正交归一基。先给 $g_i$ 的符号，用 $\mathbb E|g_i|=\sqrt{2/\pi}$ 和 Jensen 将 (T4) 的符号上确界换成高斯上确界，代价 $\sqrt{\pi/2}$。再由上式，高斯过程 $\sum g_i\psi_T(h(X_i))$ 的增量二阶矩受以下过程控制
$$
  \sqrt{2}\left(\sum_{i,a}g_{ia}\operatorname{tr}(E_a h(X_i))
                          +\sqrt s\,g_0 u(T)\right).
$$
因此按 Sudakov–Fernique 取期望上确界也受控。直接证明可先取有限子族，用 $\lambda^{-1}\log\sum_j e^{\lambda x_j}$ 逼近最大值。对独立过程 $X,Y$ 插值 $\sqrt{1-t}X+\sqrt tY$，高斯分部积分给导数
$\frac\lambda4\mathbb E\sum_{ij}p_ip_j(\mathbb E(Y_i-Y_j)^2-\mathbb E(X_i-X_j)^2)$ 非负，$p$ 是指数归一化权。先令 $\lambda\to\infty$ 再取稠密子族，$\psi_\infty(H)=\operatorname{tr}H/d$ 使参数域紧化。额外方向期望最多 $O(B\sqrt{s\log d})$。这一步没有离散温度网格。

## 4　矩阵方向一起求平方

剩下的测试线性，凸包可拆。固定位置 $u$ 以及其余元组 $\mathbf y$，把 $u$ 移到第一因子。记 $W_i^\ell$ 为对应的局部作用项，写
$$
        D_{ia}^\ell=\operatorname{Tr}_1[(E_a\otimes I) W_i^\ell].
$$
每个 $D_{ia}^\ell$ 为 Hermitian。把 $W_i^\ell$ 按基展开为 $\sum_a E_a\otimes D_{ia}^\ell$，得到关键等式
$$
       \sum_a(D_{ia}^\ell)^2=\operatorname{Tr}_1[(W_i^\ell)^2]
                         \preceq d I.                                 \tag{T5}
$$
对所有其余位置的标签及 $\beta$ 取上确界，至多支付
$$
             \mathbb E\max_{\ell\le L}\left\|\sum_{i,a}g_{ia}D_{ia}^\ell
                                           \right\|_{\rm op}.
$$
因为其余密度矩阵的乘积迹范数至多一。将 $L$ 份矩阵沿对角直和，维数 $D=Ld^{k-1}$，平方和算子范数至多 $sd$。所以上式至多 $C\sqrt{sd\log(2D)}$。

给出所用最后一步的短证。若 $Z=\sum g_j A_j$、$\|\sum A_j^2\|_{\rm op}\le v$，分部积分得
$$
 \mathbb E\operatorname{tr}Z^{2m}
 =\sum_{j=1}^{\#A}\sum_{a=0}^{2m-2}
       \mathbb E\operatorname{tr}(A_j Z^a A_j Z^{2m-2-a})
 \le (2m-1)v\,\mathbb E\operatorname{tr}Z^{2m-2}.
$$
在 $Z$ 本征基展开，用加权算术几何均值逐项把 $|\lambda_s|^a|\lambda_t|^{2m-2-a}$ 压到两项 $2m-2$ 次幂，矩阵元权 $|(A_j)_{st}|^2$ 对称。$m=1$ 直接取迹。迭代并取 $m=\lceil\log(2D)\rceil$ 即得上界。合计 $k$ 个位置，每个扩充质量至多 $e^2$，再用 $M_0/\sqrt s\le\sqrt{kq}$，(T4) 给 (T1)。

## 5　全态与更多匹配

对任何 $k$ 元支撑只合计一次作用项，合并后算子范数至多 $k!/n^k$，$n=|A|$。用 [DIMENSION (D10)](DIMENSION.md) 及 [独立复核 (3),(4),(7)](INDEPENDENT.md) 的条件乘积和熵，或直接代入 [QUANTUM (Q4)](QUANTUM.md)，可取同一个可分态的分解满足
$$
 \left(\binom nk^{-1}\sum_{|I|=k}\|\rho_I-\sigma_I\|_1^2\right)^{1/2}
  \le 2\sqrt{(d+1)k\log d/n}\sum_{j<k}\sqrt j .
$$
每条路径熵的平均至少为原态熵。由 Cauchy，$0\le F_A-P_A\le C k^2\sqrt{d\log d/n}$，对所有 $\beta,T$ 一致。对总体和样本各用一次，此项可由 (T2) 右端吸收。若用 [QUANTUM (Q7)](QUANTUM.md) 的 Hilbert–Schmidt 版，也可完全独立于球面三阶矩，代价换成 $O(k^{3/2}d^{k/2}/\sqrt n)$。

最后固定一端的乘积态，在 (T3) 的极小极大中允许熵系数 $T$ 在 $[0,1]$ 任取，把 $T$ 与 $h$ 同时作为凸的测试变量。取 $\beta$ 的单位球已经捕捉能量向量的最大坐标误差，再取 $T$ 的上确界加上正部的熵损失。因此有另一端的一个乘积态可使全部能量的最大绝对差加上平均熵下降的正部不超过 (T3) 右端。对全态也可先用上述每条路径的结论，逐路径匹配再混合，用熵凹性和能量线性。若起点在样本上或总体上均成立，方向互换时重选匹配。
