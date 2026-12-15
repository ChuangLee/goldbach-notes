# 二元平均迹距离的最优维数幂，随机次序与双向估计

2026-12-16 [B]。状态为证过，最后的高阶迁移问题单列。测量的三阶矩和熵曲率已有直接强前例，见 [QUANTUM-SOURCES.md 第 7 条](QUANTUM-SOURCES.md)。此处需要的带权矩、方向分配和根号势能分别展开。

## 1　命题

任意 $N$ 体量子态 $\rho$，各局部维数至多 $d$。存在一个全可分态 $\sigma$，单体边际全部精确，同时对任意非负无序边权 $w_{ij}$ 有
$$
 \boxed{\sum_{i<j} w_{ij}\|\rho_{ij}-\sigma_{ij}\|_1^2
    \le 352 d\sum_{j=1}^N w_j^*,\qquad
       w_j^*=\max_{i\ne j} w_{ij}.} \tag{D1}
$$
空最大值取零。迹范数不除以二。常数可再压。全表均方根至多 $\sqrt{704d/(N-1)}$。在 $D$ 正则简单图按边计为 $\sqrt{704d/D}$。还可逐权改成 $352\sqrt d\sum_j w_j^*(\operatorname{Tr}\sqrt{\rho_j}-1)$。同一个 $\sigma$ 满足 [INDEPENDENT.md](INDEPENDENT.md) 的轨迹熵结论 (7)。

$d=N$ 取完全反对称的 Slater 态，每对交换算符 $F_{ij}$ 的真期望为 $-1$，全可分态上期望非负，因为 $\operatorname{Tr}(F(A\otimes B))=\operatorname{Tr}(AB)\ge0$。故每对迹距离至少一。$\sqrt{d/N}$ 的维数幂不可一致改小。均方根量级在 $N\gg d$ 也有直接见证。把互不相交的 $d$ 点块各放一个反对称态并全局张量相乘，均方根至少 $\sqrt{(d-1)/(N-1)}$，这里 $d\mid N$。固定 $d$ 下的平均迹距离下界另见 Hadamard 例。分块例对普通平均只给 $(d-1)/(N-1)$，不能用它声称该双参数平均下界也逐点尖锐。

## 2　带权三阶矩

对任意二体态 $\eta$ 写 $A=\eta_A,B=\eta_B$，$C=\eta-A\otimes B$。可在两个边际的支撑上计算，因 $\eta$ 的支撑包含于两者支撑之积。测量第一体，维数 $m\le d$，取球面三阶设计的有限 POVM $m p_z P_z$。亦可预先在整个局部空间固定设计，所有算子在零谱处补零，下面的 $m$ 就用原维数。记 $B_z$ 是测量后另一体条件边际，$\mathbb E_z$ 按真实概率，$\mathbb E_P$ 按设计权 $p_z$。边际为 $A,B$ 的所有联合态有相同结果律。对任意 Hermitian $V$，令
$$
 X=V-I\otimes\operatorname{Tr}_A(V)/m,\qquad X_P=(\langle z|\otimes I)X(|z\rangle\otimes I),\quad P=|z\rangle\langle z| .
$$
二阶矩给
$$
 \operatorname{Tr}(VC)=(m+1)\mathbb E_z\operatorname{Tr}X_P(B_z-B). \tag{D2}
$$
对任意正半定 $G$，记 $T=\operatorname{Tr}_A(X(I\otimes G)X)$。三阶矩给
$$
 m\mathbb E_P P\otimes X_P G X_P =
 \frac{I\otimes T+X(I\otimes G)X+L}{(m+1)(m+2)},
 \qquad L_{ij}=\sum_a X_{aj} G X_{ia}. \tag{D3}
$$
逐项查验时，展开 $z_i\bar z_j\bar z_a z_b\bar z_c z_e$ 配上 $X_{ab}GX_{ce}$，六个排列中三个含 $\operatorname{Tr}_A X=0$，其余恰给右边。对任意向量 $u=(u_i)$，
$$
 |\langle u,Lu\rangle|
 =\left|\sum_{ija}\langle G^{1/2}X_{ja}u_i,G^{1/2}X_{ia}u_j\rangle\right|
 \le \sum_i\langle u_i,Tu_i\rangle .
$$
因此 $-I\otimes T\le L\le I\otimes T$。此处有两次指标交换，若只按一次部分转置取算子范数可能多失一个维数因子。把 (D3) 分别对 $\eta$ 和 $A\otimes B$ 取迹即得
$$
 \mathbb E_z\operatorname{Tr}G X_P(B_z+B)X_P
 \le\frac{4R_G+2\|G\|_\infty\|X\|_\infty^2}{(m+1)(m+2)},
 \quad R_G=\operatorname{Tr}(BT).
 \tag{D4}
$$
中心化只使 $R_G$ 变小，因为 $R_G=\|(I\otimes G^{1/2})X(I\otimes B^{1/2})\|_2^2$，在第一体上减去标量分量是正交投影。

## 3　根号势能

令 $\Phi(B)=\operatorname{Tr}\sqrt B$，$\delta_{A\to B}=\Phi(B)-\mathbb E_z\Phi(B_z)$。用 $Y_z=\sqrt{B_z}-\sqrt B$，边际塔式和迹循环给精确式
$$
 \mathbb E_z\operatorname{Tr} B^{-1/2} Y_z^2=2\delta_{A\to B}. \tag{D5}
$$
逆只作用于支撑。注意 $B_z$ 与 $B$ 可不对易。展开
$B_z-B=Y_z\sqrt{B_z}+\sqrt B Y_z$。第一项的迹内积将 $B^{-1/4}Y_z$ 与 $\sqrt{B_z}X_P B^{1/4}$ 配对，第二项用 $Y_z B^{-1/4}$ 与 $B^{1/4}X_P\sqrt B$。两次 Cauchy 合成
$$
 |\mathbb E_z\operatorname{Tr}X_P(B_z-B)|^2
 \le 4\delta_{A\to B}
     \mathbb E_z\operatorname{Tr}\sqrt B X_P(B_z+B)X_P .
$$
将 (D2)、(D4) 代回，
$$
 |\operatorname{Tr}(VC)|^2\le
 4\left(4R_{\sqrt B}+2\|X\|_\infty^2\right)\delta_{A\to B}.
 \tag{D6}
$$

## 4　把每个矩阵元分给适合的方向

取 $U=\operatorname{sign} C$，在 $A,B$ 本征基写本征值 $\mu_i,\lambda_a$，仅保留正谱。把 $U=V+W$ 分成两个 Hermitian 矩阵，
$$
 V_{ia,jb}=U_{ia,jb}{\bf1}_{\lambda_a\lambda_b\le\mu_i\mu_j},\qquad W=U-V .
$$
第一部分用 (D6)，第二部分交换两体用 (D6)。由中心化的收缩性和 Hermitian 对称，
$$
 R_{\sqrt B}\le\sum_{ia,jb}|V_{ia,jb}|^2\lambda_a\sqrt{\lambda_b}
 \le\sum_{ia,jb}|U_{ia,jb}|^2
       (\lambda_a^{3/4}\mu_i^{1/4})(\lambda_b\mu_j)^{1/4}
 \le \left(\sum_{ia}\lambda_a\mu_i^{1/3}\right)^{3/4}
        \left(\sum_{jb}\lambda_b\mu_j\right)^{1/4}\le\sqrt d .
 \tag{D7}
$$
中间正好使用分给 $V$ 的条件，末步按测度 $|U_{ia,jb}|^2$ 以 $4/3,4$ 做 Hölder，$U$ 的行列平方和均至多一。$W$ 走反向同理。

另需控制 (D6) 的算子范数。截断条件等价于 $\lambda_a/\mu_i\le\mu_j/\lambda_b$，将列按照右侧降序排列后，每行取前 $r$ 列。设总列数为 $M\le d^2$。在循环群 $\mathbf Z/(2M)$ 上取 $h=1_{[0,M-1]}$，这一行掩码正是 $h(r-j)$，$1\le j\le M$。展开 Fourier，每个频率只对原矩阵左右乘对角酉矩阵。因此两个方向的 Schur 乘子范数均至多
$$
 \|\widehat h\|_1
 =\frac12+\sum_{\substack{1\le l<2M\\l\ {\rm odd}}}
        \frac1{2M|\sin(\pi l/(2M))|}
 \le\frac12+\sum_{\substack{1\le l\le M\\l\ {\rm odd}}}\frac1l
 \le\frac32+\tfrac12\log M\le\tfrac32+\log d .
$$
补掩码 $1-h$ 的 Fourier 绝对值逐频相同。因 $(3/2+\log d)^2\le5\sqrt d$，中心化至多乘二，
$\|X\|_\infty^2\le20\sqrt d$，交换两体后的对应矩阵也满足此界。由 (D6) 与 (D7)，
$$
 \boxed{\|C\|_1^2\le352\sqrt d\,
  (\delta_{A\to B}+\delta_{B\to A}).} \tag{D8}
$$
这里见证 $U$ 和分配 $V,W$ 只做分析。真正的测量在每个粒子上事先固定，与配对、条件边际本征基及见证无关。

## 5　为什么可以同时向两边收费

取独立均匀随机排列，按 [INDEPENDENT.md](INDEPENDENT.md) 的规则在每次测量前保存单体态，最后对排列与全部轨迹一起混合。固定排列时 (3) 的二体情形只有一项，故每对最终误差平方至多为二者中较早点测量前 $\|C\|_1^2$ 的期望。再对排列用 Jensen 也成立。

给定已揭示的前缀及其结果，剩余集合 $R$ 的下一个粒子均匀。记当前二体态中相应的 $C_{ij}$、$\delta_{i\to j}$。本轮首次碰到的各对的期望平方代价为
$$
 \frac{2}{|R|}\sum_{\{i,j\}\subset R}w_{ij}\|C_{ij}\|_1^2
 \le \frac{704\sqrt d}{|R|}\sum_{i\in R}\sum_{j\in R\setminus i}
          w_j^*\delta_{i\to j}. \tag{D9}
$$
这里直接用 (D8) 得到的系数是 704。为了得到 (D1) 中的 352，下一节给出一次矩估计的余量。双重和除以 $|R|$ 正是一步后未测各点的 $\sum_j w_j^*(\Phi(B_j)-1)$ 期望下降，另有移走实测点的非负损失。总预算至多 $\sum_j w_j^*(\Phi(\rho_j)-1)$。此操作不根据 $w$ 改变排列或态。


### 常数的收紧

在 (D7) 后的 Fourier 和中，$M=1$ 时绝对值和为一。$M\ge2$ 时，分离 $l=1,2M-1$ 两端，其余是凸函数 $f(x)=1/\sin(\pi x)$ 在 $[1/M,1-1/M]$ 上等分中点积分的一半，故
$$
 \|\widehat h\|_1\le
 \frac12+\frac1{M\sin(\pi/(2M))}+\frac1\pi\log\cot\frac{\pi}{2M}
 \le\frac12+\frac1{\sqrt2}+\frac1\pi\log(2M/\pi)
 \le1.1+\tfrac23\log d .
$$
对 $x=\log d\ge0$，$(1.1+2x/3)^2e^{-x/2}$ 在 $x=4-1.65$ 取最大值，小于 $9/4$。所以 $\|X\|_\infty^2\le9\sqrt d$，(D6) 单向的系数变为 $4(4+18)=88$，(D8) 的系数减为 176，(D9) 减为 352。这给出 (D1)。

## 6　只用一个方向的带对数估计

任意辅助体 $B$，无需维数限制。取 $U=\operatorname{sign} C$，不用矩阵元分拆。$X=U-I\otimes\operatorname{Tr}_A(U)/m$，有 $\operatorname{Tr}_A X^2\le mI,\ \|X\|_\infty\le2$。在 (D3) 取 $G=I$，得到 $m\mathbb E_P P\otimes X_P^2\le 2I/(m+1)$。在 $\eta$ 和 $A\otimes B$ 两种实验中，先测上述 $P$，再在第二体上测 $X_P$ 的谱，记联合结果律为 $p,q$，读数为 $v$。二阶矩均至多为 $2/(m+1)$，均值差为 $\|C\|_1/(m+1)$。对 $q_t=q+t(p-q)$，
$$
 \left(\sum v(p-q)\right)^2\le \frac{2}{m+1}
    \sum\frac{(p-q)^2}{q_t},\qquad
 D(p\|q)=\int_0^1(1-t)\sum\frac{(p-q)^2}{q_t}\,dt .
$$
积分并用数据处理给
$$
 \|C\|_1^2\le4(m+1) I(Z_A;B). \tag{D10}
$$
若使用文献笔记第 7 条的未中心化球面分数与其二阶矩，常数可换作 $2M_m$。本文 (D10) 的直接证明在三阶矩处多用一个松弛。取等维 $\eta=(I+F)/(m(m+1))$，则 $\|C\|_1=1-1/m$，测后 $B_z=(I+P_z)/(m+1)$，$I(Z_A;B)=2\log 2/(m+1)-\log(1+1/m)$，故该单向估计的常数至少为 $(1+o(1))m/(2\log 2-1)$。

将 [INDEPENDENT.md](INDEPENDENT.md) 的 (2) 中 $2(d+1)^2$ 改为 $4(d+1)$ 即得同一个随机次序可分态的任意高阶迹误差。公共前缀版 (8) 也一样改。因设计固定，不需按最终查询集合调整测量。三阶设计可由 Carathéodory 取不超过 $\binom{m+2}{3}^2$ 个结果，二阶版本的结果数上界需相应更新。方向分配 (D8) 的第二体是与第一体可交换的单个粒子，未把它直接推广为任意阶无对数版本。

## 7　固定次序的失效例

$d=2^L$。中心粒子 $B$ 存 $L$ 个独立等概率经典符号 $b_1,\ldots,b_L$。第 $r$ 组有 $s=\lfloor d/32\rfloor$ 个叶粒子，给定 $b$ 后均各自独立，单粒子态为 $(I+b_r U)/d$，其中 $U$ 是任意迹零 Hermitian 酉矩阵。全态可分。所有叶先于中心，并逐个采用相同球面设计测量。每次关于相应符号的条件互信息至多 $1/(d+1)$。因为两条件结果律都是相对设计权 $p_z$ 的密度 $1\pm u_z$，$u_z=\operatorname{Tr}(P_z U)$，任一先验的平均相对熵至多其相对 $p_z$ 的平均 $\chi^2$ 散度，等于 $\mathbb E_P u_z^2=1/(d+1)$。

设到某片叶之前的条件均值为 $\widehat b_r$。Pinsker 给 $\mathbb E\widehat b_r^2\le2s/(d+1)\le1/16$。该叶保存态上 $U$ 的均值为 $\widehat b_r$，中心保存态上读取符号 $r$ 的均值为最后的后验。由塔式二者乘积的平均为 $\mathbb E\widehat b_r^2$，真实相关为一。因此这个固定次序产出的态在所有 $Ls$ 条星边上迹误差至少 $15/16$，总量 $\Omega(d\log d)$。这里使反例起作用的是向单个中心收费的估计，具体排除了把这个固定次序的 $\sum_{i<B}\|\rho_{iB}-\sigma_{iB}\|_1^2$ 一致压至 $O(d)$。全体边版 (D1) 包括每个叶端的预算，与此相容。原态本身可分，不能把此例当作存在性下界。
