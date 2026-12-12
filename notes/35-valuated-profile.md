# T26　素数幂阶 Fourier 子式的赋值

**[草稿，待独立审稿]** 联合的模 $p^a$ 指数计数给出每个子式的整数闭式，包括零子式。若只保留两侧各自在所有真商上的带标签占数，则仍可精确读到一个阈值。$M=8$ 有相同占数给出 $14$ 与 $\infty$ 的例子，正好击中阈值。六个模数的全表均已逐项存储，另有一份 **37,679 字节**的真商占数表。三次经典结果试运行均无压缩力，能压缩的是一部分赋值查询。[实验与查询](../experiments/T26-valuated/RESULTS.md) · [逐步比较](../proofs/T26-trials.md)

全文令 $M=p^a$，$d=\varphi(M)$，$q=M/p$，$W(T)=\sum_{\{x,y\}\subset T}p^{v_p(x-y)}$，$L=\max(W(R),W(S))$。“单位侧”指 $p\nmid\mu(T)$。零行列式的赋值记为 $\infty$。

## 1　Smith 型

**[草稿，待独立审稿]** $M=p$ 时答案为是，每个 $k$ 阶子矩阵的 Smith 指数都是 $0,1,\ldots,k-1$。对一般 $M=p^a$，若列集 $S$ 为单位侧，则
$$
     e_j=h_j(R)-h_{j-1}(R),\qquad
     h_j(R)=\min_{\substack{U\subset R\\|U|=j}}W(U),\quad h_0=0 .
$$
理由是用行节点多项式除每个列单项式，得到整分解 $F[R,S]=V_R C$。$\det C\bmod\pi=\mu(S)\bmod p$，故右因子整可逆。普通 Vandermonde 的 $j$ 阶行列式理想恰由最小的 $j$ 点差积生成。也可在行集上作一次 Bhargava $P$-ordering，逐点加入时的最小差积阶就是下一个指数。$M=8$ 的行集 $\{0,2,4,6\}$ 与前四列给出 $0,2,6,8$。行集为单位侧时转置即可。[完整证明](../proofs/T26-smith.md) · [Künzer–Weber，引理 1.12](https://pnp.mathematik.uni-stuttgart.de/lexmath/kuenzer/dedekind.pdf)

## 2　先列全表，再检验哪些数据决定赋值

**[数值证据，精确算术]** 下表计入空子式及整矩阵。完整目录按仿射轨道、转置与同时取补压缩。表格制作使用整数分圆坐标，读出 $v_p(N\det)$。事后另用 PARI/GP 直接算分圆域范数。$M=4,8,9,16$ 的所有存储格均经过这项复核，$M=25,27$ 分别抽查及定点复核 872、987 次。[六张数值全表及逐阶直方图](../experiments/T26-valuated/RESULTS.md) · [穷举的正确性](../proofs/T26-catalog.md)

| $M$ | 有标号行列对 | 取等 $\omega=L$ | 严格有限 | 零 |
|---|---:|---:|---:|---:|
| 4 | 70 | 66 | 0 | 4 |
| 8 | 12,870 | 8,514 | 2,960 | 1,396 |
| 9 | 48,620 | 37,910 | 7,290 | 3,420 |
| 16 | 601,080,390 | 99,980,802 | 443,684,224 | 57,415,364 |
| 25 | 126,410,606,437,752 | 31,608,130,113,752 | 92,109,947,937,500 | 2,692,528,386,500 |
| 27 | 1,946,939,425,648,112 | 193,405,643,200,532 | 1,696,747,892,000,796 | 56,785,890,446,784 |

**由目录提出的两个待检判断。** 第一，双方都非单位时总有严格超额。第二，保留两侧在每个真商的占数，可能足以判定超额，甚至零性。前者有一行证明，后者有手算反例。后者的截断版本成立。

**[草稿，待独立审稿] 取等与第一档超额。** $\omega=L$ 当且仅当至少一侧为单位侧。因为 $\det F/V_R$ 的剩余类是 $\mu(S)\bmod p$，故 $\omega=W(R)$ 当且仅当 $S$ 为单位侧。再对转置用一次。双方均非单位时，选 $W(R)\ge W(S)$ 的方向，则
$$
 \omega-L=1\quad\Longleftrightarrow\quad
 p\nmid \left(|\lambda(S)|\,\mu(S)/k\right)\sum_{r\in R}r .
$$
括号内为整数，是 Schur 多项式在全 $1$ 点的任一一阶偏导。取等和第一档超额均与六张全表逐格相符。[取等证明](../proofs/T26-profile.md) · [一阶判据](../proofs/T26-truncation.md)

**[草稿，待独立审稿] 一般闭式。** $c_t$ 取置换 $\sigma$ 的符号和，条件为 $\sum_i r_i s_{\sigma(i)}\equiv t\bmod M$，$0\le t<M$。定义 $A_i=c_i-c_{d+(i\bmod q)}$，$0\le i<d$。则
$$
 \boxed{\quad\omega(R,S)=\min_{0\le j<d}
       \left(j+d\,v_p\left(\sum_{i=j}^{d-1}\binom ij A_i\right)\right).\quad}
$$
特别地，$\omega=\infty$ 当且仅当每个模 $q$ 类的 $p$ 个 $c_t$ 完全相同。证明先模 $\Phi_M$ 消去每类的最后一个幂，再换到 $1-\zeta$ 幂基。各基项的赋值模 $d$ 互异，有限最小项唯一。减去 $L$ 得差值。若希望直接算差值，在较大 Vandermonde 所在的方向，用半标准杨表在循环群上的非负权重数替换 $c_t$ 即可。单对实现用 $O(Mk^4)$ 次整数运算取得联合计数，再用至多 $O(d^2)$ 次运算读出重数，也可处理六表以外的素数幂。[两种闭式、复杂度与零判据](../proofs/T26-profile.md) · [通用程序](../experiments/T26-valuated/profile.py)

**[草稿，待独立审稿] 真商的精度边界。** 只由 $R,S$ 在 $\mathbb Z/q$ 的带标签占数就能确定
$$
       \min(\omega,T),\qquad T=q+\min(W(R),W(S)).
$$
这些占数决定 $W$。替换行的同余提升时，Schur 商因整系数而模 $\pi^q$ 不变，故截到 $W(R)+q$ 的赋值不变。转置后替换列，取两个阈值的较小者。另一方面，在 $M=8$ 固定 $R=\{0,1,2,5\}$，列取 $S=R$ 或 $S'=\{0,1,5,6\}$。两种列逐点同余模 $4$，侧内完整距离矩阵也相同。两个 Vandermonde 阶都是 $10$，两个行列式至多差单位分别为 $8(1+i)$ 和 $0$。因此 $T=14$ 处已同时出现有限和无穷，公共阈值不能统一再提高一位。[截断证明](../proofs/T26-truncation.md) · [反例的三阶手算](../proofs/T26-profile.md)

**[数值证据，精确算术]** $M=27$ 的完整表有 2,076,937,898 个数值格，真商表只需 541,784 个。后者结合取等条件，可读出 **302,085,886,907,684** 个有标号对的精确有限赋值，其中 **108,680,243,707,152** 对双方均非单位。其余输入可读到有证明的下界。$M=9$ 的 45,200 个有限项均能读出。两个模数采用同一条规则。[占数查询与各模数覆盖](../experiments/T26-valuated/RESULTS.md) · [37,679 字节的小表](../experiments/T26-valuated/proper-quotients.zip)

## 3　交换公理能推出指定条目

**[已知定理+出处]** 对矩阵 $[I_M\mid F]$ 取极大子式。选左边的 $R^c$ 和右边的 $S$，得到 $\pm\det F[R,S]$。所以全部阶同时服从 Dress–Wenzel 的赋值基交换，亦即此处的可表示赋值 bimatroid。带符号 Plücker 关系之和为零，赋值有限最小值必须至少出现两次。Murota 用最大化的次数约定，本报告取相反号。[Murota 1995](https://doi.org/10.1016/0893-9659%2895%2900043-P) · [作者 2011 年的精确编码，§3](https://www.keisu.t.u-tokyo.ac.jp/data/2011/METR11-25.pdf) · [Dress–Wenzel](https://doi.org/10.1016/0001-8708%2892%2990028-J)

**[草稿，待独立审稿]** 记 $w_{ij}$ 为固定两行、选列 $i,j$ 的赋值。在 $M=16$ 固定行 $\{0,4\}$，已知 $w_{04}=w_{48}=\infty$、$w_{41}=4$。列 $0,4,8,1$ 的三项关系中两项已为无穷，第三项 $w_{08}+4$ 也必为无穷，因而强制 $w_{08}=\infty$。跨阶也能给有限值。在 $R=S=\{0,1,2,4\}\subset\mathbb Z/16$ 上，四个三阶赋值形成乘积阶 $20$ 和 $16$，共同二阶子式的赋值为 $4$。由三项关系得原四阶赋值为 $16-4=12$，比 $L$ 大一。[已知输入逐项计算及交换式证明](../proofs/T26-exchange-characters.md)

## 4　特征标给出的零判据

**[草稿，待独立审稿]** 把 $\mathrm{GL}_k(\mathbb C)$ 的多项式表示限制到由所给对角元实现的抽象循环群 $C_M$。生成元处迹为零，当且仅当这个限制表示由唯一指数 $p$ 子群上的某个真正复表示诱导。证明是逐个权空间数重数，恰得每个模 $q$ 类的重数均匀条件。Brauer 亏零定理要求给出有限群 $G$、其普通不可约特征标及 $v_p(\chi(1))=v_p(|G|)$。此处已知的是复一般线性群的不可约性，模 $p$ 的对角元又全退为 $1$。维数 $\mu(S)$ 自身不能补齐这些条件。[限制与诱导的证明](../proofs/T26-exchange-characters.md)

**[已知定理+出处]** Littlewood 的 $t$-核与 $t$-商分解给出以下条件。若 $R$ 是若干完整 $t$ 周期，$\lambda(S)$ 的 $t$-核非空则必零。这等价于 $S$ 的模 $t$ 占数不全等。空核时，商因子是 $M/t$ 阶的具体小子式。**[草稿，待独立审稿]** 在原归一化下，设 $t=p^b$，$R=B+(M/t)\{0,\ldots,t-1\}$、$S_j=\{(s-j)/t:s\equiv j\bmod t\}$（$s\in S$）。均衡时有精确递降 $\omega_M=kb d/2+t\sum_{j<t}\omega_{M/t}(B,S_j)$。逐个周期作 $t$ 点 Fourier 换基即得。[Littlewood 的现代证明，Ayyer–Kumari 定理 2.5](https://arxiv.org/pdf/2109.11310) · [Albion，定理 3.1](https://arxiv.org/pdf/2212.07343) · [归一化与小子式证明](../proofs/T26-exchange-characters.md)

**[草稿，待独立审稿]** 另一个充分条件来自反射对行列式线的作用。若 $R=c-R$、$S=b-S$，而两个置换的符号积不等于 $\zeta^{kcb-b\sum R-c\sum S}$，则行列式及其 Schur 商均为零。它检出了 T25 八阶反例的全部 128 个有标号像。**[数值证据，精确算术]** 在 $M=8$ 的 1,396 个零中，Littlewood 的非空核覆盖 628，反射覆盖 356，交集 228，并集 756。在 $M=27$，非空核覆盖 9,171,721,548，进一步计算商因子后覆盖 9,371,674,584 个零。其余零仍可由闭式判定。[六个模数的覆盖与交集](../experiments/T26-valuated/RESULTS.md)

## 5　试运行及先行工作

| 目标 | 赋值工具完成的步骤 | 与标准证明相比 |
|---|---|---|
| Chebotarev | 整系数余式换基，判 $\mu$ 为单位，求各阶理想，读出行列式非零 | Evans–Isaacs 用 Schur 商的单位性即可结束。无压缩力。 |
| Tao 定理 1.1，含精确支撑实现 | 从方块得矩形秩，排除过大的零集，算解维数，逐坐标求真超平面，再避开其并 | Tao 用等势限制、边界支撑插值及泛型组合。两边的具体步骤见对照表。无压缩力。 |
| T25 八阶最小反例的零性 | 识别两个反射，比较符号与相位，得到 $D=-D$ | T25 写节点多项式、消去二次项、取核向量，也是三步。无压缩力。 |

[三个完整重证与逐步对照](../proofs/T26-trials.md)

- **[已知定理+出处]** Evans–Isaacs 1976 定理 5、6 与 OSW 引理 1、2 的 Schur 商及特化已核原文。OSW 定理 4 的量词是一侧与所有对侧配对时的万有性。这里将商的单位性提升为整矩阵等价，并计算指定两侧时的超额。[Evans–Isaacs](https://mathweb.ucsd.edu/~revans/Vandermonde.pdf) · [Osgood–Siripuram–Wu](https://arxiv.org/pdf/1204.0992)
- **[已知定理+出处]** Künzer–Weber 引理 1.12 已给任意 DVR 节点的普通 Vandermonde 初等因子，§3 又含完整循环 Fourier 矩阵的对角化。本文沿用其最小排序公式。Delvaux–Van Barel 的 TW 470 引理 8、定理 10 已核作者报告转录，分别讨论分层秩一块与给定支撑大小时的最小输出支撑。Emmrich–Kunis 的 arXiv:2506.02947 v2 定理 1–3 已核，范围是素数阶以及实矩阵、有限域推广。[Künzer–Weber](https://pnp.mathematik.uni-stuttgart.de/lexmath/kuenzer/dedekind.pdf) · [Delvaux–Van Barel，TW 470](https://www.academia.edu/50129059/Rank_deficient_submatrices_of_Fourier_matrices) · [Emmrich–Kunis](https://arxiv.org/pdf/2506.02947)
- **[已知定理+出处]** T25 的置换系数判零已是 Rédei–de Bruijn–Schoenberg 关系。Littlewood 的完整周期分解与 Murota 的赋值 bimatroid 也保留原名。Murota 1995 和 Dress–Wenzel 1992 原刊正文未核，交换公理与补集编码已核 Murota 本人的后续原文。Littlewood 1940 与 Brauer 原文未核，核到了现代作者的定理陈述。这里给出的额外内容是联合系数的有限赋值、真商截断的精度与反例、周期递降的归一化，以及各证书的实测覆盖。上述文献中未找到这六张逐对子式赋值全表，不作首创断言。[Lam–Leung](https://arxiv.org/pdf/math/9511209) · [Murota 的交换式](https://kzmurota.fpark.tmu.ac.jp/paper/bonn841.pdf) · [Littlewood 分解](https://arxiv.org/pdf/2212.07343) · [Brauer 定理的出处定位](https://doi.org/10.1080/00927872.2025.2524071)

## 状态更新（2026-12-11 第 14 轮，据 R11 审稿 codex-tasks/R11-report.md）

R11 通过的条目升级为 `[本工程已证]`：T27 的树形状充要条件、恰重闭式、重量递推、零点构造、普通支撑阶梯及两次下界重证（proofs/T27-*.md）；T26 命题 1、3、4。其中与文献重合的部分（Delvaux–Van Barel 的阶梯、Künzer–Weber 的初等因子、Lam–Leung 的消失判据）仍按已知定理记出处。稿中已自行否定的两项（用最小码距反推恰重极值；把普通支撑直接代入剩余恰重界）R11 确认为错误，保持否定。
