# X100 反向 · 允许看完整个输入后挑选多项式

[推过 · 待独立复核] 本节不用 RH。沿用 [PROOF.md](PROOF.md) 的 \(L,Z,D,H,V\)。这个命题直接约束通过同一多项式多次光滑取值取得线性系统的做法。它不要求输入隐藏，也不给发现模板的操作收费。

## 命题 B

固定 \(C\ge1\)，令 \(\epsilon=1/(10^7(C+1))\)，\(Y=\exp(\epsilon H)\)。允许整数 \(2\le d\le \sqrt{L/Z}\)。对每个 \((m,d)\)，预先任选至多 \(\exp(CV)\) 个模板 \((F,S)\)，其中 \(F\) 是任意整数多项式，\(1\le S\le m^{1/16}\)。模板族可以依赖 \(X,m,d\)。允许选择 \(m\) 的规则如下。

1. \(m\) 取 \(n^{1/d}\) 的向上或向下取整。
2. 或者 \(d\ge D/C\)，允许任选满足 \(|d\log m-L|\le CV\) 的整数 \(m\)。

对 \(X\le n\le2X\)，看过 \(n\) 后可任取 \(d,m\)、模板和全部 \(d\) 个数字 \(0\le t_j<m\)，形成
\[
 f(x)=F(x)-S\sum_{j=0}^{d-1}t_jx^j,\qquad f(m)=kn,\quad
 1\le |k|\le \exp(CV).
\]
对所有这些选择同时成立，除 \(O_C(X e^{-V})\) 个输入外，不会有
\[
                J_0=\max(1,\lfloor d/16\rfloor)
\]
个互异整数 \(a\)，满足 \(|a|\le m^{1/100}\) 且 \(f(a)\ne0\) 为 \(Y\)-光滑。\(d<D\) 时另要求 \(|a|\le e^{CH}\)。允许负值、单位值、任意重素因子和任何选点规则。

因此在这个范围内，凡一个候选至少需要 \(J_0\) 个光滑点、显式物化至光滑界的素数表的提取器，几乎处处必须支付 \(\exp(\Omega_C(H))\)。阈值针对光滑界本身。改变素数表的实现后仍保留光滑界的结论。若选点范围和光滑界都降到 \(e^{o(H)}\)，即使无代价遍历允许的全部模板和数字也凑不出所需的列。

## 证明

令 \(v=\log m\)，在两种情形均有 \(dv=L+O_C(V)\)，\(v\gg\sqrt{LZ}\)，\(d=o(v)\)。先固定 \(m,d,F,S,k\)。第二类让所有数字自由，记 \(r=d\)。第一类固定最高位，记 \(r=d-1\)。因为可行的 \(n\) 在长度至多 \(O(d m^{d-1})\) 的区间中，而
\[
 t_{d-1}=\left\lfloor (F(m)-kn)/(S m^{d-1})\right\rfloor ,
\]
第一类只需枚举 \(O(d e^{CV})\) 个最高位。

若有 \(J_0\) 个这样的点，按 \(R_i=\max(1,|a_i|)\) 从小到大排序，取最长非空前缀 \(1,\ldots,j\)，使
\[
                    \sum_{i\le j}\log(2R_i)\le v/16 .
\]
首点总能取。记 \(h_i=\log R_i\)。对均匀自由的 \(r\) 个低位重复 [主稿 §3](PROOF.md) 的推送，使用评价行 \((1,a_i,\ldots,a_i^{r-1})\)。设 \(W_i\) 为其 Gram–Schmidt 长度，\(D_i=\prod_{l<i}|a_i-a_l|\)，\(T_i=2+m\sqrt{r}W_i/D_i\)。则固定前值后步长为 \(S D_i\)，至多 \(T_i\) 项，每组完整像的概率至多
\[
                  e^{O(j\log L)}\prod_{i\le j} T_i^{-1}.
\]
此时 \(j\) 可以增长。核基是 \(\prod_{i\le j}(x-a_i)\) 的单项式倍数，单列系数绝对值至多 \(e^{v/16}\)。扩张量至多 \(r e^{v/16}\)，体积损失 \(1+o(1)\)，其余投影和舍入损失由 \(\binom rj^{1/2}(3\sqrt r)^j\) 控制。\(r=j\) 时零维体积按 1 计。

由 §3 的消去多项式，
\[
 \log T_i\ge v+(r-i)h_i-\sum_{l<i}\log(2R_l)
               \ge \tfrac34 v+\tfrac12 d h_i .
\]
后式 \(d\ge4\) 时由 \(r\ge d-1\) 和 \(i\le J_0\) 得到，\(d=2,3\) 时仅有 \(i=1\) 且 \(h_i\le v/100\)。又因 \(i-1\le d/16\)，
\[
 \log(SD_i)\le v/16+(i-1)\log(2R_i)\le\tfrac14\log T_i .
\]
若 \(j=J_0\)，则 \(j\ge d/32\)。若 \(j<J_0\)，则下一点贡献至多 \(v/100+\log 2\)，故已有 \(\sum_{i\le j} h_i\ge v/24\)，用到了 \(j\log 2=o(v)\)。两种情形均有
\[
                         \sum_i\log T_i\ge L/100.          \tag{B1}
\]

现在对每一个前值决定的等差列计光滑项。绝对值小于 \(T_i^{1/2}\) 的项至多 \(2T_i^{1/2}+1\)。其余项与步长的最大公因数 \(g\le T_i^{1/4}\) 在整列固定。把这一列除以 \(g\)，每项与新步长互素。若原项光滑，商至少 \(T_i^{1/4}\)，所以它有 \(Y\)-光滑因子 \(Q\) 在
\([T_i^{1/4},Y T_i^{1/4}]\) 内。后端小于 \(T_i\)。固定 \(Q\) 给出至多 \(2T_i/Q\) 项。取 \(\sigma=Z/(100\epsilon H)\)，
\[
 \sum_{\substack{Q\ge T_i^{1/4}\\P^+(Q)\le Y}} Q^{-1}
 \le T_i^{-\sigma/4}\prod_{p\le Y}(1-p^{-1+\sigma})^{-1}.
\]
Euler 积对数 \(O(L^{1/100}\log L)\)，比 \(\sigma v\gg_C L^{1/6}\) 小。因此所求项数至多 \(T_i^{1-\sigma/5}\)。逐点数像、乘以每像重数，再用 (B1)，概率至多
\[
 \exp\bigl(O(j\log L)-\sigma L/500\bigr)
 \le \exp\bigl(-V/(10^5\epsilon)\bigr).
\]

核算并集。若 \(d<D\)，长度 \(j\le d\) 的点列数至多 \(e^{(C+o(1))V}\)，由 \(DH=(8/9)^{1/3}V\)。若 \(d\ge D\)，用
\[
 \#\{(a_i):\textstyle\prod 2R_i\le e^{v/16}\}
 \le e^{v/8}\left(\sum_{a\in\mathbb Z}(2\max(1,|a|))^{-2}\right)^j
 \le e^V .
\]
每组数字和 \(k\ne0\) 至多给一个 \(n\)。第一类 \(\sum_m m^{d-1}=O(X)\)（只取可行 \(m\)）。第二类 \(m\le e^{2CV},\ m^d\le Xe^{CV}\)。再付模板数、\(k\)、第一类的最高位和 \(d,j\) 选择，总输入上界小于 \(Xe^{-V}\)。

## 与实际构造的对应

核过 [gldanoob/int-fac](https://github.com/gldanoob/int-fac/tree/2b406e74ae68e4df1e401a34724b6bb50148b336/formal/cogentic/Cogentic) 源码中以下具体接口。

* [FixedSchedule.lean，10–27](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/formal/cogentic/Cogentic/FixedSchedule.lean#L10-L27) 给出 \(d\asymp D\)、\(\log A,\log B=O(H)\)、\(\log U=O(V)\)，根基取整。原参数表的 \(B\) 远高于命题 B 所排除的阈值。
* [Construction.lean，91–192](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/formal/cogentic/Cogentic/Construction.lean#L91-L192) 的 preliminary 与 perturb 合成 \(F\)。后者加入 \(S(x-m)(u+vx)\)。correctLower 正是减掉 \(S\) 倍基 \(m\) 数字，\(S=\ell\prod_{p\le d}p\)。对固定 \(X,m,d\)，两档位长、目标、首项和扰动坐标的所有允许选择总计 \(e^{O(V)}\)。常数项和一次项的扰动都允许依赖完整输入。\(0<|k|\le e^{O(V)}\) 在原参数证明中的对应为 [两侧 correction multipliers](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-deterministic-two-thirds.md#the-grid-its-sieve-and-its-real-roots)。
* [Marking.lean，137–140、214–225](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/formal/cogentic/Cogentic/Marking.lean#L214-L225) 先去重，再要求两个值均非零、平方自由且素因子在表内。[TryPair.lean，34–45](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/formal/cogentic/Cogentic/TryPair.lean#L34-L45) 的有效路径要求 \(2d-2\le\mathrm{free}<\#\mathrm{marks}\)，故至少 \(2d-1\) 个不同点。

由此，保留这些构造规模和通过条件的改参不能只靠更聪明的系数选择把因子基降到 \(e^{o(H)}\)。另行试除、由别的求解器取得因子、改变模板熵或去掉多点条件属于其他算法分支。
