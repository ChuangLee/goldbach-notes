# [B] X128 · 连续禁位，两岸可不同密度 [推过]

[Angel 等](https://projecteuclid.org/journals/electronic-communications-in-probability/volume-18/issue-none/Avoidance-Coupling/10.1214/ECP.v18-2275.pdf#page=3)定理 3.1 的六态按 0 在左、在右、皆不在合并。三行分别为 $(1,1,1),(0,1,2),(2,1,0)$ 除以 3，正是临界密度的逐轮三态链。引理 5.2 和 5.3 覆盖向下稀释。[Bates–Sauermann](https://arxiv.org/pdf/1712.00210#page=2)定义 3.1 取两人即相邻禁位，定理 1.1 的界容许 $p=.35$。

取 $0<a,b<1$。各自 iid 的 $X,Y$ 成功率为 $a,b$，要求 $Y_i=1$ 时 $X_{i-r+1},\ldots,X_i$ 全零。设 $q=1-a,t=1-b$。存在这样的耦合当且仅当
$$
q^r-b\sum_{j=0}^{r-1}q^j t^{r-1-j}
=t^r-a\sum_{j=0}^{r-1}q^j t^{r-1-j}\ge0.
$$
等密度即 $p\le 1/(r+1)$。

**必要。** 长 $n$ 的 $X$ 没有连续 $r$ 零的概率 $u_n$ 至多 $t^{n-r+1}$。按首次 1 分解，$n\ge r$ 时 $u_n=a\sum_{j<r} q^j u_{n-1-j}$。正根 $\lambda^r=a\sum_{j<r}q^j\lambda^{r-1-j}$ 唯一，归纳 $u_n\asymp\lambda^n$。故 $\lambda\le t$。

**充分。** 依次读 $X$ 并在线输出 $Y$。已见输出条件下，记 $f_l$ 为上一步 $X$ 以至少 $l$ 个零结尾的概率，$f_0=1$，初始以独立的过去给 $f_l=q^l$。当下满足 $r$ 零时，按 $b/(q f_{r-1})$ 的独立币出 1。否则出 0。于是每步给定旧输出，出 1 的概率都是 $b$。

出 1 时各 $1\le l\le r$ 的 $f_l$ 置一。出 0 时由条件概率同时更新为 $(q f_{l-1}-b)/t$。令 $F_0=1,F_l=(qF_{l-1}-b)/t$。题设正是 $F_r\ge0$，各 $F_l$ 单调递减且至多 $q^l$。归纳 $f_l\ge F_l$，故抽取率全程合法。双侧平稳版由平移平均取极限。更新只须记最近 $r$ 个输出，外加当前的 $X$ 窗。

[击中可行窗的过程](https://www.numdam.org/item/AIHPB_2006__42_2_223_0.pdf#page=3)不具 Liggett–Steif 定理 1.2 所需的向下 FKG，$r=2$ 时给定中窗不合格，相邻两窗各可能合格却不可能同时合格。[Spinka](https://arxiv.org/pdf/2506.04797#page=7)定理 2.1 对禁位并集的齐次参数在 $r=2,a=1/3$ 时给出的最小上支配密度 $2\sqrt{2/3}-2/3$ 高于 $2/3$。非连续禁位会破坏尾零的嵌套关系。
