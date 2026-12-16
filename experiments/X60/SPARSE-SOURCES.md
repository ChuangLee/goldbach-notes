# 稀疏化前例与证据边界

[B] 2026-12-16。只计实际可读到的文字。检索索引 sparse-search.json 内未在这里展开的条目只看到题录或搜索片段。下称第几页皆指 PDF 页序。

## 直接输入

1. [Wren Aquila, Möbius and Liouville on prime complements in arithmetic progressions](https://hexagonmath.org/pdf/2612.00985v1#page=1)，2026-12-10，Hexagon 2612.00985v1。读第 1–4 页摘要、定理 A、推论 1、定理 B、不同足够前件、与 Lin 及 Karalis–Cleveland 的比较。定理 A 的签名模数和对每个平方自由模数子集、每个模数可另指定前缀终点和小模约束。输入 (I) 需要 QRH(7/8) 与 Guo 所记 H2′，即 Lü–Wang–Wu v1 的 §§4.2–4.7 及附录 A 中指定行列式推导。输入 (II) 另需要 Guo v2 仿射行列式论证。二者声明的相对节省分别为 $c<1/10$ 与 $c<1/2$。定理 B 的无素数替身说明仅凭这些汇总量的局限。
2. 本稿实际取该预印本[第 4 页 Lemma 2.1 (3)](https://hexagonmath.org/pdf/2612.00985v1#page=4) 的 (I)，没有用定理 A 的终点结论替代。读了第 4–5 页的定义、$Z,U,V$、单位删除，第 6–12 页检索了核线、signed edge 和共用标记的技术位置，第 12–14 页检索了 (II) 改变带下界的说明和大弧结尾。未逐式复核上游行列式证明，故明确把 (3) 作为外部输入。
3. 同稿[第 15–17 页 Lemma 3.1、式 (3) 的使用及 Lemma 4.1](https://hexagonmath.org/pdf/2612.00985v1#page=15)，读网格随机相位与有界收敛、非空模式、去平方、Mellin 分离、共同余商 Cauchy、双根 Selberg 筛的全段。第 18–20 页读 Lemma 5.1 的声明和粗外因子、预筛截断与交叉进展的处理。第 32–33 页参考文献 [13]、[15]、[19]–[24] 只用于追索。本文用乘子上界筛控制遗漏质量，未从原定理 A 引出稀疏层。
4. [G. Lü, Z. Wang, J. Wu, On the Hardy–Littlewood–Chowla conjecture，v1](https://arxiv.org/pdf/2610.20242v1#page=4)，读第 4–5 页 §2.2、(2.1)–(2.3) 与命题 2.1。$T_1,T_2$ 内层权为 $\log$ 与常数，$T_3$ 长长系数为粗 Möbius 和 $c_V$。此处使用筛版恒等式。没有从 v2 倒推 v1 的行列式估计。
5. [Ernvall-Hytönen–Palojärvi, Explicit bound for the number of primes in arithmetic progressions assuming the Generalized Riemann Hypothesis](https://arxiv.org/pdf/2003.01925#page=2)。读第 1–3 页的引言、定理 1、3 及后者的 $R_1(q)$ 分段。定理 3 对 $q\ge3$ 和互素类给 $\psi$ 的显式 GRH 界，在本稿尺度归并为 $O(\sqrt T L^2)$，再扣素数幂即可。模 1、2 可用模 3 分解与去掉素数 2、3 得到。此前由 AMS 入口未取到正文。

## 与主命题重叠的文献

* [Aquila, Conditional results at N−p，2611.00959v1](https://hexagonmath.org/pdf/2611.00959v1#page=1)。读摘要、第 1–4 页定理 A–D 及 RE 的使用位置。定理 B、C 已有逐目标双素 $p+aq=N$、$a$ 为每个给定带各一枚的主项，分别是次幂与多对数带，另有相应的 RE 前件。单一带族和双素主项这一目标早已明确。本文 (T) 的区别是可精确加权全部未抽乘子整数，且 (B) 研究实际稀疏层的外部联合分布。这一区别还须与其他版本核对。
* [《Formalized proof of Ω(N−p)=27 in Lean 4》](https://hexagonmath.org/pdf/2612.00982v1#page=1) 的第 1–2 页，核其输入、与 RE 及 K1、K3 的对比。另读 [KcOmegaTargetLowerJ8.lean](https://raw.githubusercontent.com/CGandGameEngineLearner/goldbach-proofs/main/lean/Conjectures/Goldbach/KcOmegaTargetLowerJ8.lean) 的 imports、glue 各入口、末段实际定理声明第 214–231 行。其命题以固定零自由半平面为条件，每个固定 $j\ge8$ 给正的常数倍下界，包含平方自由。未取到若干导入文件，也没有本地构建。main 链接可能更新，旧固定版本的 GitHub 页本次未能打开。
* [Karalis–Cleveland K1 v4](https://zenodo.org/records/24915629/files/A-bilinear-estimate-at-a-Goldbach-target.pdf#page=20)、[K2 v2](https://zenodo.org/records/24891561/files/One-residue-class-for-almost-all-moduli.pdf?download=1)、[K3 v4](https://zenodo.org/records/24925633)，原记录、直接 PDF 或 DOI 经工具未取到正文。**间接**读当前工作树 notes/14-long-quotient.md 第 187–188、205 行，notes/15-trajectory.md 第 5、58、120–169 行的相关表格，notes/16-four-variable.md §2、§4。K1 的七带应用和更一般共同余商权，K2 的逐目标普通进展与 $\mathrm{PD}(1)$，K3 的固定 $j\ge8$ 下界、目标平均的二素层均与目标有关。另从 [GitHub issue 9202](https://github.com/CGandGameEngineLearner/goldbach-proofs/issues/9202) 检索摘录定位 K3 推论 1.15 的过渡范围。没有从这些文字判定 K3 对任意慢增长的 $j$ 有无 (A)、(B) 或相同的形状结论。未把原稿不可打开解释为结论欠缺。
* [OpenAI, The Poisson–Dirichlet law for prime predecessors](https://mathcommunity.github.io/oai-math-revised/papers/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/paper.pdf#page=1)，经 [索引](https://mathcommunity.github.io/oai-math-revised/papers/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/) 打开，读前两页、目录、第三页定理 1.1 的开头与摘要。主变量 $p-1$ 的有序对数因子分布，未把它直接移到 $N-p$。主分路另有对该技术的前例记录。
* [Aquila, Both Liouville signs at a fixed even total with a prime or semiprime summand](https://hexagonmath.org/pdf/2611.01153v1#page=1) 读摘要和前 2 页的合并样本。源为素或两枚足够大素数的积的并集。这里只取素源。另读 Pouly 的联合光滑阈值、Corrádi–Kátai 形式化稿，范围见 JD-SOURCES.md。

## 未覆盖

尚未逐稿核对 K1–K3 的最新版本与 Lean 源文件对复杂权的具体量词。未穷尽各类微观 Sathe–Selberg、Gibbs 条件抽样或反射素数的伴随因子分布。本文给出明确的独立推导及可核对的条件，没有把未覆盖的范围当作创新证明。
