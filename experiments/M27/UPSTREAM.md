# M27 · goldbach-proofs · 2026-12-12T20:00:21Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/3f188efcddb7fa9a5d9a3537268d5eca10d017ca...b73e1c43abaeb1531c8934f704a958de594cb6ab) 到 300 个文件截断。按合并点拆作[第1段](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/3f188efcddb7fa9a5d9a3537268d5eca10d017ca...069dade103887db7a2de7806340137a835ee5da6) 32 次提交、271 个文件和[第2段](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/069dade103887db7a2de7806340137a835ee5da6...b73e1c43abaeb1531c8934f704a958de594cb6ab) 34 次提交、64 个文件。合计 66 次提交，335 个新增 Lean 文件，Goldbach 180、TwinPrimes 76、Erdos 36、EmberEdisonNumberTheory 27、Tfc 15、Cuts 1。252 项行数为零，按文件补读。49 个顶层命题逐个核对提交 ID，其中 39 个在 Goldbach 命名空间。原文条件和量词按行链接录入[版本账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和此前引用文件无改动。

## [引用] ABC 的三个入口

令 a、b、c 为正自然数，按原命题集合 {a,b,c} 上的不同元素两两互素，a+b=c。R 是 abc 的不同素因子之积。任取实数 ε>0。

- [OaiDec12B01AbcVariantsLtConstantMul](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/b73e1c43abaeb1531c8934f704a958de594cb6ab/lean/Conjectures/Goldbach/OaiDec12B01AbcVariantsLtConstantMul.lean#L36-L42) 给出存在 K，对所有这样的三元组有 c<K R^(1+ε)。
- [OaiDec12B02Abc](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/b73e1c43abaeb1531c8934f704a958de594cb6ab/lean/Conjectures/Goldbach/OaiDec12B02Abc.lean#L57-L62) 给出 R^(1+ε)<c 的三元组只有有限多个。
- [OaiDec12B03AbcVariantsQuality](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/b73e1c43abaeb1531c8934f704a958de594cb6ab/lean/Conjectures/Goldbach/OaiDec12B03AbcVariantsQuality.lean#L93-L99) 给出 log c / log R > 1+ε 的三元组只有有限多个。

## [引用] 同一条核估计上的两种常数

[signal 的 refute 提交](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/72a7965f5d689b37de3a4b2e1f0b85f98445337a) 按 [Refute03403305e02b3a7b84ea1c2f](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/b73e1c43abaeb1531c8934f704a958de594cb6ab/lean/Conjectures/Cuts/Refute03403305e02b3a7b84ea1c2f.lean#L7-L34) 的整体否定式记录。[FixedEvenRatiosDilatedKernelFive](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/b73e1c43abaeb1531c8934f704a958de594cb6ab/lean/Conjectures/Goldbach/FixedEvenRatiosDilatedKernelFive.lean#L113-L140) 则给出成立的整组结论。两段从全称量词起逐字比较，唯一改动在 U(D,0) 的上界，首项从 3C²T 改成 5C²T。后续调用取 five。

按原文的 mass、m、L、J、U，取实数 B≥1、C,c>0、N≥2、v,r,K≥0 和实数 T，6C²T≤cB。W 可测，在 x≥0 上取值于 [0,CB]，在 x≥1 上 W(x)≤C/(B x^2.04)。D 和 P 在每个自然数处给出有限测度。m 可求和且总和 ≤T。记 E=vL²r/N²+KL³/√N。要求 mass(D,1)≤E 且 W(x)W(1−x) 在 [0,1] 上对 P(1) 的积分 ≥cB。此时 U(P,0)≥cB/2，U(D,0)≤5C²T+C²B²E，对每个 τ≥0 两个 J 均可求和且 |U(D,τ)|+|U(P,τ)|≤24C²B²T exp(−1.04τ)。

## [引用] 回接 M26

[LiuSmoothBreverse](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/b73e1c43abaeb1531c8934f704a958de594cb6ab/lean/Conjectures/Goldbach/LiuSmoothBreverse.lean#L790-L823) 接受 GRH、Minus、Plus，输出 [M26](../M26/UPSTREAM.md) 的 FF。沿用原文 Good、V、S、J。Minus 对每个 Good 权 W 和实数 ε>0，存在 C>0 和实数 X₀，对每个实数 X≥X₀、每个正整数 h，Σₘ V(m+h)V(m) W((m+h)/X) conj(W(m/X)) 与 X S(h) J(W,h/X) 之差的模至多 C X^(1/2+ε)，m 遍历自然数。Plus 保留 M26 的同一量词。

## [灵感] 固定观察集

[2026-11-28 双短窗支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/abfbf972138b0c5f6c737aa510c6132dbd6580e5/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-thin-prime-reservoir.json) 的 thin-prime-reservoir 任务把同一个稀疏素数集放进所有窗口。值得移植的是固定选择之后再观察各窗的异常能否共享原因。单个窗口内临时挑点会把这条信息抹掉。

M27 让固定的 44 对检测停顿，再从另一组配对中选一次附加读数。若两侧都静止，加读无效。若一侧藏有变化，附加读数可以让整组异常改道。选择时只看两条独立变化，试验时读全部六个入口。见 [M27](RESULTS.md)。
