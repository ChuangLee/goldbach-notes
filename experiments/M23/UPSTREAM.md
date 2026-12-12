# M23 · goldbach-proofs · 2026-12-12T17:18:46Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/1265766b339fe74deddbc3c2d53a7bc9d615ff52...f642611fa698d901ad43be2548945f13b8fe9715) 共 37 次提交、82 个文件。新增 Lean 文件 81 个，Goldbach 5、EmberEdisonNumberTheory 4、Erdos 12、LonelyRunner 3、Tfc 41、Vizing 16。另有 nginx 配置改动。比较页中行数为零的 49 项已按文件补读。ROADMAP、gaps、checkpoint 和已引命题均未修改。28 个顶层命题按原条件、量词和版本加入[引用账本](../../x/goldbach-proofs.json)。

## [引用] Goldbach 目录的五个数位输入

[Vdp2ArchimedeanHybridCor](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/f642611fa698d901ad43be2548945f13b8fe9715/lean/Conjectures/Goldbach/Vdp2ArchimedeanHybridCor.lean#L554-L554)。整数底 b≥3，数位集 A 含 d₁、d₂，且 gcd(|d₁−d₂|,b)=1。存在 C,η>0，对一切 k≥4、整数移位 h₀、满足 gcd(|a₀+h₀|,b)=1 的最低位 a₀ 及模 b^k 的本原 Dirichlet 特征 χ，取 E 为 [0,b^k) 内最低位为 a₀、其余 k−1 位均在 A 的整数。将 χ(x+h₀) 的共轭乘 exp(2πiαx) 后在 E 求和，对任意实数 α，其模长至多 C(b^k)^(−η)|E|。把指数因子换作任意模 q≥1 的本原 Dirichlet 特征 ψ(x)，上界再乘 √q。

另接入 [Vdp2CompositeConductorWaring](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/f642611fa698d901ad43be2548945f13b8fe9715/lean/Conjectures/Goldbach/Vdp2CompositeConductorWaring.lean#L1045-L1045) 的乘积表示、[Vdp2HistogramAndMarkovCor](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/f642611fa698d901ad43be2548945f13b8fe9715/lean/Conjectures/Goldbach/Vdp2HistogramAndMarkovCor.lean#L1070-L1070) 的直方图与相邻位限制、[Vdp2KloostermanAndWeylCor](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/f642611fa698d901ad43be2548945f13b8fe9715/lean/Conjectures/Goldbach/Vdp2KloostermanAndWeylCor.lean#L1195-L1195) 的两类相位、[Vdp2ShiftedC2Factorization](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/f642611fa698d901ad43be2548945f13b8fe9715/lean/Conjectures/Goldbach/Vdp2ShiftedC2Factorization.lean#L14-L14) 的移位分解。各自的底、原始性、位长与整除条件按链接中的完整命题逐项取用。

[二次幂移位支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5be7420f56e9662b1a3ed38978eac6f57e361d40/research/change-sets/sparse-binary-shifts.json) 的 L-goldbach-binary-shift-thirteen 引用 Heath-Brown–Puchta 定理 1。存在 N，对所有 n≥N 的偶数，有素数 p,q 和 e ∈ ℕ¹³，使 n=p+q+∑ⱼ 2^(eⱼ+1)，指数允许重复。该支线将零移位与正移位邻居分开。

## [灵感] 同一位置换两次读法

移位分解固定低位前缀，将可变部分与倒序位配对。想移植的是让同一地址承载两个有顺序的动作。若把接缝里的标记当标量，顺序信号直接消失。M23 让接缝外共用 H，接缝内独用 R。先看未切开时的两串能否整表重合，再看切开后同一格的 RH 与 HR 系数是否相反。这样只用两个字就能区分次序效应与权重变化。见 [operator.json](operator.json)。
