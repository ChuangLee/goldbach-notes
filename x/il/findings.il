# [A] 发现总账的行语言渲染。正本 x/kg/findings.jsonl，生成 x/kg/findings.py
> FM-II17 :: new | why:I(1/2)+II(nu>=.1663) => C^->0 ; nu* in [.1616,.1663] | dep:arXiv:2407.14368 | tool:type-I-II-criterion
?7 FM-II17 => 前沿移动
> FM-I-alone :: dead | why:I(gamma<1) 加短 II 留出无素数的非负序列 | dep:arXiv:2407.14368 | tool:type-I-II-criterion
> LL-1.9 :: near | why:(1+1.9) 无条件 ; 1.894 Wu | dep:arXiv:2606.05224
> LL-1.4 :: near | why:WEH(.999) => (1+1.4) | dep:arXiv:2606.05224
> LL-switch :: dead | why:切换原理只给上界 | dep:arXiv:2606.05224 sec 8
> BG-siegel :: closed | why:稀疏 HL => 无例外零点 ; GRH 已定理 | dep:arXiv:2607.27282
> MM-siegel :: closed | why:弱 Goldbach 渐近 => 无 Siegel 零点 | dep:arXiv:2112.11412
> PA-7/12 :: near | why:E(X) << X^(7/12+eps) | dep:arXiv:2610.15559
> LL-Epm :: near | why:quasi-RH Theta<11/12 => E+-(N) << N^(1/2) log^100 ; RH 已定理故成立 | dep:arXiv:2610.26756
> GRV-avg :: near | why:RH <=> 平均误差 x^(3/2+o(1)) ; mod q 版 | dep:Granville 2007
> FFQ-largeq :: near | why:q 大则函数域 Goldbach ; 水平过 1/2 来自几何 | dep:arXiv:0912.1702; arXiv:1808.04001
> DEN-half :: near | why:相对密度 > 1/2 => A+A 含几乎全部偶数 ; 1/2 最优 | dep:arXiv:2405.18576
> DEN-matomaki :: near | why:密度 alpha => A+A 下密度 >= e^-gamma alpha / loglog(1/alpha) | dep:Matomaki
> TRF-example :: dead | why:密度 1-eps 的素数子集，和集漏正比例偶数 | dep:arXiv:2405.18576 | tool:TRF
> RND-as :: near | why:随机模型里根 a.s. 成立 | dep:Cramer; Hawkins
> TER-short :: near | why:三素数几乎相等 theta > 11/20 | dep:arXiv:1610.02017
> KLO-levels :: near | why:4/7 进下界筛 ; 3/5 只进上界筛 | dep:BFI; Pascadi via arXiv:2606.05224
> GEH-6 :: near | why:GEH => 6 的大倍数 n : n 或 n-2 是两素数之和 | dep:arXiv:2306.17769
> audit-holes :: infra | why:充分条件 15 , 两世界读数齐 1 ; G 无 N 对照 12 ; 开且无谓词 57 | dep:x/kg/holes.json
> lift-gap :: new | why:x/ideas 双侧统计量与 x/rev 单侧权之间缺提升 | dep:x/il/audit-R14.il | tool:glift
?6 lift-gap => 前沿移动
> II-no-shadow :: dead | why:II 算子范数行 @2^12 = -.2123 ; 有限影子 >= 2^30 | dep:x/rev/gen/R14/ii_12.json | tool:price-LP
> tau-is-FM21 :: ledger | why:tau* < 1 == FM21 的有限影子 | dep:x/rev/gen/R12 | tool:price-LP
> TRF-ledger :: ledger | why:TRF == 粗层清零不补偿 ; d=1 行 10.7..40.6 倍容差 | dep:x/rev/gen/R15/trf_16.json | tool:TRF
> glift-G14 :: new | why:G14 +.057 -> -.25..-.52 变号 | dep:x/rev/gen/R15/trf_16.json | tool:glift
?6 glift-G14 => 前沿移动
> glift-identity :: new | why:质量恒等式 1 -> .72...92 ; G 卡数据档 := 恒等式内的标号 | dep:x/rev/gen/R15/trf_16.json | tool:glift
?7 glift-identity => 前沿移动
> glift-row3-blind :: ledger | why:G10 行 3 看不见 TRF : .096 -> .08...11 | dep:x/rev/gen/R15/trf_16.json | tool:glift
> axes-one-cap :: new | why:a 轴、第三项轴、例外密度轴 == cap 曲面的三个截面 | dep:x/il/intuit-R14.il | tool:price-LP
?6 axes-one-cap => 前沿移动
> half-is-sign :: new | why:密度 1/2 == M-D 变号 | dep:x/il/intuit-R14.il | tool:price-LP
> UP-graph :: infra | why:1406 缺口 59 轨道 634 边 ; 汇点 arc-budget, exceptions, li-liu-spectral | dep:x/kg/gp/tracks.json
> UP-T2-b1 :: new | why:b1 带 n^.0625..n^.25 含 .1663 ; 六格里只 (1,1) 必要 | dep:x/kg/gp/gaps.jsonl | tool:type-I-II-criterion
?6 UP-T2-b1 => 前沿移动
> UP-1.7693 :: near | why:目标 (1+1.7693) 计数 >= .0005 | dep:x/kg/gp/gaps.jsonl
> UP-balanced-chen :: near | why:6k+4 几乎全是两个差 <= sqrt n 的 Chen 素数之和 | dep:x/kg/gp/gaps.jsonl
> UP-modcert-insufficient :: ledger | why:168 个模数证书 == I 型行逐模数版，任意档不够 | dep:x/il/upstream.il | tool:price-LP
> OA-chowla2 :: new | why:两点 Chowla ; 搬到反射对则逐点杀 Liouville 世界 | dep:OpenAI 2026-10 family 007; arXiv:2610.17090 | tool:terminal-divisor-bins
?6 OA-chowla2 => 前沿移动
> OA-signed-restriction :: new | why:筛权 == 带符号宽 b 合取组合 ; 奇偶障碍的开关引理写法 | dep:OpenAI family 112 | tool:signed-restriction
?6 OA-signed-restriction => 前沿移动
> OA-tensor-price :: new | why:cap*, tau*, 算子范数 == T_N 的三种价 | dep:OpenAI 2026-12-11 | tool:tensor-price
> OA-ERH-dedekind :: new | why:Chebotarev 行成已知数据 ; 非阿贝尔行是新一类 | dep:OpenAI 2026-12-11 | tool:price-LP
> OA-abc-explicit :: closed | why:abc 显式上界 82 页 ; 本项目 ABC 已定理 | dep:OpenAI 2026-12-11
> OA-schanuel :: closed | why:Schanuel 经周期与单值 ; 与根无直接边 | dep:OpenAI 2026-12-11 | tool:tensor-price
> OA-omega-9/4 :: near | why:下界经归约逼出指数 ; tau*, cap* 同型 | dep:Scientific American 2026-12-01 | tool:lower-bound-by-reduction
> OA-zero-detector :: closed | why:零点探测 Re s > 7/8 ; RH 已定理 | dep:OpenAI family 003 | tool:saturated-witness-zero-detector
> OA-instruments-other :: near | why:Separated-weight interpolation, Triangular polynomial cells, Latent alphabet gadget, Shared-leg entropy inequality, hole relation | dep:arXiv:2610.17090
> mining-cards :: infra | why:每结果至多三件工具 + 四档判定 => x/kg/instruments.jsonl | dep:arXiv:2610.17090
> ai-style :: infra | why:AI 引用 40% 在基础层 ; Jaccard .68 对 .37 | dep:arXiv:2611.16527 | tool:ground-up-citation
> TCS-ETH :: near | why:定宽 #SAT 次指数计数 ; 无原文 | dep:聚合站
> TCS-VPVNP :: near | why:VP != VNP ; 无原文 | dep:聚合站
> restrict-lambda :: ledger | why:lambda 限制后 = 底噪 ; I 型可见 .0002 | dep:x/rev/gen/R16/restrict_18.json | tool:signed-restriction
> restrict-parity-leak :: new | why:粗层上 1_P - 1_E2 仍有 .094 被 d in N^.25..N^.5 看见 | dep:x/rev/gen/R16/restrict_18.json | tool:signed-restriction
> reflection-blind :: new | why:反射把除数行可见度 .129 -> .0003 ; 根的障碍在反射 | dep:x/rev/gen/R16/restrict_18.json | tool:signed-restriction
?7 reflection-blind => 前沿移动
> gp:theta-reflection :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 95 | dep:x/kg/gp/tracks.json
> gp:odd-character-interference :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 112 | dep:x/kg/gp/tracks.json
> gp:frontier-type2-dyadic-matrix :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 59 | dep:x/kg/gp/tracks.json
?6 gp:frontier-type2-dyadic-matrix => 前沿移动
> gp:type2-dyadic-corner :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 3 | dep:x/kg/gp/tracks.json
?6 gp:type2-dyadic-corner => 前沿移动
> gp:signed-factor-windows :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 22 | dep:x/kg/gp/tracks.json
> gp:farey-inverse-sieve :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 37 | dep:x/kg/gp/tracks.json
> gp:dyadic-reflection :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 21 | dep:x/kg/gp/tracks.json
> gp:liouville-dilation :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 28 | dep:x/kg/gp/tracks.json
?6 gp:liouville-dilation => 前沿移动
> gp:rough-fifth-parity :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 30 | dep:x/kg/gp/tracks.json
?6 gp:rough-fifth-parity => 前沿移动
> gp:li-liu-spectral :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 19 | dep:x/kg/gp/tracks.json
> gp:frontier-spatial-sinc-conjectures :: new | why:两侧或双线性对象，不在 I 型数据的张成里 ; 缺口 5 | dep:x/kg/gp/tracks.json
> gp:arc-budget :: root | why:逐点小弧节省，与根等价 ; 缺口 21 | dep:x/kg/gp/tracks.json
> gp:minor-truncation :: root | why:逐点小弧节省，与根等价 ; 缺口 108 | dep:x/kg/gp/tracks.json
> gp:bilinear-minor-dispersion :: root | why:逐点小弧节省，与根等价 ; 缺口 3 | dep:x/kg/gp/tracks.json
> gp:vaughan-bilinear :: root | why:逐点小弧节省，与根等价 ; 缺口 6 | dep:x/kg/gp/tracks.json
> gp:selberg-large-sieve-and-power-saving :: root | why:逐点小弧节省，与根等价 ; 缺口 3 | dep:x/kg/gp/tracks.json
> gp:large-sieve-dispersion :: root | why:逐点小弧节省，与根等价 ; 缺口 4 | dep:x/kg/gp/tracks.json
> gp:unconditional-circle-milestones :: root | why:逐点小弧节省，与根等价 ; 缺口 3 | dep:x/kg/gp/tracks.json
> gp:wide-arc-signed-remainder :: root | why:逐点小弧节省，与根等价 ; 缺口 5 | dep:x/kg/gp/tracks.json
> gp:frontier-medium-arc-scales :: root | why:逐点小弧节省，与根等价 ; 缺口 8 | dep:x/kg/gp/tracks.json
> gp:ratios-conditional :: root | why:逐点小弧节省，与根等价 ; 缺口 3 | dep:x/kg/gp/tracks.json
> gp:exceptions :: near | why:平均轴或加项轴上的近邻 ; 缺口 110 | dep:x/kg/gp/tracks.json
> gp:exception-density-bridge :: near | why:平均轴或加项轴上的近邻 ; 缺口 3 | dep:x/kg/gp/tracks.json
> gp:exceptional-set-four-sevenths :: near | why:平均轴或加项轴上的近邻 ; 缺口 5 | dep:x/kg/gp/tracks.json
> gp:linnik-all-range :: near | why:平均轴或加项轴上的近邻 ; 缺口 55 | dep:x/kg/gp/tracks.json
> gp:weak-chen-bounds :: near | why:平均轴或加项轴上的近邻 ; 缺口 1 | dep:x/kg/gp/tracks.json
> gp:finite-and-ternary-bridges :: near | why:平均轴或加项轴上的近邻 ; 缺口 2 | dep:x/kg/gp/tracks.json
> gp:rh-strip-geometry :: closed | why:RH、GRH 已定理 ; 缺口 10 | dep:x/kg/gp/tracks.json
> gp:rh-zero-blocks :: closed | why:RH、GRH 已定理 ; 缺口 10 | dep:x/kg/gp/tracks.json
> gp:rh-euler-loss :: closed | why:RH、GRH 已定理 ; 缺口 10 | dep:x/kg/gp/tracks.json
> gp:rh-residue-blocks :: closed | why:RH、GRH 已定理 ; 缺口 10 | dep:x/kg/gp/tracks.json
> gp:rh-moving-weights :: closed | why:RH、GRH 已定理 ; 缺口 11 | dep:x/kg/gp/tracks.json
> gp:rh-pair-errors :: closed | why:RH、GRH 已定理 ; 缺口 10 | dep:x/kg/gp/tracks.json
> gp:rh-grh-windows :: closed | why:RH、GRH 已定理 ; 缺口 14 | dep:x/kg/gp/tracks.json
> gp:rh-central-support :: closed | why:RH、GRH 已定理 ; 缺口 11 | dep:x/kg/gp/tracks.json
> gp:frontier-grh-and-zero-chains :: closed | why:RH、GRH 已定理 ; 缺口 9 | dep:x/kg/gp/tracks.json
> gp:character-arc-windows :: closed | why:RH、GRH 已定理 ; 缺口 9 | dep:x/kg/gp/tracks.json
> gp:deuring-heilbronn-and-25b-cert :: closed | why:RH、GRH 已定理 ; 缺口 2 | dep:x/kg/gp/tracks.json
> gp:modulus-certificates :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 168 | dep:x/kg/gp/tracks.json
> gp:major-arc-model-assembly :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 4 | dep:x/kg/gp/tracks.json
> gp:arc-perturbation :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 7 | dep:x/kg/gp/tracks.json
> gp:rational-model :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 10 | dep:x/kg/gp/tracks.json
> gp:bv-endpoint-split :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 1 | dep:x/kg/gp/tracks.json
> gp:explicit-sieve-analytic-inputs :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 46 | dep:x/kg/gp/tracks.json
> gp:explicit-skirt-inputs :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 8 | dep:x/kg/gp/tracks.json
> gp:explicit-major-and-ten-billion :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 2 | dep:x/kg/gp/tracks.json
> gp:series :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 13 | dep:x/kg/gp/tracks.json
> gp:residues :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 10 | dep:x/kg/gp/tracks.json
> gp:progressions :: ledger | why:大弧与 I 型档数据，任意精度留世界 ; 缺口 16 | dep:x/kg/gp/tracks.json
> gp:representations :: infra | why:定义与搬运 ; 缺口 111 | dep:x/kg/gp/tracks.json
> gp:powers :: infra | why:定义与搬运 ; 缺口 11 | dep:x/kg/gp/tracks.json
> gp:fourier :: infra | why:定义与搬运 ; 缺口 13 | dep:x/kg/gp/tracks.json
> gp:integrals :: infra | why:定义与搬运 ; 缺口 12 | dep:x/kg/gp/tracks.json
> gp:finite-rfc-second :: infra | why:定义与搬运 ; 缺口 8 | dep:x/kg/gp/tracks.json
> gp:finite-rfc-third :: infra | why:定义与搬运 ; 缺口 50 | dep:x/kg/gp/tracks.json
> gp:finite-rfc-fourth :: infra | why:定义与搬运 ; 缺口 3 | dep:x/kg/gp/tracks.json
> gp:effective-threshold-bridge :: infra | why:定义与搬运 ; 缺口 2 | dep:x/kg/gp/tracks.json
> gp:frontier-moment-antispike :: dead | why:上游已反驳或退役 ; 缺口 18 | dep:x/kg/gp/tracks.json
> gp:deep-moment-refutation :: dead | why:上游已反驳或退役 ; 缺口 1 | dep:x/kg/gp/tracks.json
