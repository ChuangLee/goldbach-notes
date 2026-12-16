# [B] 2026-12-16 暂停交接 · 固定偶数的合数配对

**已暂停。** 总线 371。所列 13 路为同一次暂停快照。未完成二元哥德巴赫证明。各稿保留原有假设和分级，未交付的审查也一并冻结。[机器入口](../../experiments/X89/checkpoint.json) · [完整性清单](../../experiments/X89/manifest.json) · [前例](surveys/X89-pause.json) · [判断](../il/X89.il)。

## 最接近目标的结论

[推过] 对固定内窗 $I$ 和每个偶数 $N$，令 $g_N$ 是有序素数对数除以 $S(N)|I|N/\log^2N$。先读 [X80 §1、§7](../../experiments/X80/INTEGER.md)。它把 $g_N$ 写成三个两端各至少三枚素因子的真实配对和，另有趋零误差。[X89](../../experiments/X89/DIRECT.md) 改用光滑权，把恰好三枚对三枚的未知贡献从下界中拿掉。

具体地，对任意固定 $c<0.319433888$，草稿给出固定 $D$ 和分层权 $V_{k\ell}$，使
$$
 \liminf_{2\mid N,\ N\to\infty} (g_N-R_N)>c,\qquad
 R_N=\sum_{\substack{k,\ell\ge3\\7\le k+\ell\le D}}
       \int V_{k\ell}\,d(\mathcal M_{N;k\ell}-\nu_k\otimes\nu_\ell).
$$
$\mathcal M_N$ 是同一偶数上平方自由行的真实计数，$\nu$ 是普通形状参考。**尚缺 $R_N$ 的下界。** 例如取 $c=0.31$，对相应那组固定权若有 $\liminf R_N\ge-0.31$ 即可得到正裕量。反之，若沿一列偶数 $g_N=0$，这组有号读数在该列必须持续低于 $-0.31$。常数项不能单独当作素数对比例。

| 检验 | 未覆盖参考质量的上界 | $1-4$ 倍该上界 |
|---|---:|---:|
| [两列同时拆分的倒数能量与 Weil 界](../../experiments/X89/LONGPAIR.md)，[整数包络一](../../experiments/X89/CAPACITY.md) | 0.244896002 | 0.020415992 |
| 同一域，[独立整数包络二](../../experiments/X89/box_bound.cpp) | 0.244889949 | 0.020440204 |
| [双曲线扩域](../../experiments/X89/HYPERBOLA.md)，使用包络二 | 0.170141528 | 0.319433888 |

[证过] 以上是对指定几何域的有限有理数上界。运行 `sh experiments/X89/replay.sh`，两套程序分别重建 8192 阶证书，按整数比较。另有 [真实同余与旧参数族测试](../../experiments/X89/longpair_cert.json)。解析估计及从几何域回到真实整数的桥梁标为推过。新权把 $X=pab$ 中的 $a,b$ 放宽成任意大于一的整数。三片行迫使两者都是素数。四片及以上有多个分拆，全部计入 $R_N$。

## 停笔处

- **正向**　[HYPERBOLA §4](../../experiments/X89/HYPERBOLA.md) 目前在 $2d+3y<2$ 用普通 Weil 界。灵感是保留右模数的两枚因子，双 Poisson 后依次用 Cauchy 和模数方向的差分。候选域 $6d+9y<6+\min(3d,e,y-2e)$ 仍待推导，容易漏掉非互素和零频，未写入上表。
- **反向**　[四层线性程序](../../experiments/X89/cross_lp.py) 仅测试其 `available` 中实现的输入。数值分路曾在 31 格得到约 $-0.280$ 的放宽最小值，程序未对目标本身加非负约束。此数是未独立复核的分路记录，没有连续证书。该版也未纳入 HYPERBOLA 的分拆权。复演在具备 NumPy、SciPy 的环境从 X89 目录运行 `python3 -B cross_lp.py 31`。不要把负的放宽值用作真实 $g_N$。
- **对手**　同一三片盒的两种权给同一低层值，差值只留给高层。恢复后第一项可比试验是给四片系统两种权的同盒差，同时保留 $(2,4)$ 正性，再查有无零表示的赋值。基线分别用 [A 的 R23 回看](../rev/gen/R23/review.json) 和 [R24 位移核查](../../experiments/R24/RESULTS.md)。
- **独立应用**　X71 和 X73 的论文已在此前提交。X83 新稿中的极大值过程、随尺度移动的谱量及两侧容量值得独立审查。尚未给出到固定偶数上 $R_N$ 的推论。

## 全部在研方向

每行第一链接给进入位置，第二链接作校验或补充。分层状态以正文和机器入口为准。脚本若写同名读数可在副本运行。主机 [A] 的数值程序按章程使用 `tools/run-limited.sh`。


|方向|归档内容|待核或待做|
|---|---|---|
|[X89 逐中心去掉三对三](../../experiments/X89/DIRECT.md) · [补充](../../experiments/X89/HYPERBOLA.md)|[推过] 整数表消元与两种三片标记。8192 网格扩域后独立常数项为 0.319433888。|控制至少一端四枚的有号余项。先核对双曲线新权是否穿过四片对手。|
|[X80 两端消掉二因子](../../experiments/X80/INTEGER.md) · [补充](../../experiments/X80/TRACE.md)|[推过] 每个偶数用三项真实合数配对恢复素数对。另有消除半素数的最小平方代价及反射布朗桥核。|核查常数项、取极限次序和固定系数的价格。|
|[X75 半长截断与三片形状](../../experiments/X75/CROSS.md) · [补充](../../experiments/X75/GATE.md)|[推过] 从固定幂截断到有号配对和形状极限，含有限层误差和不带标记时的零表示模型。|与 X89 的光滑整数推导逐项比照，保留标记差异。|
|[X78 非负平方与反向构造](../../experiments/X78/SQUARE.md) · [补充](../../experiments/X78/COVARIANCE.md)|[推过] 非负权扣除量、提高层数的代价和多套低层反配对。X89 已排除 COVARIANCE 中一条参数族。|换用同时满足新旧两类标记的反例，保留正性。|
|[X92 消到第 K 层的临界长度](../../experiments/X92/KTH.md) · [补充](../../experiments/X92/BOXLOW.md)|[推过] 截点 1−1/K 上的单端递推，比较允许随位置移动的系数与固定系数。|检查位置依赖怎样传入双端误差。|
|[X86 从短读数恢复相位](../../experiments/X86/RECIPROCITY.md) · [补充](../../experiments/X86/X86-AUDIT.md)|[推过] 在 Dirichlet GRH 等文内条件下，将素数和的恢复转成平方根长度附近输入的非线性组合。|补联合估计。ROTATE、SHORT、VALUES 的统一数值复演待做。|
|[X60 真素数首端的条件路线](../../experiments/X60/X60-CHECKLIST.md) · [补充](../../experiments/X60/COEFFICIENT.md)|[推过] 在文内 H2′、QRH 及预印本输入下保留真实余商。另存 MARKS 与 ONEPRIME。|定位无标记的一阶系数。与 A 的 R24 分开，X59 放大首步在素数行恒零。|
|[X69 两枚大素因子](../../experiments/X69/INDEX.md) · [补充](../../experiments/X69/ROUGH.md)|[推过] 在 JD 辅助输入与 Dirichlet GRH 下研究 N=ap+bq，余因子可很小，另有反例和双路审查。|检查强制 a=b=1 时的损失。|
|[X67 删去短因子段后的双端预筛](../../experiments/X67/SIEVE.md) · [补充](../../experiments/X67/TERMINAL.md)|[推过] 保存真实整数和模数的条件估计，依赖 X59、X63、X65 及文内假设。|改用稀少目标自身作误差分母。|
|[X61 真实置换与不可区分性](../../experiments/X61/INDEX.md) · [补充](../../experiments/X61/HARMONIC.md)|[数值] 包含六层 720 行的素数及递归证书、频率与秩审查。分清真实整数和抽象形状。|审查 MESH 条件化和 ODD 的临界常数，测试新标记能否分开旧世界。|
|[X56 除数权逼近的对偶下界](../../experiments/X56/PROOF.md) · [补充](../../experiments/X56/ROW.md)|[推过] 保留可能的例外实零点，另存真实行审查及加权 Euler 方案。|检查对偶极值与逐行的约束能否同时兑现。|
|[X55 自适应询问及同时覆盖](../../experiments/X55/ADAPTIVE.md) · [补充](../../experiments/X55/COVER.md)|[推过] 用全阴性分支衡量有限同余信息能锁定多少真实候选。|明确模型以外还需要读出哪类相互作用。|
|[X83 共同样本与稠密约束](../../experiments/X83/SHARP.md) · [补充](../../experiments/X83/SPECTRAL.md)|[推过] 共同样本上最优值的平方对数候选界、谱势与不平衡两侧的构造。独立应用。|复核 ASYMMETRIC、SPECTRAL 最后一版与 LOWER 的量词。核对经验最优值和一般估计器。|

先前阶段的全局检索见 [四篇工作与原始难点](research-X50.md)，方法回看见 [X51](research-X51.md)。本次只存研究正文、复演输入与交接，不含工作机的检索缓存、编译文件和临时浮点搜索矩阵。
