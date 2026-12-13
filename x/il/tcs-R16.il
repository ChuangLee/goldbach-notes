# [A] R16 OpenAI 12-11 手稿与近期 TCS 方法里可搬的。来源均为二手摘要
> 筛权 == 宽 b 合取式的带符号组合 ; 固定 n mod 小素数 == 随机限制 | why:d 整除 n 是 omega(d) 个条件的与 | tool:signed-restriction
?6 奇偶性障碍 == 带符号组合在限制下塌成常数的开关引理 ; II 型数据 == 深度 3 , 引理失效处 | tool:signed-restriction | smell:Hastad 开关引理对 parity
?5 CH2 ~> 反射对 (n, N-n) : terminal-divisor-bins == 价格 LP 里 d 近 sqrt N 的行 | tool:terminal-divisor-bins price-LP | dep:arXiv:2610.17090
> CH2r => kill world:liouville 逐点 | why:Liouville 世界正是反射两点相关不消 | tool:world-signature
?5 cap*, tau*, 算子范数 c == 同一张量 T_N 的三种价 | tool:tensor-price price-LP | smell:OpenAI 由 omega 的张量几何走到超越数
?4 TRF == T_N 的零切片 ; 三色无和集的切片秩界给 TRF 去掉密度的下界 1/log z | tool:tensor-price TRF
> tau* < 1 == 由世界计数逼出的指数 | why:数据档 D 下无素数世界存在 => 任何证明的数据档 > D | tool:lower-bound-by-reduction price-LP
?4 Chebotarev 行（次数 <= log N）^ I 行 => X01 @2^14 过零 | tool:price-LP | smell:T 行在边界，非阿贝尔行是新方向
?3 r(N) == 宽 b 公式的解数 ; 定宽 #SAT 的次指数计数 ~> r(N) > 0 的证书搜索 | smell:ETH 反证的传闻，来源弱
+8 价格 LP 加 Chebotarev 行（三次、四次域的分裂型）读 pi 与 X01
+7 开关引理版奇偶障碍：对 I 型权做随机限制（固定 mod p<=z），量塌缩率 ; 对 II 型同量
+5 每个树节点挂至多三件工具，il.py tools 给工具 × 问题表
> ERHD => Chebotarev 行成为已知数据 ; 非阿贝尔行不在 Dirichlet 行的张成里 | dep:OpenAI 2026-12-11 | tool:price-LP
> 图谱度量 := 引用落在基础层的比例 ^ 与上游图的 Jaccard | tool:ground-up-citation | dep:arXiv:2611.16527
~ 限制到 mod 2310 后被剩余类解释的方差 : 1_P = .369 , 粗层指标 = .787 , lambda = .010（底噪 .009）, 粗层上 1_P - 1_E2 = .009 | src:x/rev/gen/R16/restrict_18.json | N:2^18 | tool:signed-restriction
~ 限制后残差被 I 型素除数行（d <= sqrt N）看见的比例 : 1_P = .129 , lambda = .0002 , lambda 乘粗层 = .071 , 粗层上 1_P - 1_E2 = .094 , II 型指标 = .074 , 1_P(N-n) = .0003 | src:x/rev/gen/R16/restrict_18.json | N:2^18 | tool:signed-restriction
> 反射 n -> N-n 把 1_P 的残差对 n 的除数行的可见度从 .129 压到 .0003 | src:x/rev/gen/R16/restrict_18.json | why:障碍在反射，不在奇偶
?6 根的障碍 := 反射后除数行失明 ; 奇偶障碍是它在粗层上的 9% 余量之外的部分 | smell:.0003 对 .094
> lambda @限制 = 底噪 ; 粗层上的奇偶差不塌：9.4% 仍被 d in N^.25..N^.5 的行看见 | why:d 整除粗数则因子数被钉 | src:x/rev/gen/R16/restrict_18.json
