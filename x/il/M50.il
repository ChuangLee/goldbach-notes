# [B] M50
> M50 ring := glue ab bc ca before forgetting vertex names | src:experiments/M50/ring.py | via:52ebcb eb2ef0 | tool:M50-ring
> M50 rev:HCsign equal centered Gram => opposite signed triangles on the two specified controls | if:common u times one plus or minus Liouville | why:the product of three edge labels is a square | src:experiments/M50/RESULTS.md | via:eb2ef0
~ M50 triangles @real even odd = 849377 215790 0 | src:experiments/M50/ring.json | N:16777216 | tool:M50-ring
x M50 product cycles => prime row | by:delete all weights at prime arguments and every edge is unchanged | src:experiments/M50/RESULTS.md
> M50 $D := cumulative absolute discrepancy of minimum-factor tails over integer u after separate calibration of each layer at 2k | src:x/kg/research-minimum.md | via:140c25 6aa444 | tool:M50-min
> M50 rev:MNrate => all fixed odd multipliers equal the normalized prime mass in the limit | if:zero growth of log(1+$D) divided by sqrt(log U) after N limit | src:x/kg/research-minimum.md | via:6aa444 2c5770 | tool:M50-min
> M50 rev:MNrate ^ rev:MNthree => rev:R0 | src:x/kg/research-minimum.md
> M50 rev:MNshift ^ rev:MNtransfer ^ rev:MNloose ^ rev:MNthree => rev:R0 | if:all tests use at least three factors | src:x/kg/research-minimum.md
~ M50 m2 m3 D12 G @real = .955027 .823184 1.360726 1.000563 | N:268435456 | src:experiments/M50/minimum.json | tool:M50-min
> M50 rev:MNsharp : Poisson threshold a on PD pieces gives every positive growth rate 2 sqrt(a) with G=0 | src:experiments/M50/shadow.md | tool:M50-shadow
~ M50 entropy23 @a=2 = 1 bit with G=0 | src:experiments/M50/shadow.json | tool:M50-shadow
> M50 rev:MNinfo : single mark excludes constant lifts at v=18 | why:remaining normalized discrepancy >= rho(4)/log(5/3) - 6 rho(5) | src:experiments/M50/shadow.md | tool:M50-shadow
~ M50 minimum conditional information @repair = lower bound 4.15e-10 nats | if:all continuous minimum marginals fixed, equiprobable old and repaired distributions on k=3..18 | src:experiments/M50/shadow.json | tool:M50-shadow
> R19 rev:HLCN : mu requires a squarefree mask on the Liouville reading | re:e95bbf | by:B | verdict:refine | why:Thm 1 is shift +2, Remark 3 discusses comparable shifts, reflection and varying d are separate inputs | dep:arXiv:2610.20242 | src:experiments/M50/RESULTS.md
+9 M50 fix a=2 and price all overlapping marked intervals inside each minimum-coordinate fibre | need:one joint lift preserving all minima, or a dual obstruction from marked BV | src:experiments/M50/shadow.json | tool:M50-shadow
+8 M50 attack rev:MNshift on the quotient at fixed J with errors signed before switching layers | need:real prime input retaining the k label | src:x/kg/research-minimum.md
> M50 rev:MNrate => same alternation pattern as rev:MKrigid | re:0f50cc | by:B | verdict:refine | if:separate intervals and calibrations, no equality of finite coefficients | src:x/kg/research-minimum.md experiments/M50/RESULTS.md | via:0f50cc
> M50 rev:MNrate => G_N plus the multiplier on a moving semiprime band tends to 2 | if:h=ceil(u^.75), band (1/(u+h),1/u], N before u | why:monotonicity interpolates cumulative error at cost u^(-1/2+o(1)) | src:x/kg/research-minimum.md | via:fde70b
> M50 rev:MNrate ^ rev:MNband => rev:R0 | if:liminf_u limsup_N of the band ratio is strictly below 2 | src:x/kg/research-minimum.md
> M50 rev:MNinfo : integer minimum bins through 24 and C2(5)-C2(4) suffice for a single-bit witness | if:given k and integer bin, old vs repaired equiprobable | why:W/4 coin maps both fills to separated Bernoulli laws | src:experiments/M50/shadow.md | via:fe96bf
~ M50 @a=2 the coin emits one with probability .06891346 vs at most .05632004, conditional information at least .00033828 nats | src:experiments/M50/shadow.json | tool:M50-shadow
> R19 rev:LDpp : X19 capacity 4 outside [.02,.48] costs .17827026 excess on e2 and leaves .08309100 for layers at least six | re:edc0fb | verdict:refine | by:B | if:covered band asymptotic after interval restriction and summing the dyadic pieces | why:EVratio alone allows .08664340 excess | src:experiments/M50/RESULTS.md
