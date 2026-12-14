> M51 $tile := x+aW and (b-a)W-x at all a from 0 to b-1 with N=bW | via:fb071d 9a0e20 | tool:M51-tile | src:experiments/M51/masks.md
~ M51 $tile @N=698377680 b=6 = 4096 distinct words and 49152 trial divisions of endpoints | src:experiments/M51/library.json experiments/M51/verify.py | tool:M51-tile | via:07a139
> M51 fixed b and W multiple of b times primorial through 2b+1 => all masks on density one of W by two moments | dep:arXiv:2107.02158 Theorem 1.6 | src:experiments/M51/masks.md | tool:M51-tile | via:3d2ab8
> M51 no PP => joint word support at most 3^b and any address entropy of the word at most b log2 3 | src:experiments/M51/masks.md | via:651f11
x M51 proper coordinate projections of both sides => determine existence of a pair on one tile | by:5683 vs 3919 at W=116396280 and b=6 | src:experiments/M51/masks.md | via:3d2ab8
~ M51 N=2^370 first occupied order = 2^18 at coefficient 31921 | src:experiments/M51/power.json experiments/M51/verify.py | tool:M51-order | via:07a139
~ M51 first 12 directions @N=31199108631074177036 = 272 minimum distance to a multiple of N/4 | src:experiments/M51/windows.json experiments/M51/verify.py | tool:M51-order | via:ffd0f1
> M51 mVR << log^2 X with R << log X => many mP with no low order or near-rational pair | if:small fixed constants and m a power of two at least four | src:experiments/M51/order.md | via:abc753
~ M51 no pair at b=3 and b=37 with step N/b @97 = one prime pair at the product of two units with b=111 | src:experiments/M51/windows.json experiments/M51/test_m51.py | via:ffd0f1
> M51 no pair on all large addresses <=> t*x in E_b at every large unit x with one t inverse to W | if:sieve through sqrt N and x between sqrt N and W/2 | src:experiments/M51/masks.md | tool:M51-step | via:e9a30d 5fbd41
~ M51 number of common t @N=240 = 94 8 1 0 for 17 19 23 29 | src:experiments/M51/couple.json | tool:M51-step | via:6f8bb8
+9 M51 eliminate a maximal set of small addresses using one common t and proper factors | need:reinsert W and exceptions x=1 or prime without allowing a second t | tool:M51-step | via:15bd03
+8 M51 choose directions that overlap on bad P but cover distinct residues for each P | need:pass from logarithm squared towards mP | tool:M51-order | via:9df858
> M51 2V*U-U*U = S(N)N with arbitrary log power saving for X17 local model | why:hub 25 one-reflection short inclusion exclusion and BV | src:experiments/M51/RESULTS.md x/kg/research-gram-X17.md | via:07a139
~ M51 b=3 on five moduli at 5..17 leaves a unique t = 42359 fixing W mod 510510 when W multiple of six | was:597b28 | tool:M51-step | src:experiments/M51/lift.py experiments/M51/lift.json
~ M51 real lifts at common t = 19 then 599 then 569 for first distance on a 3-grid | via:597b28 | src:experiments/M51/lift.json
+9 M51 preserve old covered rows when introducing one prime for the escaping address | need:shrink the modulus by retaining one shared divisor per row | via:597b28 | tool:M51-step
~ M51 locking prior first primes into W => boundaries 599 613 743 811 881 1009 with peak relative width at 811 | via:991e56 | tool:M51-step | src:experiments/M51/lift.json experiments/M51/masks.md
