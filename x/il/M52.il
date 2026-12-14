# [B] M52
> M52 $B := M46 margins ^ 14 carry totals ^ 78 two-position joint counts on the first 13 positions | src:experiments/M52/carry.py | tool:M52-carry
> M52 $O := odd part of K3 under negating each remainder | src:experiments/M52/RESULTS.md | via:cc33ca
> M52 even part of K3 == 286 times divisor hit | why:nonzero digits flip together at every odd modulus | src:experiments/M52/carry.py
~ M52 $B ^ $O @unit vs matched = 579 vs -15.2611874 | N:65536 | src:experiments/M52/run.json experiments/M52/65536/change.z | tool:M52-carry
~ M52 $B ^ one triple total => M-D >= 150.219 | N:65536 | src:experiments/M52/run.json | if:0<=w<=2
> M52 $X := sum of signed carry products across different primes on the same row at lags 1 and 2 | src:experiments/M52/carry.py | via:1e256e
~ M52 $B ^ $X => M-D >= 2.6746 | N:65536 | src:experiments/M52/run.json | if:0<=w<=2
~ M52 $B ^ $O ^ $X ^ all 14-bit pairs @neighbours = -32.4202979 -2.6374549 | N:65528 65542 | src:experiments/M52/run.json | tool:M52-carry
> M52 $T := sum over shared x of left prime count times right prime count | src:experiments/M52/BLIND.md | via:52ebcb
> M52 $E := inner product of same-side Gram matrices with shared address labels | src:experiments/M52/blind.py | via:91e9b9 | tool:M52-blind
> M52 $T^2 > 30 $E => every relative pairing hits | if:6 slots per side, one fixed relative permutation for all addresses | why:an avoided matching leaves at most 30 of 36 cells | src:experiments/M52/BLIND.md
~ M52 $T^2/$E @free = 35.376005 35.358424 35.181769 | N:65528 65536 65542 | src:experiments/M52/blind.json | tool:M52-blind
+9 M52 price sum_W of $T^2-30 $E from same-side shifts at fixed N before restoring any left-right label | need:cancel at shared addresses without reading the diagonal | src:experiments/M52/BLIND.md
+6 M52 join two adversaries at shared p with only one carry across a shift by 14 | need:compare tying p before revealing the carry | src:experiments/M52/METHOD.md
