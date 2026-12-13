# B M47 179
~ $worldR = world_R_14 | ev:173 | src:experiments/M47/r12.json
~ M46 @$worldR = [-171.594687,-140.20976] | N:16384 | src:experiments/M47/r12.json
~ M-D @$worldR = -149.60312 | src:experiments/M47/r12.json
~ M-D+2C3 @$worldR = -100 | src:experiments/M47/r12.json
> $B = M46 fixed marginals ^ 0<=w<=2 | N:65536 | src:experiments/M46/RESULTS.md
> $Q = {3,5,7,11,13} | src:experiments/M47/machine.py
> $T = all joint residue histograms of triples in $Q | src:experiments/M47/machine.py
~ $W = experiments/M47/silent.z | src:experiments/M47/result.json
~ M-D @$W = -56.0927159 | src:experiments/M47/result.json
x $B ^ $T => M-D > 0 | by:$W
~ $H = 010010(count hits in $Q at m+h) | src:experiments/M47/result.json
> $E = sum_h ($H(w-1))^2 | src:experiments/M47/machine.py
~ $E @$W = 649564.4837601 | src:experiments/M47/result.json
> $B ^ $E<=5172 => M-D > 0 | N:65536 | src:experiments/M47/machine.py
+6 forget h separately on both sides | need:unpaired multisets
