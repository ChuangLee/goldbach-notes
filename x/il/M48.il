# B M48
~ $W = [A,B,C] | src:experiments/M48/trio.bin | N:65536
~ M-D @$W = [255,-256,-19] | src:experiments/M48/run.json
> $F := divisor masses to 256 ^ separate L,R histograms ^ first five M46 sums | src:experiments/M48/clockbag.py
~ $F(A) = $F(B) = $F(C) | src:experiments/M48/run.json
~ changed_cells($F(A),$F(unit)) = 793 | src:experiments/M48/run.json
~ forget[h](M47.$H(A)) = forget[h](M47.$H(B)) | was:5b8adc | src:experiments/M48/clockbag.py
> $Z := parity of M47.$H with missing sites dark | src:experiments/M48/clockbag.py
> fly(Z) := xor[lit x,y in Z](bit[2y-x mod 15015]) | src:experiments/M48/clockbag.py
~ popcount(fly($Z)) @$W = [7515,7493,7515] | src:experiments/M48/run.json
~ mass[mod 15015](A) = mass[mod 15015](C) | src:experiments/M48/clockbag.py
x $F ^ mass[mod 15015] => fixed sign of M-D | by:A,C | src:experiments/M48/trio.bin
+8 C-A ~> TRF | need:row actions before pooling
