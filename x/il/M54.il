# [B] M54
~ M54 sum over 2729 strides @65536 = 521455639 vs -1309501664 erased | was:556fe9 | src:experiments/M54/sweep.json | tool:M52-blind
> $D := left composite V minus right prime B on jointly fifth-power rough positions | src:experiments/M54/RESULTS.md
> M54 negative inertia of the $D weighted Gram => same lower bound for PP | why:common positions cancel then each negative row has rank one | src:experiments/M54/GRAM.md | tool:M54-gram
~ M54 two distant step histograms vs same histograms with mixed product = 0 vs 4 forced pairs | N:65542 | src:experiments/M54/ghost.json experiments/M54/witness.json | tool:M54-gram
> M54 square of off-diagonal entries averaged over independent signs == ordered column count times (sum D + 2 PP) | why:only equal row labels survive | src:experiments/M54/GRAM.md | tool:M54-gram
> $T := ternary counts of unrestricted or V or B per slot on disjoint tuples | src:experiments/M54/cube.py | tool:M54-cube
> $Z := tensor inverse of $T using left U-V and right B and $D | src:experiments/M54/RESULTS.md
> M54 all cells of $Z nonnegative <=> a common filling without pairs | if:disjoint physical tuples and integer statistics only | src:experiments/M54/cube.py
> M54 negative sum of products of $D => at least its absolute value in pairs | why:one negative contribution per disjoint tuple | src:experiments/M54/RESULTS.md
~ M54 even B count vs odd B count over full words = 1833 vs 1842 | N:67108864 | src:experiments/M54/cube.json | tool:M54-cube
~ M54 minimum pairs @all 81 vs leave out any full word = 9 vs 0 | N:67108864 | src:experiments/M54/cube.json | tool:M54-cube
~ M54 frozen sixteen even N @three or four positions vs fixed four at 5040 = 0 16 7 | src:experiments/M54/window.json | tool:M54-cube
> M54 disjoint changed supports of feasible repairs => lower bound for coordinates required to forbid all repairs | why:every query set must meet each support | src:experiments/M54/RESULTS.md
~ M54 minimum full coordinates @steps 2310 8820 with all lower coordinates known = 8 4 | N:67108892 | src:experiments/M54/cuts.json | tool:M54-cuts
+9 M54 couple two individually fillable tables at common sites and eliminate the independent repairs | need:same labels before pooling, disjoint tuples inside each table | src:experiments/M54/cuts.json experiments/M54/cube.json | tool:M54-cuts
+8 M54 choose length and stride using only proper projections then price one signed sum | need:control arithmetic difference without reintroducing coincident labels | src:experiments/M54/window.json experiments/M54/RESULTS.md | tool:M54-cube
