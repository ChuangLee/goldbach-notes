> M55 $T := min over all ordered prime splits of min(3p,abs(3p-N)) | src:experiments/M55/RESULTS.md | via:03f6b0
~ M55 $T @1101 known first occurrences in OHP = 11653 max at E=8237 vs 7979 max on 69 p records | src:experiments/M55/history.json experiments/M55/PRIOR.md | via:03f6b0
> M55 $F := N-x for prime edge x or (aW+x)((3-a)W+s-x) at a=1,2 with N=3W+s and t=3x-as positive odd | via:06c074 | src:experiments/M55/RESULTS.md
~ M55 first uncovered t @y=53 and s=2 = 1839 edge 1411 inner 831 common vs 387 common at s=0 | tool:M55-window | src:experiments/M55/cover.txt experiments/M55/cover.cpp | via:06c074
> M55 preserve h old row divisors above 3 on either side => h cheapest lower bounds multiply to at most abs(V-W)(2V+W+s)(V+2W+s) | if:pairwise coprime old $F and V distinct from W at fixed s=0 or 2 | src:experiments/M55/RESULTS.md | via:06c074
~ M55 M51 final lift at 1009 and V distinct up to 2W = at most 35 of 134 rows preserve any old factor | was:06c074 | tool:M55-reuse | src:experiments/M55/reuse.json
~ M55 full progression below OHP 9629 = 814537 integers 69 empty edges 3 empty at all thirds through 2660 | src:experiments/M55/block.txt experiments/M55/block_check.cpp | tool:M55-window | via:03f6b0
~ M55 from 2644336723287215318 to 2752472120508646898 = zero shared factors at matched 211 rows and 38 lack any source among all 3044 old products | via:06c074 | tool:M55-reuse | src:experiments/M55/graph.json
~ M55 $T @N=149769967337429723053178 = 12103 with E=4129 and J=12103 | via:03f6b0 | src:experiments/M55/extend.json experiments/M55/pairs.json
+9 M55 transfer the 38 rows without a source to two grids of one N and share physical positions across grids | need:detect the first incompatible local fillings after permitting factor reassignment | via:3261a1 06c074 | src:experiments/M55/graph.json
