# [B] M56
> M56 joint no-pair labelling <=> m four-letter words with the four observed integer edge marginals | was:3261a1 | if:disjoint rows, only UVB edge counts | src:experiments/M56/RESULTS.md | tool:M56-ring
> M56 CGLMP score I on m disjoint rows with G pairs => I at most 2m+3G | why:enumerate three unit letters and all permutations of signed P at each vertex | src:experiments/M56/pool.py | tool:M56-ring
> M56 all binnings fill and I above 2m => m at least 5 | why:sum twelve binary cuts and take excess modulo three | src:experiments/M56/ring.py | tool:M56-ring
~ M56 five-row cyclic tables @one orientation with binary lifts and excess = 12 in one orbit | src:experiments/M56/five.json experiments/M56/five.py | tool:M56-ring
~ M56 five-row orbit == Vilasini Colbeck Table I vertices 5 through 16 | why:reorder to X0 Y1 X1 Y0, compare all numerators | src:experiments/M56/five.py
~ M56 no-pair path extensions vs binary lifts vs three-letter extensions = 4 81 0 | N:4194304 | src:experiments/M56/ring.json | tool:M56-ring
~ M56 four equal-frequency switches @all local probability spectra fixed = 12 lifts 3 binary obstructions 1 ternary obstruction | N:4194304 | via:20c26e | src:experiments/M56/glue.json | tool:M56-glue
~ M56 forced pairs @pool first vs align first = 0 6 | N:67108864 | src:experiments/M56/pool.json experiments/M56/scan.json | tool:M56-glue
+9 M56 freeze row selection and orientation using only U and singleton counts then score the unseen edges | need:compare aligned, shuffled and blind on common physical rows | src:experiments/M56/pool.json | tool:M56-glue
+8 M56 measure the four identification bits across a whole residue family | need:distinguish the three binary conflicts before pooling identical spectra | src:experiments/M56/glue.json | tool:M56-glue
