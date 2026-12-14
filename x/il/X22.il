# [B] X22. Signed least-factor balances and reflection.
> X22 rev:SCsilent : any point on a rough cofactor is invisible to every nonconstant short divisor test | re:e1dc44 | by:B | verdict:refine | why:the projection can have integer support even after closure, so track signed mass | src:x/kg/research-shell.md | via:2fc9e8 d3320c
> X22 rev:SCforced : K6 == H plus C and K12 == H plus C plus B for each tagged prime q | why:retaining one q below the least factor threshold changes the sign of the excess | src:x/kg/research-shell.md | tool:X22-shell
?8 X22 rev:SCscreen : two sieve envelopes agree to within .01024 T on arbitrary q subsets | if:BV after multiplying modulus by q, total absolute errors | src:x/kg/research-shell.md
> X22 rev:SCbase ^ rev:SCscreen ^ rev:SCore => rev:R0 | if:core accuracy at least .985 | src:x/kg/research-shell.md
> X22 rev:SCbase ^ rev:SCscreen ^ rev:SCratio => rev:R0 | if:relative prime hit rate C vs B at least .99 | src:x/kg/research-shell.md
> X22 rev:SCbase ^ rev:SCscreen ^ rev:SCsame => rev:R0 | if:positive excess after factor 6/5 on the same q sums to at most .02 | src:x/kg/research-shell-pair.md
> X22 rev:SCbase ^ rev:SCscreen ^ rev:SCflip ^ rev:SCboth => rev:R0 | if:rough composite partner frequency ratio at most 1.001 | src:x/kg/research-shell-pair.md
> X22 rev:SClayer : sparse central representations force at least one reflected layer 2..15 above .0002 on a subsequence | if:SCbase SCscreen SCflip, same denominators across layers | src:x/kg/research-shell-pair.md x/rev/gen/X22/check.json
> X22 rev:SCpolar : P-C == Z-K-E and the difference of the two reflected squares == the mixed product of sum with difference | why:one common N with both orders counted | src:x/kg/research-mirror.md | tool:X22-mirror | via:9d3879
?9 X22 rev:SCdist : switch the narrow band to the source side and dominate its partner by Z+K | need:fixed-box product BV and a single q times the sieve modulus | src:x/kg/research-mirror.md
> X22 rev:SCdist ^ rev:SCraw => rev:R0 | if:full-interval raw composite defect at least -.99 | src:x/kg/research-mirror.md x/rev/gen/X22/mirror.json
> X22 rev:SCdist ^ rev:SCbalanced => rev:R0 | if:full-interval signed composite reflection at least -.99 | src:x/kg/research-mirror.md x/rev/gen/X22/mirror.json
> X22 rev:SCcommon : every pair of balanced marks with indices in h..2h measures the same defect in the iterated limit | if:SCdist for fixed profiles, N first | src:x/kg/research-mirror.md
> X22 rev:SCparity : pairing only opposite parities of Omega respects the two sieve envelopes on all source subcells yet kills prime pairs | why:subtract the outer product of signed parity means, no fixed sum enforced | src:x/kg/research-mirror.md | via:9d73e9
+9 X22 test simultaneous quotient congruences qrv+q'r'v'=N against the opposite parity coupling | need:an observable not recovered by separate source partitions or differences between profiles
+9 X22 ask whether a shared product or a third read forces a change in parity transport | need:retain at least one profile with nonzero common component | via:f2cab7
+8 X22 audit the two-sided transfer for all N before optimizing constants | need:both sieve errors, narrow band as source, fixed grids only
> X22 rev:SCinverse : one modular inverse per unordered pair of large cofactors exactly recovers the two directed edges with the required integer sum | re:993b6e | by:B | verdict:refine | why:the difference from N has magnitude below N and is divisible by uv>N | src:x/kg/research-inverse.md | tool:X22-inverse
> X22 rev:SCrect : every rectangle in separated prime sets of product less than sqrt N comes from one common decomposition | re:2b7bf5 | by:B | verdict:refine | why:cancel the four vertices modulo N then lift the two small products, unique factorization forces constant rows or columns | src:x/kg/research-inverse.md | tool:X22-inverse
+9 X22 keep two left products in the inverse table and measure the first nonzero multiple of N across a rectangle | need:disjoint prime sets, retain overlapping tags and enforce a single sum
+9 X22 test whether a joint parity filling can keep the inverse windows and all one-product rectangles | need:distinguish sparse subgraphs with the same degrees, respect the orientation of negative marks
