# R44 · converters: resolved barriers 1970–2026 (with the classical inputs the task named)

129 cases. Data: `converters.jsonl`; generator: `build_converters.py`. Rows marked project baseline / UNVERIFIED carry their public status in the `mechanism` field. Extra field `structureless` marks section (c).

## (a) mechanism_class × does_goldbach_have_it

| mechanism_class | yes | partially | no | total |
|---|---|---|---|---|
| symmetry_or_eigenstructure | 1 | 4 | 10 | 15 |
| frobenius_or_extra_endomorphism | 0 | 1 | 9 | 10 |
| derivative_or_differential | 0 | 0 | 5 | 5 |
| monotone_quantity_or_entropy | 0 | 2 | 10 | 12 |
| induction_on_scales | 0 | 1 | 14 | 15 |
| polynomial_or_rank_method | 0 | 2 | 8 | 10 |
| interlacing_or_real_rootedness | 0 | 1 | 3 | 4 |
| independence_or_hypercontractivity | 0 | 1 | 4 | 5 |
| exact_identity_or_magic_function | 1 | 2 | 5 | 8 |
| transference_to_model | 0 | 1 | 7 | 8 |
| new_bilinear_structure | 2 | 2 | 3 | 7 |
| rigidity_of_measures | 0 | 0 | 6 | 6 |
| computer_exhaustion | 0 | 1 | 4 | 5 |
| other | 2 | 7 | 10 | 19 |
| **total** | 6 | 25 | 98 | 129 |

Rows with `yes`: Vinogradov three primes (GRH removed); Vaughan and Heath-Brown identities; Large sieve; Bombieri-Vinogradov; Chen's theorem p + P2; Goldbach exceptional set power saving.

Rows with `partially`: Carleson's theorem; Elementary proof of the prime number theorem; Level of distribution beyond 1/2 for fixed residue; Bounded gaps between primes (Zhang); Artin's conjecture with at most two exceptions; Ternary Goldbach for all odd N >= 7; Arithmetic progressions in primes; Logarithmically averaged two-point Chowla; Erdos discrepancy problem; Holomorphic quantum unique ergodicity; Zero density / large values of Dirichlet polynomials; Maximum of zeta on short intervals (Fyodorov-Hiary-Keating); Kloosterman refinement / delta method (four squares, quaternary forms); Primality testing in P; RH (project baseline); GRH for Dirichlet L-functions (project baseline); ABC over number fields (project baseline); Non-existence of Landau-Siegel zeros (project baseline); Erdos-Volkmann ring conjecture / discretised sum-product; Sum-product in F_p (Bourgain-Katz-Tao); Sensitivity conjecture; Critical probability of planar bond percolation is 1/2; IP = PSPACE (beating relativisation); Parity is not in AC0 (exponential bound); Razborov-Smolensky.

## (b) cases with a stall_ratio, sorted

| stall_ratio | case | year | mechanism_class | Goldbach has it |
|---|---|---|---|---|
| 0.375 | Bombieri-Vinogradov | 1965 | new_bilinear_structure | yes |
| 0.4 | Ramanujan-Petersson for holomorphic forms | 1974 | frobenius_or_extra_endomorphism | no |
| 0.5 | Subconvexity for zeta (Weyl) | 1921 | derivative_or_differential | no |
| 0.5 | Kloosterman refinement / delta method (four squares, quaternary forms) | 1926 | exact_identity_or_magic_function | partially |
| 0.5 | Burgess bound | 1962 | frobenius_or_extra_endomorphism | no |
| 0.5 | Level of distribution beyond 1/2 for fixed residue | 1986 | symmetry_or_eigenstructure | partially |
| 0.5 | Equidistribution of integer points on spheres and CM points | 1988 | symmetry_or_eigenstructure | no |
| 0.5 | Subconvexity for GL2 by amplification | 1994 | symmetry_or_eigenstructure | no |
| 0.5 | Erdos-Volkmann ring conjecture / discretised sum-product | 2003 | other | partially |
| 0.5 | Exponential sums over small multiplicative subgroups | 2006 | other | no |
| 0.5 | Vinogradov mean value by efficient congruencing | 2012 | induction_on_scales | no |
| 0.5 | Bounded gaps between primes (Zhang) | 2013 | new_bilinear_structure | partially |
| 0.5 | Bounded gaps via multidimensional sieve (Maynard-Tao) | 2013 | other | no |
| 0.5 | Erdos-Szekeres convex polygon problem | 2016 | other | no |
| 0.5 | Twin primes and Chowla over F_q[T] | 2018 | derivative_or_differential | no |
| 0.5 | Subconvexity for GL_n standard L-functions | 2021 | symmetry_or_eigenstructure | no |
| 0.5 | Kakeya in R^3 | 2025 | induction_on_scales | no |
| 0.57 | Kakeya over finite fields | 2008 | polynomial_or_rank_method | no |
| 0.6 | Onsager conjecture (flexible side) | 2016 | induction_on_scales | no |
| 0.833 | Off-diagonal Ramsey r(4,t) | 2023 | frobenius_or_extra_endomorphism | no |
| 0.864 | Erdos distinct distances | 2010 | polynomial_or_rank_method | no |

21 cases carry a ratio; 15 of them sit at exactly 0.5. Classes that broke a 0.5 stall: symmetry_or_eigenstructure 4, other 4, derivative_or_differential 2, induction_on_scales 2, new_bilinear_structure 1, exact_identity_or_magic_function 1, frobenius_or_extra_endomorphism 1.

## (c) Cases where NO structure of the listed kinds was available and the barrier still fell

Criterion: the object is an arbitrary set, family, colouring or coefficient sequence, or the bare integers with tools already decades old; the proof did not import a symmetry, Frobenius, derivation, flow, or algebraic model.

- **Log-concavity of matroid invariants (Heron-Rota-Welsh)** (Huh 2012 (realisable), 2015; interlacing_or_real_rootedness). The variety that Hodge theory needs does not exist for a general matroid. The positivity was rebuilt on a purely combinatorial ring and carried from a trivial case by an induction over local modifications.
- **Elementary proof of the prime number theorem** (Selberg, 1948; exact_identity_or_magic_function). The only input is the ring structure of Dirichlet convolution on the integers. The identity is parity-symmetric, which is why it gives primes plus products of two primes together and needs a second argument to separate them.
- **Chen's theorem p + P2** (Chen Jingrun, 1973; other). No new arithmetic information entered beyond Bombieri-Vinogradov. The gain came from reversing which variable is sieved, an operation the sieve axioms do not see.
- **Small gaps via Selberg weights (GPY)** (Goldston-Pintz-Yildirim, 2005; other). The inputs were Bombieri-Vinogradov and the Selberg sieve, both decades old. The gain came from changing the weight's dimension so that the level 1/2 sits exactly on the threshold.
- **Bounded gaps via multidimensional sieve (Maynard-Tao)** (Maynard, 2013; other). No new equidistribution was used; even level of distribution 0.01 gives bounded gaps. The barrier fell by enlarging the family of sieve weights, and the result still obeys parity because it never says which pair is prime.
- **Ternary Goldbach for all odd N >= 7** (Helfgott, 2013; computer_exhaustion). No new structure in the primes was found. Every constant in a 1937 argument was pushed until a finite computation met it.
- **Multiplicative functions in short intervals** (Matomaki-Radziwill, 2015; new_bilinear_structure). Nothing about zeta zeros was used. The bilinear structure was manufactured from the anatomy of typical integers, which is why it works for Liouville and fails for Lambda.
- **Holomorphic quantum unique ergodicity** (Holowinsky, 2008; other). Neither method alone crosses its barrier, and neither gains a power. The proof is the observation that the failure sets of two half-strength tools do not intersect.
- **Duffin-Schaeffer conjecture** (Koukoulopoulos-Maynard, 2019; monotone_quantity_or_entropy). The inputs are elementary facts on integers with many small prime factors. The new object, a weighted graph with a monotone quality, was invented for the problem.
- **Zero density / large values of Dirichlet polynomials** (Guth-Maynard, 2024; symmetry_or_eigenstructure). The coefficients are arbitrary and no property of zeta beyond the frequencies log n is used. The gain came from analysing a singular-value problem instead of applying a general-purpose inequality.
- **Sum-product in F_p (Bourgain-Katz-Tao)** (Bourgain-Katz-Tao, 2004; other). The only structural input is that F_p has no proper subfields. Everything else is sumset calculus valid in any ring.
- **Density Hales-Jewett** (Furstenberg-Katznelson, 1991; monotone_quantity_or_entropy). There is no algebraic structure at all, only the self-similarity of the cube under passing to subspaces. The density increment needed a new measure and a new notion of structured set.
- **Three-term progressions: quasi-polynomial bounds** (Kelley-Meka, 2023; other). The sets are arbitrary and every tool was at least ten years old. The barrier was in the order of operations: increment on a non-negative physical-space quantity instead of on one large Fourier coefficient.
- **Union-closed sets: constant fraction** (Gilmer, 2022; monotone_quantity_or_entropy). The object is an arbitrary set family with a closure property. A four-page entropy comparison replaced decades of structural case analysis.
- **Diagonal Ramsey upper bound** (Campos-Griffiths-Morris-Sahasrabudhe, 2023; other). The object is an arbitrary two-colouring. The proof discards quasirandomness, the tool that was believed to be the only way in, and replaces it by a greedy process with careful bookkeeping.
- **Erdos-Szekeres convex polygon problem** (Suk, 2016; other). Arbitrary planar point sets, tools from 1935 to 1998. The exponent was halved by arranging the configuration so two old arguments multiply instead of add.
- **Sunflower lemma improvement** (Alweiss-Lovett-Wu-Zhang, 2019; independence_or_hypercontractivity). The family is arbitrary; spreadness is obtained for free by a greedy reduction. The gain came from replacing induction on the kernel by a random restriction with a coding argument.
- **Kahn-Kalai conjecture** (Park-Pham (fractional version: Frankston-Kahn-Narayanan-Park 2019), 2022; independence_or_hypercontractivity). The property is an arbitrary increasing family. A six-page double count settled what had been attacked through delicate concentration inequalities.
- **Algorithmic Lovasz local lemma** (Moser, 2009; monotone_quantity_or_entropy). No structure beyond independence of underlying variables. The proof measures the algorithm's own history as a compressed encoding of its randomness.
- **Constructive discrepancy (Spencer's six standard deviations)** (Bansal, 2010; other). Arbitrary set systems. The existence proof by counting was replaced by a guided walk, converting a non-constructive pigeonhole into a process.

Common moves across (c): (1) change which variable or which quantity carries the increment (Chen, Kelley–Meka, Guth–Maynard); (2) enlarge the family of weights or the search space of the argument itself (GPY, Maynard–Tao, book algorithm); (3) let two half-strength tools fail on disjoint sets (Holowinsky–Soundararajan, Suk, Avila–Jitomirskaya in spirit); (4) manufacture bilinearity from typical anatomy (Matomäki–Radziwiłł); (5) measure the proof's own process: entropy of a sample, of a log, of a restriction (Gilmer, Moser–Tardos, sunflower, Park–Pham). None of the (c) rows that touch primes names a specific pair: every one of them still obeys the parity barrier.

## (d) Cases that remain open for the same reason as Goldbach

- **Twin primes** — parity: sieve weights cannot separate one from two prime factors in n(n+2); bounded gaps never names the pair.
- **Chowla / Elliott without logarithmic averaging** — two-point correlation of Liouville at a single scale; entropy decrement needs the log average.
- **Primes of the form n^2+1 (Landau)** — density x^{1/2}, no bilinear structure: one variable, so no Type II sum.
- **Sophie Germain primes; prime k-tuples asymptotics** — two linear forms in one variable: infinite Cauchy-Schwarz complexity, outside Green-Tao-Ziegler.
- **Elliott-Halberstam (level of distribution above 1/2 for all residues)** — large sieve is sharp at Q^2 = N; gains beyond need a fixed residue or factorable weights, and Goldbach's residue is N.
- **Binary problems in the circle method in general (e.g. p = a^2 + b^2 + 1 type sums with two prime variables)** — L^1 norm of the prime exponential sum is N^{1/2}; minor arcs need cancellation between arcs that no pointwise bound gives.
- **Character sums shorter than q^{1/4}; least quadratic non-residue** — Burgess stalls where the shift-and-complete step runs out of multiplicative room; same square-root-of-square-root wall.
- **Sixth and higher moments of zeta; Lindelof** — off-diagonal terms become shifted convolution sums of length beyond the square root of the conductor.
- **Pair correlation of zeta zeros beyond support (-1,1)** — needs prime pair correlations Lambda(n)Lambda(n+h): literally the Hardy-Littlewood binary problem.
- **Gaps between primes below x^{1/2} (Legendre, Cramer)** — even RH stops at x^{1/2} log x; shorter needs correlations of zeros, i.e. prime pairs.
- **Artin's primitive root conjecture for a named base** — known with two unnamed exceptions; naming the base needs level above 1/2 for Kummer-type moduli.
- **Sarnak's Mobius disjointness in general** — parity-type: correlation of Mobius with a deterministic sequence at a single scale.
- **Goldbach exceptional set below x^{1/2}** — even under GRH the bound is x^{1/2+eps}; removing the last exceptions is a pointwise statement about minor arcs.
- **Selberg sieve lower bound for P2 -> P1 in any sifted sequence without bilinear input** — Selberg/Bombieri parity examples: Liouville-weighted model satisfies every sieve axiom.
- **Kakeya in R^4 and above; restriction conjecture** — exact-half type stall at the Wolff/hairbrush exponent with near-counterexamples in algebraic models (included as the same shape of barrier, different cause).
- **Diagonal Ramsey lower bound sqrt(2)^k** — probabilistic method sits at half the exponent; no explicit pseudorandom object (same shape as primes-as-random-model versus proof).
- **Circuit lower bounds beyond ACC (natural proofs barrier)** — the proof technique cannot distinguish the target from a pseudorandom object: the exact analogue of the Liouville fake-prime world.

## Readings

- Of the stalls at exactly 0.5 that fell, each used one of: an exact formula on every arc (Kloosterman), a spectral family or modularity (Duke, DFI, Nelson, BFI), factorable moduli (Zhang), a derivation with a large kernel (Sawin–Shusterman), a multiplicative shift plus Weil (Burgess), self-similarity (Wang–Zahl, Wooley), incompatibility of two operations (Bourgain, BGK), or a problem that does not name its witnesses (Maynard–Tao, Suk).
- Goldbach holds `yes` only for the classical inputs (large sieve, Bombieri–Vinogradov, Vinogradov, Vaughan identity, Chen, Montgomery–Vaughan): every tool it owns is a tool that produces the half-barrier.
- The `partially` rows are the candidate handles: fixed-residue level beyond 1/2 with residue N; Kloosterman-type cancellation across arcs; Håstad/Razborov–Smolensky (sieve as a restricted device, parity as the invisible function, change the field); IP=PSPACE (extend the object beyond what the axioms see); Holowinsky–Soundararajan (two half-methods with disjoint failure sets); sum-product incompatibility.
