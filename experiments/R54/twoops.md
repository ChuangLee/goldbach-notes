# R54 · Two structures on one set: where mixed questions are hard

2026-12-17. Literature and reasoning only; no numerics. 114 rows, 8 fields. Machine record of sources: `twoops.jsonl`.

Result in five lines:

- The hard mixed questions are not all on the tie locus. The repaired statement is (d).4: a tie among at least three terms, over a discrete carrier, with unbounded multiplicative rank, no spare parameter, prescribed position. Binary Goldbach satisfies all five; every solved neighbour drops exactly one. [推过]
- Decidable mixed theories are those with a single active reading of size. Switching on a second incommensurable reading over a discrete set gives undecidability every time (two bases, two lattices, order plus primes, the product formula). [推过]
- (N,+,P) is undecidable with no hypothesis since 24 Nov 2026 (arXiv:2611.32977). Without the order the theory is decidable under Dickson and its Goldbach-shaped sentence is "every even number is a difference of two primes". Goldbach is the sentence that needs the archimedean place. [abstract]
- Completely solved mixed questions use: finite rank + height (S-units), a two-term tie (deficiency zero, toric), generic position (free sums, Gauss sums), a spare parameter (ternary Goldbach, Green-Tao-Ziegler), or periodicity (Dirichlet).
- The cost of mixing is, in eight fields, a two-argument correction term of the linking map: carry cocycle, commutator, Ito term, Jensen gap, RERI, deficiency, chain drift. [灵感]

## Legend

WHERE: CARRY = carries / the non-homomorphic remainder; COMM = a commutator; TIE = a tie locus where terms are comparable (tropical variety); DISC = discreteness, the continuous version is tame; CRIT = a critical exponent; NONE = nowhere, fully tame; UNK = unknown.

TAME: COMPL = passing to a completion; LOG = logarithm / dequantisation; DEF = a deficiency or genericity condition; RANK = rank or dimension high enough; FREE = freeness; HEIGHT = a height inequality; QE = quantifier elimination.

LOSES (does moving to the continuous or complete version lose the question): Y / N / P (partly) / — (no such move).

TIE? column: T+ hard and on the tie locus; T0 tame and off it; X1 hard without a tie; X2 on a tie and tame; — notion not applicable. See (d).

Tags: [abstract] = abstract page, report or search snippet seen this round; [memory] = recalled. No row is [read text].

∣ stands for the divisibility bar and absolute-value bars inside table cells.


## Field 1 Logic and decidability

| id | set | structure A, alone | structure B, alone | linking law | mixed question and status | WHERE | taming device | LOSES | year, source | tag | TIE? |
|---|---|---|---|---|---|---|---|---|---|---|---|
| L01 | N | (N,+): Presburger 1929, decidable, QE with congruences | (N,×): Skolem 1930 / Mostowski 1952, decidable (weak direct power of (N,+) over the primes) | distributivity | Th(N,+,×) undecidable (Church 1936); existential fragment undecidable (MRDP 1970) | DISC | none inside N; COMPL to R or Q_p gives QE | Y | 1929-1970 Presburger; Skolem; MRDP | [memory] | X1 |
| L02 | R | (R,+,<): divisible ordered abelian group, QE | (R>0,×): the same group via exp | distributivity; order = squares | full theory decidable with QE (Tarski 1951) | NONE | QE | Y | 1951 Tarski | [memory] | X2 |
| L03 | Q_p | (Q_p,+): profinite-by-discrete, tame | (Q_p^×,×) = p^Z × Z_p^×; value group (Z,+,<) is Presburger | v(xy)=v(x)+v(y); v(x+y)>=min, equality off the tie v(x)=v(y) | decidable (Ax-Kochen, Ershov 1965); QE with n-th power predicates (Macintyre 1976) | NONE | COMPL + QE (Hensel) | Y | 1965 Ax-Kochen; 1976 Macintyre | [memory] | X2 |
| L04 | F_p((t)) | additive group: F_p-vector space | multiplicative group t^Z × units | distributivity + Frobenius, which is a homomorphism for BOTH operations | full theory: decidability open; existential theory in the ring language decidable (Anscombe-Fehm 2016); with t named, decidable under resolution of singularities (Denef-Schoutens 2003) | UNK | COMPL fails to finish the job | N | 2003 Denef-Schoutens; 2016 Anscombe-Fehm | [memory] | X1 |
| L05 | N read in base k and base l | (N,+,V_k): Buchi arithmetic, decidable by automata (Buchi 1960, Bruyere 1985) | (N,+,V_l): same | base change; for multiplicatively independent k,l the only link is the carry pattern (Cobham 1969) | (N,+,V_k,V_l) undecidable (Villemaire 1992); already (N,+,k^N,l^N) undecidable (Hieronymi-Schulz 2022) | CARRY | none | — | 1960-2022 | [memory] | X1 |
| L06 | N | (N,+) | the sparse set 2^N or the function 2^x | 2^(x+y)=2^x 2^y read additively | (N,+,2^x) decidable (Semenov 1979); QE (Cherlin-Point 1986) | NONE | genericity: exponential gaps, sums of powers of 2 never tie | — | 1979 Semenov | [memory] | T0 |
| L07 | N | (N,+) Presburger | P = primes, a multiplicatively defined set (indecomposables) | P is defined from × ; only + is in the language | (N,+,P) undecidable: under Dickson, × is definable (Bateman-Jockusch-Woods 1993); unconditionally undecidable (Nieuwveld, 24 Nov 2026, counter machines + Hildebrand-Maier irregularity of primes in short intervals); (N,+,n -> p_n) defines × | DISC | none | — | 1993 BJW JSL; 2026 arXiv:2611.32977 | [abstract] | X1 |
| L08 | Z without order | (Z,+,0,1) | P = primes and their negatives | as L07 | under Dickson: Th(Z,+,0,1,P) decidable, unstable, supersimple of rank 1 (Kaplan-Shelah 2017) | NONE | genericity (Dickson = primes generic for every admissible linear system) | Y | 2017 Kaplan-Shelah, arXiv:1601.07099 | [abstract] | T0 |
| L09 | N | (N,S): successor, monadic second order decidable (Buchi) | P as unary predicate | as L07 | monadic theory of (N,S,P) decidable under Schinzel's hypothesis (BJW 1993) | NONE | genericity (Schinzel) | Y | 1993 BJW | [memory] | T0 |
| L10 | Z | (Z,+,<) | divisibility relation x∣y, the order-shadow of × | x∣y iff exists z, xz=y | existential theory of (Z,+,∣) decidable (Lipshitz 1976, Bel'tyukov 1976), in NEXPTIME (Lechner-Ouaknine-Worrell 2015), NP-hard, exact complexity open; full theory undecidable (defines ×, J. Robinson 1949) | DISC | COMPL: local-to-global, each divisibility checked p-adically then glued by CRT | N | 1976; 2015 | [abstract] | X1 |
| L11 | R | (R,+,×) Tarski | exp: the isomorphism (R,+) -> (R>0,×) made a function symbol | exp(x+y)=exp(x)exp(y) | model complete and o-minimal (Wilkie 1996); decidable iff weak Schanuel (Macintyre-Wilkie 1996); axiomatised under Schanuel (Berarducci-Gallinaro, March 2026) | TIE | o-minimality; the residual problem is zero-testing of exponential constants, an exact tie | N | 1996; 2026 arXiv:2603.08365 | [abstract] | T+ |
| L12 | C | (C,+,×) algebraically closed, QE | exp | exp(x+y)=exp(x)exp(y), kernel 2πiZ | Z definable from the kernel, theory undecidable; Zilber quasiminimality conjecture open | DISC | none; Zilber's pseudo-exponentiation is categorical but not known equal to C_exp | — | 2005 Zilber | [memory] | X1 |
| L13 | R | (R,+,×) | sin | addition formulas | (R,+,×,sin) defines Z, undecidable; sin restricted to a compact interval is o-minimal (R_an, van den Dries 1986, Denef-van den Dries 1988) | DISC | restriction to a compact domain | P | 1986-1988 | [memory] | X1 |
| L14 | Q | (Q,+) | (Q^×,×) free abelian on primes × ±1 | distributivity + product formula | Z definable in Q (J. Robinson 1949, via Hasse-Minkowski); ∀∃ definition (Poonen 2009); universal definition (Koenigsmann 2016); existential theory (H10/Q) open | DISC | none | — | 1949; 2009; 2016 | [memory] | X1 |
| L15 | O_K, finitely generated rings | additive lattice Z^n | unit group finitely generated (Dirichlet) | distributivity | H10 undecidable over O_K for every number field and over every infinite finitely generated ring (Koymans-Pagano 2024, rev. Nov 2025; Alpoge-Bhargava-Ho-Shnidman 2025; survey Feb 2026) | DISC | none; proof device: elliptic curve with no rank growth in a quadratic extension, built by additive combinatorics | — | 2024-2026 arXiv:2412.01768, 2602.04468 | [abstract] | X1 |
| L16 | adele ring A_Q | each local factor decidable (L02, L03) | restricted product | componentwise | Th(A_Q) decidable (Weispfenning 1984; Derakhshan-Macintyre 2014) by Feferman-Vaught; Q diagonally inside is undecidable (L14) | DISC | COMPL at every place simultaneously | Y | 1984; 2014 | [memory] | X1 |
| L17 | R | (R,+,×) | discrete multiplicative subgroups 2^Z, 3^Z | — | (R,+,×,2^Z) decidable (van den Dries 1985); (R,+,×,2^Z,3^Z) defines Z (Hieronymi 2010) | DISC | one discrete group only | — | 1985; 2010 | [memory] | X1 |
| L18 | N | (N,S) | coprimality ⊥ | — | (N,S,⊥) defines + and × iff Erdos-Woods conjecture (Woods 1981); Erdos-Woods follows from abc (Langevin 1993) [用 ABC] | TIE | HEIGHT (abc) | N | 1981; 1993 | [memory] | T+ |
| L19 | N | (N,+) | monadic polynomial predicates (squares, cubes) | — | (N,+,squares) defines × (Putnam 1957); one-variable fragment decidable for fixed perfect powers and for degree <= 3, via hyperelliptic equations and low genus; beyond that it encodes open Diophantine problems (LICS 2026) | DISC | bounding variables; genus small | P | 1957; 2026 arXiv:2605.16985 | [abstract] | X1 |
| L20 | N | (N,<) or (N,+) | arithmetic functions: Euler φ, linear recurrences | — | (N,<,φ) undecidable; (N,+,{u_n}) undecidable for LRS with two dominant roots (Karimov-Nieuwveld-Ouaknine, Sept 2026) | DISC | none | — | 2026 arXiv:2609.20415 | [abstract] | X1 |

## Field 2 Algebra and combinatorics

| id | set | structure A, alone | structure B, alone | linking law | mixed question and status | WHERE | taming device | LOSES | year, source | tag | TIE? |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A01 | finite A ⊂ R | A+A: Freiman structure theory | AA: same after log | distributivity; log is strictly concave | max(∣A+A∣,∣AA∣) >= ∣A∣^(4/3+c): c=2/1167 (Rudnev-Stevens), improved by Bloom (Jan 2025), c=10/4407 (Cushman, Dec 2025, v2 Jan 2026); conjecture exponent 2-ε open | CRIT | incidence geometry (Szemeredi-Trotter) | — | 2025-2026 arXiv:2512.13849, 2501.09470 | [abstract] | T+ |
| A02 | k-element A ⊂ N, exact | sums | products | as A01 | k=10 forces 30 sums or 30 products, k=11 forces 34; unique extremisers {1,2,3,4,6,8,9,12,16,18}(,24) (Jan 2026) | TIE | exhaustive classification | — | 2026 arXiv:2601.21828 | [abstract] | T+ |
| A03 | A ⊂ F_p | sumsets (Cauchy-Davenport, Vosper) | product sets (cyclic group) | distributivity | max(∣A+A∣,∣AA∣) >= ∣A∣^(1+ε) (Bourgain-Katz-Tao 2004); exponent 5/4 (Mohammadi-Stevens 2021); obstruction over general F_q = subfields | CRIT | genericity: no subfield, i.e. no subset closed under both operations | — | 2004; 2021 arXiv:2103.08252 | [abstract] | T+ |
| A04 | A ⊂ C with ∣AA∣ <= K∣A∣ | multiplicative Freiman: A inside a multiplicative group of rank <= K | — | — | few products force many sums: ∣A+A∣ >= c(K)∣A∣^2 (Chang 2003); h-fold version (Bourgain-Chang 2004) | TIE | HEIGHT: Subspace theorem / S-unit bound in a finite-rank group | N | 2003-2004 | [memory] | T+ |
| A05 | A ⊂ R with ∣A+A∣ <= K∣A∣ | additive Freiman: A in a GAP | — | — | few sums force many products: ∣AA∣ >= ∣A∣^2/(K^4 log∣A∣) (Elekes-Ruzsa 2003) | NONE | incidences | N | 2003 | [memory] | X2 |
| A06 | A,B ⊂ R with convex f,g | A+B | f(A)+g(B) | log replaced by any strictly convex map | ∣A+B∣∣f(A)+g(B)∣ exponent 75/58; ∣AA+A∣ >= ∣A∣^(436/277); ∣AA-AA∣ >= ∣A∣^(5/3) (Dec 2026) | CRIT | — | — | 2026 arXiv:2612.25515 | [abstract] | T+ |
| A07 | SL_2(F_p) | matrix addition inside entries | group multiplication | — | Cayley graphs expand (Helfgott 2008 growth; Bourgain-Gamburd 2008) | NONE | sum-product (A03) + quasirandomness (RANK of representations) | N | 2008 | [memory] | X2 |
| A08 | bialgebra H | algebra (m,η) | coalgebra (Δ,ε) | Δ is an algebra map | cocommutative connected char 0: H = U(g) (Cartier-Milnor-Moore), solved; general finite-dimensional classification open (Kaplansky's conjectures partly open) | COMM | FREE: primitive elements generate | — | 1965 Milnor-Moore | [memory] | — |
| A09 | lattice | meet semilattice | join semilattice | absorption | free distributive lattice: word problem trivial; free modular lattice on 4+ generators: word problem undecidable (Freese 1980, Herrmann 1983) | CARRY | distributivity (the remainder vanishes) | — | 1980-1983 | [memory] | — |
| A10 | R ∪ {-∞} | max | + | + distributes over max; limit of log_h(h^a+h^b) | tropical varieties = images of valuations (Kapranov); curve counts survive dequantisation (Mikhalkin 2005) | TIE | LOG | P | 2005 Mikhalkin | [memory] | T+ |
| A11 | W(F_p) = Z_p | Teichmuller representatives: multiplicative section | addition by Witt polynomials | carry = a 2-cocycle Z/p × Z/p -> Z/p | ghost components make both operations componentwise; the cost is division by p | CARRY | COMPL + ghost map | N | 1937 Witt; 2002 Isaksen | [memory] | T+ |
| A12 | λ-ring | ring | Adams operations ψ^p (commuting Frobenius lifts) | ψ^p(x) = x^p + pδ(x); δ(x+y) = δx+δy+C_p(x,y) | torsion-free λ-ring = ring with commuting Frobenius lifts (Wilkerson 1982); Borger: Λ-structure = descent to F_1; Buium: δ as arithmetic derivative | CARRY | p-derivation | N | 1982; 2005 Buium; 2009 Borger | [memory] | T+ |
| A13 | monoid schemes / F_1 | multiplicative monoid kept | addition forgotten or weakened (blueprints, hyperrings) | — | programme (Tits 1957; Connes-Consani; Lorscheid; Borger): no theorem about Z obtained that lacks a classical proof | UNK | forget one structure | Y | 1957-2020s | [memory] | — |
| A14 | number field / Hodge theatres | additive structure | multiplicative monoid | Θ-link: not a ring homomorphism; indeterminacies Ind1-3 measure the damage | Mochizuki's stated aim: dismantle and reassemble the two dimensions of a ring; public status: disputed; LANA interim report (July 2026) flags Cor 3.12 from Thm 3.11; Lean discussion with the RIMS side started. Project baseline: abc is a theorem (Alpoge-Claude 2026-12-07) [用 ABC] | CARRY | HEIGHT | N | 2012-2026 | [abstract] | T+ |
| A15 | Z; k[t] | a+b=c | rad(abc) | — | function fields: Mason-Stothers 1981, proof by the derivative (Wronskian); integers: abc [用 ABC] | TIE | HEIGHT; over k[t] a derivation, which is additive and Leibniz on products | N | 1981; 2026 | [memory] | T+ |
| A16 | [N] × [N] multiplication table | the interval [N] (additive order) | products | — | number of distinct products = N^2 (log N)^(-δ) (log log N)^(-3/2), δ = 1-(1+log log 2)/log 2 (Ford 2008) | CRIT | probabilistic model of prime factors | N | 2008 Ford | [memory] | X1 |
| A17 | R/Z | ×2 | ×3 | log 2 / log 3 irrational | closed sets invariant under both: finite or everything (Furstenberg 1967); invariant measures: open, solved under positive entropy (Rudolph 1990) | UNK | positive entropy (genericity) | — | 1967; 1990 | [memory] | X1 |

## Field 3 Analysis and physics

| id | set | structure A, alone | structure B, alone | linking law | mixed question and status | WHERE | taming device | LOSES | year, source | tag | TIE? |
|---|---|---|---|---|---|---|---|---|---|---|---|
| P01 | L^2(R) | position x: multiplication operator, spectrum R | momentum p = -iħ d/dx, same after Fourier | [x,p] = iħ | Stone-von Neumann: the pair is unique up to unitary equivalence; joint sharp values impossible, σ_x σ_p >= ħ/2 exact | COMM | Fourier transform intertwines the two | N | 1931 Stone, von Neumann | [memory] | — |
| P02 | functions on Z/N | support of f | support of its Fourier transform | additive characters | ∣supp f∣∣supp f^∣ >= N (Donoho-Stark); for N = p prime ∣supp f∣+∣supp f^∣ >= p+1 (Tao 2005, via Chebotarev); extremisers for composite N = subgroups | COMM | genericity: p prime, no subgroups | — | 2005 Tao | [memory] | — |
| P03 | Hilbert space, H = T+V | e^{-itT} explicit in momentum basis | e^{-itV} explicit in position basis | [T,V] ≠ 0 | Trotter product formula; error of order-p formula governed by nested commutators (Childs-Su-Tran-Wiebe-Zhu 2021) | COMM | higher-order Suzuki formulas; small step | N | 1959 Trotter; 2021 CSTWZ | [memory] | — |
| P04 | Lie group near 1 | X+Y in the Lie algebra | e^X e^Y in the group | BCH: log(e^X e^Y) = X+Y+[X,Y]/2+... | Dynkin's explicit formula; convergence radius finite | COMM | FREE Lie algebra; nilpotent truncation | N | 1947 Dynkin | [memory] | — |
| P05 | numerical PDE, u_t = (A+B)u | solver for A | solver for B | [A,B] | Lie splitting order 1, Strang order 2; no splitting of order >2 with all positive real steps (Sheng 1989, Suzuki 1991) | COMM | complex or negative time steps | P | 1989-1991 | [memory] | — |
| P06 | N×N Hermitian matrices | spectrum of A | spectrum of B | relative position U in A+UBU* | for Haar U and N -> ∞ the spectrum of the sum is the free convolution (Voiculescu 1991); R-transform is additive | NONE | FREE | P | 1991 Voiculescu | [memory] | — |
| P07 | Hermitian A, B, C=A+B | eigenvalues of A | eigenvalues of B | — | possible spectra of A+B = polytope cut out by Horn's inequalities (Klyachko 1998, Knutson-Tao 1999 saturation, honeycombs); limiting inequalities (2024); finite-N free cumulants (2025) | NONE | LOG: honeycombs/hives are tropical objects; the same polytope answers the valuation problem over non-archimedean fields | N | 1998-1999; arXiv:2410.08907, 2508.21483 | [abstract] | X2 |
| P08 | quantum many-body system | conserved charge Q_1 | conserved charge Q_2 | [Q_1,Q_2] ≠ 0 | thermal state: non-Abelian thermal state (2016); non-Abelian ETH (2023); trapped-ion test (2022); whether noncommutation helps or hinders thermalisation: both effects observed, open (Roadmap 2025) | COMM | approximate microcanonical subspace | — | 2016-2025 arXiv:2504.20145, 2306.00054 | [abstract] | — |
| P09 | two-path interferometer | which-path distinguishability D | fringe visibility V | complementary observables | D^2+V^2 <= 1, equality for pure states (Englert 1996) | COMM | — | N | 1996 Englert | [memory] | — |
| P10 | Hermitian matrices | e^A | e^B | exp is not a homomorphism | tr e^{A+B} <= tr e^A e^B (Golden-Thompson 1965); the naive three-matrix version is false; correct form needs an integral over rotations (Lieb 1973; Sutter-Berta-Tomamichel 2017) | COMM | averaging over a one-parameter family | N | 1965; 2017 | [memory] | — |
| P11 | solutions of ħ-dependent ODE | each WKB exponential e^{S_i/ħ} | their sum | ħ -> 0 is Maslov dequantisation | Stokes phenomenon: the dominant exponential changes across Stokes lines where two exponents have equal real part; connection formulas solved (exact WKB, resurgence) | TIE | LOG + connection coefficients on the tie locus | N | 1857 Stokes; Voros 1983 | [memory] | T+ |
| P12 | l^2(Z), H = U+U*+λ(V+V*) | shift U | phase V | UV = e^{2πiα}VU | almost Mathieu operator: spectrum is a Cantor set for all irrational α (Avila-Jitomirskaya 2009); hardest regime is the self-dual coupling λ=1 and Liouville α | TIE | Aubry duality; arithmetic (Diophantine) condition on α | N | 2009 Avila-Jitomirskaya | [memory] | T+ |

## Field 4 Computation

| id | set | structure A, alone | structure B, alone | linking law | mixed question and status | WHERE | taming device | LOSES | year, source | tag | TIE? |
|---|---|---|---|---|---|---|---|---|---|---|---|
| C01 | n-bit integers | addition: depth log n, in AC0 | multiplication: not in AC0, in TC0; time O(n log n) (Harvey-van der Hoeven 2019) | schoolbook: n shifted additions | complexity of multiplication: upper bound n log n, no superlinear lower bound known | CARRY | Fourier: convolution becomes pointwise; carries released once at the end | N | 2019 HvdH | [memory] | T+ |
| C02 | base-b digit strings | digitwise sum mod b | carry sequence | carry is a 2-cocycle; carries form a Markov chain | carry statistics solved: amazing matrix (Holte 1997); carries = descents of riffle shuffles (Diaconis-Fulman 2009) | CARRY | Markov chain / symmetric functions | N | 1997; 2009 | [memory] | T+ |
| C03 | Z/N^× | multiplication: one n log n operation | its inverse (factoring) | — | classical: L[1/3] (number field sieve); quantum: polynomial (Shor 1994) by period finding on the additive group of exponents | UNK | Fourier over the exponent group; smoothness | N | 1994 Shor | [memory] | X1 |
| C04 | polynomials, depth-3/4 circuits | Σ gates | Π gates | distributivity = depth reduction at cost | depth-4 chasm (Agrawal-Vinay 2008); depth-3 chasm n^{O(√d)} in char 0 (Gupta-Kamath-Kayal-Saptharishi 2013); superpolynomial lower bounds for constant depth (Limaye-Srinivasan-Tavenas 2021) | CRIT | RANK: partial-derivative and coefficient-matrix rank measures | — | 2008-2021 | [memory] | X1 |
| C05 | polynomial families | VP (determinant-like) | VNP (permanent-like): exponential sums of VP | — | VP ≠ VNP over every field claimed 23 Nov 2026 in two independent machine-written preprints (Anthropic/Claude with Lean 4: permanent needs m^{c (log m)^{1/3}} gates; OpenAI same day) [依赖预印本: Claude VP≠VNP; OpenAI VP≠VNP] | CRIT | RANK (tensor rank of a complete-graph polynomial) + diagonalisation in the contracting case | — | 2026 hexagon:2611.00954v1 | [abstract] | X1 |
| C06 | tensors U⊗V⊗W | sum (rank = number of terms) | tensor product | rank of a sum of products | matrix multiplication exponent: ω < 2.371339 (2024), 2.371177 (AlphaEvolve-assisted, 2026); OpenAI preprints claim ω <= 9/4 by polynomial-multiplication identities, with an elementary exposition (Oct 2026) [依赖预印本: OpenAI ω<=9/4]; rank ≠ border rank | CRIT | — | P | 2024-2026 arXiv:2404.16349, 2608.16884, 2610.28627 | [abstract] | X1 |
| C07 | n×n matrices | permanent: monotone, #P-complete (Valiant 1979) | determinant: polynomial time via elimination | a sign | monotone circuits (no subtraction) need exponential size for the permanent (Jerrum-Snir 1982); with subtraction the lower bound is C05 | TIE | forbid cancellation (tropical / monotone model) | Y | 1979; 1982 | [memory] | T+ |
| C08 | points of a polyhedron | linear programming: polynomial (Khachiyan 1979) | integrality | — | integer programming NP-complete; polynomial in fixed dimension (Lenstra 1983); relaxation exact for totally unimodular matrices | DISC | genericity (total unimodularity) or low RANK (fixed dimension, lattice reduction) | Y | 1979-1983 | [memory] | X1 |
| C09 | shares in F_q^n | linear secret sharing: add shares locally | multiplying two shared secrets | product of degree-t polynomials has degree 2t | multiplication possible iff n > 2t with degree reduction (BGW 1988); multiplicative LSSS (Cramer-Damgard-Maurer 2000) | CARRY | RANK: enough parties (n > 2t) | N | 1988; 2000 | [memory] | T+ |
| C10 | ciphertexts | additively homomorphic (Paillier) or | multiplicatively homomorphic (RSA, ElGamal) | — | both at once: Gentry 2009; noise adds under +, multiplies under ×; bootstrapping resets it | CARRY | bootstrapping / modulus switching | N | 2009 Gentry | [memory] | T+ |
| C11 | Z/p, small neural networks | modular addition | modular multiplication | — | networks trained on modular addition learn Fourier features and trig identities (Nanda et al. 2023); two-layer analysis of feature composition and grokking (Feb 2026); ReLU MLPs show a different weight structure (Mar 2026); multiplication and polynomials get their own Fourier representations (2024) | NONE | LOG/characters: the learned device is the homomorphism into rotations | N | 2023-2026 arXiv:2602.16849, 2603.23784, 2402.16726 | [abstract] | — |
| C12 | decimal strings, transformers | addition: learned with right positional encodings | multi-digit multiplication: fails without scratchpad | carries couple all positions | long-range carry dependencies block learning; implicit chain-of-thought training fixes it (2025) | CARRY | scratchpad = writing the carries down | N | 2025 | [memory] | T+ |
| C13 | Boolean functions | AND/OR | MOD_m gates | — | AC0[p] cannot compute MOD_q (Razborov-Smolensky 1987); composite modulus ACC0: only NEXP ⊄ ACC0 (Williams 2011) | UNK | polynomials over one field | — | 1987; 2011 | [memory] | X1 |
| C14 | cyclic group G = F_p^× | group law only: discrete log needs √∣G∣ steps (Shoup 1997 generic model) | the lift to integers (additive size, smoothness) | — | index calculus: L[1/3]; quasi-polynomial in small characteristic (Barbulescu-Gaudry-Joux-Thome 2014) | CRIT | FREE (generic group): the one-structure model is solved exactly | — | 1997; 2014 | [memory] | X1 |
| C15 | n×n matrices over (min,+) | ring product: n^ω by cancellation | tropical product | — | no truly subcubic algorithm for (min,+) product; best n^3/2^{Ω(√log n)} (Williams 2014) | TIE | — | — | 2014 Williams | [memory] | X2 |

## Field 5 Probability and statistics

| id | set | structure A, alone | structure B, alone | linking law | mixed question and status | WHERE | taming device | LOSES | year, source | tag | TIE? |
|---|---|---|---|---|---|---|---|---|---|---|---|
| S01 | stochastic processes | additive noise dX = σ dW: Gaussian | multiplicative noise dX = σX dW: lognormal | Ito: d log X = dX/X - σ^2/2 dt | mixed (Kesten-type) dX = (a+bX)dW: stationary law with power tail | CARRY | LOG, paying the Ito term | N | 1944 Ito | [memory] | T+ |
| S02 | positive random variables | sums: CLT, normal | products: lognormal (Gibrat) | — | sum of lognormals: no closed form; in the subexponential tail regime sum ≈ max, in the bulk neither | TIE | LOG in the tail (single big jump) | P | 1960 Fenton | [memory] | T+ |
| S03 | joint distributions | product (independence) | mixture (sum over latent class) | — | identifiability of latent class models: Kruskal 1977 rank condition; generic identifiability (Allman-Matias-Rhodes 2009) | NONE | RANK and genericity | N | 1977; 2009 | [memory] | X2 |
| S04 | contingency tables | additive margins (sufficient statistics) | multiplicative (log-linear) parametrisation | model = toric variety ∩ simplex | Markov bases (Diaconis-Sturmfels 1998); MLE unique (Birch); existence decided by a polytope face | NONE | LOG / toric | N | 1998 | [memory] | X2 |
| S05 | graphical models | sum-product (marginals) | max-product (MAP) = its tropicalisation | — | each alone polynomial on trees; marginal-MAP (max over some variables, sum over others) NP^PP-complete, hard even on trees (Park-Darwiche 2004) | COMM | — | — | 2004 | [memory] | — |
| S06 | risks under two exposures | additive scale (risk difference, RERI) | multiplicative scale (risk ratio) | RERI = RR11-RR10-RR01+1 | if both exposures have effects, interaction cannot vanish on both scales; sign can differ between scales (VanderWeele-Knol 2014 tutorial) | CARRY | report both scales | N | 2014 | [abstract] | — |
| S07 | independent random variables | X+Y: cumulants add (log of Fourier transform) | XY: Mellin transform multiplies | — | no transform linearises both; free case: R- and S-transforms, again separate | NONE | independence / FREE | N | — | [memory] | — |
| S08 | stratified 2×2 tables | averaging over strata | ratio measures (odds ratio) | Jensen gap | Simpson reversal; non-collapsibility of the odds ratio without confounding | CARRY | choose a collapsible measure | N | 1951 Simpson | [memory] | — |
| S09 | positive data | additive digits | scale invariance | log x mod 1 | Benford's law holds for products and scale-invariant laws, fails for narrow additive ones | NONE | LOG | N | 1938 Benford | [memory] | — |
| S10 | R, recursion X' = AX+B | pure multiplicative part: lognormal drift | pure additive part: random walk | one affine step | stationary tail P(X>x) ~ c x^{-κ} with E[A^κ]=1 (Kesten 1973, Goldie 1991) | CRIT | renewal theory on log scale | N | 1973; 1991 | [memory] | X1 |

## Field 6 Chemistry and biology

| id | set | structure A, alone | structure B, alone | linking law | mixed question and status | WHERE | taming device | LOSES | year, source | tag | TIE? |
|---|---|---|---|---|---|---|---|---|---|---|---|
| B01 | species concentrations R^n_{>0} | stoichiometric subspace: linear conservation laws | mass-action monomials | complexes: y -> x^y | weakly reversible deficiency-zero network: exactly one positive equilibrium in each stoichiometric class, complex balanced, locally asymptotically stable, for all rate constants (Horn-Jackson, Feinberg 1972) | NONE | DEF: δ = n - l - s = 0 | N | 1972 | [memory] | X2 |
| B02 | same | same | same | same | deficiency one theorem: at most one positive equilibrium per class when δ_l <= 1, Σδ_l = δ, one terminal class per linkage class (Feinberg 1987, 1995) | NONE | DEF | N | 1995 Feinberg | [memory] | — |
| B03 | same | same | same | same | complex-balanced systems = toric dynamical systems; rate constants admitting them form a toric variety of codimension δ; equilibria = Birch points (Craciun-Dickenstein-Shiu-Sturmfels 2009) | NONE | LOG / toric (binomial steady-state ideal) | N | 2009 CDSS | [memory] | X2 |
| B04 | same | same | same | same | global attractor conjecture (Horn 1974): proven for one linkage class (Anderson 2011), strongly endotactic (Gopalkrishnan-Miller-Shiu 2014), dimension <= 3; full proof proposed (Craciun 2015), first installment published, rest awaited (2025 survey); open cases: dimension >= 4 with boundary steady states on faces of dimension >= 1 and codimension >= 2 | TIE | toric differential inclusions | N | 1974-2025 arXiv:2501.06354, 1501.02860 | [abstract] | T+ |
| B05 | same | same | same | same | absolute concentration robustness for δ=1 networks with two non-terminal complexes differing in one species (Shinar-Feinberg 2010); multistationarity decided by sign conditions (Muller et al. 2016) | UNK | DEF; sign vectors (oriented matroids) | N | 2010; 2016 | [memory] | — |
| B06 | genotypes {0,1}^L | additive fitness across loci | multiplicative fitness across loci | log | epistasis is scale dependent; multiplicative selection generates no linkage disequilibrium; selection and recombination commute iff fitness is multiplicative | COMM | LOG when fitness is multiplicative | N | — | [memory] | — |
| B07 | quantitative trait | additive genetic variance V_A | gene action with dominance and epistasis | average effects (least-squares projection) | V_A is most of the genetic variance even with strong epistatic gene action (Hill-Goddard-Visscher 2008), because allele frequencies are mostly extreme | NONE | genericity: U-shaped frequency spectrum | P | 2008 | [memory] | — |
| B08 | population trait mean | selection term Cov(w,z)/w¯ | transmission term E(wΔz)/w¯ | Price equation | exact but dynamically insufficient: second moments need third moments | CARRY | moment closure assumptions | — | 1970 Price | [memory] | — |
| B09 | body size data | arithmetic scale, additive error | log scale, multiplicative error | Y = a M^b | allometric exponent: 3/4 (Kleiber; West-Brown-Enquist 1997) contested; fitted b depends on the error scale (Packard 2008 onward) | CARRY | LOG with back-transformation correction | P | 1932; 1997; 2008 | [memory] | — |
| B10 | haplotype frequencies | recombination: solved by Mobius inversion on the partition lattice (Baake 2001; Geiringer 1944) | selection | — | recombination alone linearises exactly; with general selection no closed solution | COMM | Mobius inversion (for recombination alone) | — | 1944; 2001 | [memory] | — |

## Field 7 Economics and social science

| id | set | structure A, alone | structure B, alone | linking law | mixed question and status | WHERE | taming device | LOSES | year, source | tag | TIE? |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E01 | wealth trajectories | additive dynamics: ensemble average = time average | multiplicative dynamics: they differ | E log ≠ log E | ergodicity economics: maximise time-average growth (Peters 2019; textbook Peters-Adamou June 2025); critics: equivalent to log utility, untestable (Doctor-Wakker-Wang 2020; Toda 2023) | CARRY | LOG | N | 2019-2025 | [abstract] | — |
| E02 | repeated bets | expected wealth: bet everything | growth rate: Kelly fraction | log | Kelly 1956 optimal growth; Samuelson 1971: not utility-optimal for other utilities | NONE | LOG | N | 1956 | [memory] | — |
| E03 | returns | arithmetic mean | geometric mean | AM-GM | volatility drag: g ≈ μ - σ^2/2 | CARRY | LOG, paying the variance term | N | — | [memory] | — |
| E04 | production | sum over firms (aggregation) | Cobb-Douglas product at each firm | — | aggregate production function exists only under restrictive conditions (Fisher 1969); Pareto-distributed Leontief units aggregate to Cobb-Douglas (Houthakker 1955) | CARRY | a specific distribution of micro units | P | 1928; 1955; 1969 | [memory] | — |
| E05 | price and quantity vectors over time | price index | quantity index | P·Q = value ratio | no index satisfies all of Fisher's tests (Frisch 1930, Eichhorn 1976); Divisia index is path dependent unless preferences are homothetic (Hulten 1973); chain drift | COMM | homotheticity (a genericity/flatness condition) | N | 1922-1976 | [memory] | — |
| E06 | individual preferences | ordinal rankings | a social ranking | — | Arrow 1951: no aggregation; with cardinal comparable utilities: sum (Harsanyi 1955) or product (Nash 1950) are each characterised | DISC | make utilities cardinal (continuous) | P | 1950-1955 | [memory] | — |
| E07 | firm and city sizes | multiplicative growth (Gibrat) | additive entry or lower barrier | — | stationary law is Zipf with exponent 1 (Gabaix 1999) | CRIT | Kesten renewal (S10) | N | 1999 Gabaix | [memory] | — |
| E08 | inputs x_1..x_n | linear (ρ=1) | Cobb-Douglas (ρ -> 0), Leontief min (ρ -> -∞) | CES power mean (Σ a_i x_i^ρ)^{1/ρ} | one family interpolates sum, product and min; elasticity of substitution 1/(1-ρ) is the single parameter | NONE | LOG: this is the Maslov dequantisation family | N | 1961 Arrow-Chenery-Minhas-Solow | [memory] | — |
| E09 | intertemporal choice | time adds | discount factors multiply | D(s+t) = D(s)D(t) | only exponential discounting is time consistent (Strotz 1955; Koopmans 1960); hyperbolic discounting produces preference reversals | NONE | Cauchy functional equation | N | 1955-1960 | [memory] | — |

## Field 8 Number theory

| id | set | structure A, alone | structure B, alone | linking law | mixed question and status | WHERE | taming device | LOSES | year, source | tag | TIE? |
|---|---|---|---|---|---|---|---|---|---|---|---|
| N01 | even N | representations N = a+b: trivial | primes: PNT, RH and GRH as theorems (project baseline) | — | binary Goldbach: open in public sources; exceptional set O(X^{0.72}) (Pintz); N = p+P_2 (Chen 1973); ternary solved (Helfgott 2013) | CRIT | RANK: a third summand; nothing for two | Y | 1937-2013 | [memory] | T+ |
| N02 | N | shift by 2 | primes | — | twin primes: open; bounded gaps (Zhang 2013), <= 246 (Maynard, Polymath 2014); parity barrier stops sieves at level 1/2 | CRIT | RANK: averaging over many shifts | Y | 2013-2014 | [memory] | T+ |
| N03 | N | residue class a mod q (additive) | primes | Dirichlet characters: the dual of (Z/q)^× | infinitely many primes in each class (Dirichlet 1837); error term √x log under GRH (theorem in project baseline) | NONE | characters: additive condition rewritten as multiplicative harmonic analysis | N | 1837 | [memory] | X2 |
| N04 | Z^d | systems of affine-linear forms | primes | — | asymptotics for prime values of every system of finite complexity (Green-Tao 2010, with Ziegler 2012); binary Goldbach and twin primes are the excluded complexity-infinite cases | NONE | RANK: at least two free parameters per pair of forms | Y | 2010-2012 | [memory] | X2 |
| N05 | multiplicative subgroup Γ < F_p^× | Γ as a group: trivial | additive energy E^+(Γ) | — | E^+(Γ) << ∣Γ∣^{5/2} for ∣Γ∣ < p^{2/3} (Heath-Brown-Konyagin 2000), refinements by Shkredov; equivalent to bounds for Gauss sums over Γ; conjectured ∣Γ∣^{2+ε} | CRIT | Stepanov's method (auxiliary polynomial with high-order vanishing: a derivation) | — | 2000-2017 arXiv:1712.00761, 1408.0542 | [abstract] | T+ |
| N06 | triples a+b=c | a,b,c free | all prime factors <= y (smooth) | — | xyz conjecture: solutions with y = (log H)^κ exist iff κ > 3/2; abc gives none for κ < 1 [用 ABC]; GRH gives infinitely many for κ > 8 (Lagarias-Soundararajan 2011) | CRIT | HEIGHT from below, circle method from above | N | 2011 | [memory] | T+ |
| N07 | S-units of a number field | group of S-units: finitely generated, rank ∣S∣-1 (Dirichlet) | the line x+y=1 | — | finitely many solutions (Siegel, Mahler, Lang); count <= 3·7^{d+2s} (Evertse 1984); effective heights (Baker; Gyory); finite-rank groups, n terms (Evertse-Schlickewei-Schmidt 2002) | TIE | HEIGHT: Subspace theorem / linear forms in logarithms | N | 1921-2002 | [memory] | X2 |
| N08 | shifted primes p-1 | primes | ω(n): number of prime factors | — | Erdos-Kac law holds for ω(p-1) (Halberstam 1956) | NONE | level of distribution 1/2 suffices; small primes only | N | 1956 | [memory] | X2 |
| N09 | N | shift n -> n+h | multiplicative functions λ, μ | — | two-point Chowla: logarithmic (Tao 2016); ordinary, O(X/(log X)^c) for nonproportional affine forms (OpenAI, 24 Sept 2026, Lean) [依赖预印本: OpenAI two-point Chowla]; Σμ(n)μ(n+1) << x/(log x)^{1-ε} and a bound for Σ_p μ(p+2) (Lichtman, 20 Nov 2026); μ(a_1n+b_1)f(a_2n+b_2) << x(log x)^{-1/2+η} (Hughes, 9 Dec 2026) | CRIT | entropy decrement, amplifier + bilinear forms | N | 2016-2026 arXiv:2611.28392, 2612.15815 | [abstract] | T+ |
| N10 | N | deterministic (zero-entropy) sequences | Mobius | — | Sarnak's conjecture: open in general (status Aug 2026); under Siegel zeros Chowla and Sarnak hold at infinitely many scales (Chinis, JLMS 2026); k-point Chowla open for k >= 3 | UNK | FREE: disjointness of dynamical systems | — | 2010-2026 | [abstract] | T+ |
| N11 | a^n - b^n | additive expression | its prime divisors | a^n-b^n = Π_{d∣n} Φ_d(a,b) | primitive prime divisor exists except for explicit cases (Zsigmondy 1892); Lucas and Lehmer sequences for n > 30 (Bilu-Hanrot-Voutier 2001) | NONE | cyclotomic factorisation: the additive expression is a norm; plus Baker for BHV | N | 1892; 2001 | [memory] | X2 |
| N12 | perfect powers | consecutive integers | powers | — | x^p - y^q = 1 only 9-8 (Mihailescu 2002); effective finiteness earlier (Tijdeman 1976); Pillai x^p - y^q = k open for every k > 1 | TIE | cyclotomic Galois modules (Stickelberger, Thaine) for k=1; HEIGHT (Baker) for finiteness | N | 1976; 2002 | [memory] | T+ |
| N13 | global field with all its absolute values | each completion: tame (L02, L03) | the diagonal embedding | product formula Π_v ∣x∣_v = 1 | global fields are characterised by the product formula (Artin-Whaples 1945); Northcott finiteness; Vojta's conjectures contain abc and Roth | TIE | HEIGHT | N | 1945 | [memory] | T+ |
| N14 | shifted primes p+h | primes | divisor functions d_k | — | Titchmarsh divisor problem Σ d(p-1) ~ Cx solved (Linnik 1961; Bombieri-Vinogradov); Σ_p d_k(p+h): top ⌈k/2⌉ coefficients of the main polynomial determined (Hughes, Dec 2026) | CRIT | dispersion method; level of distribution 1/2 | N | 1961; 2026 arXiv:2612.15815 | [abstract] | T+ |
| N15 | F_p^× for varying p | primes p (additive size) | multiplicative order of a fixed a mod p | — | Artin's primitive root conjecture: true under GRH (Hooley 1967), hence a theorem in the project baseline; unconditionally all but two primes a (Heath-Brown 1986) | NONE | GRH for Kummer extensions | N | 1967; 1986 | [memory] | X2 |
| N16 | x^n+y^n=z^n | — | — | Frey curve y^2 = x(x-a)(x+b): discriminant (abc)^2, conductor rad(abc) | Fermat (Wiles 1995): the additive relation is packaged into an elliptic curve whose multiplicative invariants are the radical | TIE | modularity + level lowering | N | 1995 | [memory] | T+ |
| N17 | N | sums of s terms | k-th powers, primes | — | Waring and Waring-Goldbach solved for s large (Vinogradov; Wooley; Bourgain-Demeter-Guth 2016 for the mean value); critical number of summands open | CRIT | RANK: enough summands | Y | 1937-2016 | [memory] | T+ |
| N18 | F_p | additive characters ψ | multiplicative characters χ | Gauss sum g(χ,ψ) = Σ χ(x)ψ(x) | ∣g∣ = √p exactly: the two character bases are mutually unbiased; Weil bounds for mixed sums | NONE | FREE: generic relative position of the two bases | N | 1801 Gauss; 1948 Weil | [memory] | X2 |
| N19 | Z | differences | primes | — | every even number a difference of two primes (Maillet/Polignac): open; true under Dickson; in the unordered language of L08 this is the form Goldbach takes | CRIT | genericity (Dickson) would settle it | — | 1849; 1905 | [memory] | T+ |
| N20 | ±1 sequences on N | sums along homogeneous progressions | complete multiplicativity | — | Erdos discrepancy problem: unbounded for every sequence (Tao 2015), reduced to the multiplicative case and solved by the logarithmic two-point Elliott estimate | NONE | entropy decrement; Fourier reduction to multiplicative functions | N | 2015 Tao | [memory] | X2 |
| N21 | shifted primes p-1 | primes | smoothness | — | p-1 is p^θ-smooth for a positive proportion-type count with θ = 0.2961 (Baker-Harman 1998); conjectured any θ > 0 | CRIT | sieve + Bombieri-Vinogradov and beyond | N | 1998 | [memory] | T+ |

## (a) Where the difficulty concentrates, by field

| field | CARRY | COMM | TIE | DISC | CRIT | NONE | UNK | rows |
|---|---|---|---|---|---|---|---|---|
| 1 Logic and decidability | 1 | 0 | 2 | 11 | 0 | 5 | 1 | 20 |
| 2 Algebra and combinatorics | 4 | 1 | 4 | 0 | 4 | 2 | 2 | 17 |
| 3 Analysis and physics | 0 | 8 | 2 | 0 | 0 | 2 | 0 | 12 |
| 4 Computation | 5 | 0 | 2 | 1 | 4 | 1 | 2 | 15 |
| 5 Probability and statistics | 3 | 1 | 1 | 0 | 1 | 4 | 0 | 10 |
| 6 Chemistry and biology | 2 | 2 | 1 | 0 | 0 | 4 | 1 | 10 |
| 7 Economics and social science | 3 | 1 | 0 | 1 | 1 | 3 | 0 | 9 |
| 8 Number theory | 0 | 0 | 4 | 0 | 9 | 7 | 1 | 21 |
| **all** | 18 | 13 | 16 | 13 | 19 | 28 | 7 | 114 |

Reading of the counts [推过]:

- Logic: 11 DISC, 5 NONE. Every undecidable row has a definable infinite discrete set on which both structures act; every decidable row lacks one.
- Analysis and physics: 8 of 12 rows are COMM, and all but P08 are solved: the remainder is a computable series in one scalar or one bracket.
- Computation and number theory are where CRIT lives. A critical exponent is what a tie-locus problem looks like after one has counted instead of decided.
- Probability, biology and economics are CARRY rows with an explicit closed-form remainder (Ito term, Jensen gap, RERI, Price's second term). They are hard only as disputes over which scale is the question.
- Half of the 16 TIE rows are in algebra and number theory, and TIE contains the fully solved mixed questions N07, N12, N16, P11. The fully open N01 and N02 are filed under CRIT and are also on the tie locus (T+ in the last column).

## (b) The decidability map

**Decidable (both structures present, or one structure plus a shadow of the other)**

| theory | row | device |
|---|---|---|
| (R,+,×,<) | L02 | QE |
| (C,+,×) | L12 | QE |
| (Q_p,+,×), finite extensions | L03 | Henselian completion, QE |
| adele ring A_Q | L16 | Feferman-Vaught over the local factors |
| (R,+,×,exp), if Schanuel | L11 | o-minimality + zero test |
| (R,+,×,2^Z) | L17 | one discrete multiplicative group |
| (N,+,V_k) Buchi arithmetic | L05 | automata |
| (N,+,2^x) | L06 | sparse predicate |
| existential (Z,+,∣) | L10 | local-global, NEXPTIME |
| existential F_q((t)) in the ring language | L04 | Anscombe-Fehm |
| (Z,+,0,1,P) without order, if Dickson | L08 | genericity of primes for linear systems |
| monadic (N,S,P), if Schinzel | L09 | same |
| one-variable (N,+,squares), (N,+,cubes), degree <= 3 | L19 | genus of the resulting curve |

**Undecidable**

| theory | row | what is defined |
|---|---|---|
| (N,+,×), and its existential fragment | L01 | — |
| (Q,+,×) | L14 | Z, through all completions |
| O_K and every infinite finitely generated ring, existential | L15 | Z, through an elliptic curve of stable rank |
| (N,+,V_k,V_l), (N,+,k^N,l^N), k,l multiplicatively independent | L05 | × from two digit readings |
| (R,+,×,2^Z,3^Z) | L17 | Z |
| (C,+,×,exp), (R,+,×,sin) | L12, L13 | Z as a kernel / period lattice |
| full (Z,+,∣) | L10 | × |
| (N,+,squares) | L19 | × |
| (N,+,P) | L07 | × under Dickson; undecidable unconditionally (2026) |
| (N,<,φ), (N,+,{u_n}) | L20 | counter machines |
| free modular lattice, 4 generators (word problem) | A09 | — |

**Open**

| theory | row |
|---|---|
| existential theory of Q (H10/Q) | L14 |
| full theory of F_p((t)) | L04 |
| (R,+,×,exp) without Schanuel | L11 |
| exact complexity of existential (Z,+,∣) between NP and NEXPTIME | L10 |
| (Z,+,0,1,P) without Dickson | L08 |
| one-variable Presburger with polynomial predicates of degree >= 4 | L19 |

**The separating feature** [推过]. It is not local compactness: C, R((t)) and every real closed field are decidable and not locally compact; F_p((t)) is locally compact and open. It is not the presence of a valuation as such: Q carries all of them and is undecidable. The feature is

> a decidable mixed theory has no definable infinite discrete set on which both structures act; equivalently only ONE reading of size is active, and the discrete object that reading produces (value group, digit automaton, a single lattice 2^Z) carries one operation only.

Undecidability appears each time a second, incommensurable reading is switched on over the same discrete set: two bases (L05), two lattices (L17), order plus primes (L07 against L08), every place tied by the product formula (L14 against L16). The adele ring is the control: all places present, no relation among them, decidable. The diagonal copy of Q inside it, cut out by the product formula, is undecidable. "One reading tame, two incommensurable readings universal" covers L05, L07/L08, L14/L16, L17, C13 and A17.

**Addition together with a predicate for the primes: exactly what is known**

1. (N,+,P), where < is definable from +. Under Dickson's conjecture multiplication is definable, so the theory is full arithmetic (Bateman-Jockusch-Woods 1993) [memory]. Undecidability holds with no hypothesis (Nieuwveld, arXiv:2611.32977, 24 Nov 2026), by counter machines and the Hildebrand-Maier irregularity of primes in short intervals [abstract]. The same abstract: (N,+,n -> p_n) defines multiplication with no hypothesis. The abstract does not claim that × is definable in (N,+,P) unconditionally.
2. (Z,+,0,1,P) with P the primes and their negatives, no order. Under Dickson: decidable, unstable, supersimple of rank 1 (Kaplan-Shelah, arXiv:1601.07099) [abstract]. Without Dickson: open.
3. Monadic second-order (N,S,P). Under Schinzel's hypothesis: decidable (BJW 1993) [memory].
4. Existential fragment of (N,+,P). Its sentences are finite Dickson-type systems with inequalities. No source was located this round that states its status; under Dickson a decision procedure by admissibility checking is the expected result [灵感].
5. (N,×,P) is Skolem arithmetic (P is definable there) and decidable.

**The logical form of the Goldbach sentence in each**

- In (N,+,×): Π^0_1, a universal quantifier over a bounded search. If false, refutable by computation.
- In (N,+,P): ∀x ∃p ∃q (P(p) ∧ P(q) ∧ p+q = x+x+4). One alternation, quantifier-free matrix, existential block bounded by x. It needs P twice, + once with a free parameter, and the order (through the bound).
- In (Z,+,0,1,P) without order: the same string does not bound p and q and admits negative primes, so it says "every even integer is a difference of two primes" (N19). Dickson makes that true. The decidable theory therefore contains a sentence that looks like Goldbach and is a different statement; what it lacks is the archimedean place.
- In monadic (N,S,P): twin primes are expressible (∀x ∃y>x, P(y) ∧ P(y+2)) and decided by Schinzel. Goldbach is not expressible: the shift N-p is unbounded.
- In any completion or in the adeles: locally true at every place, no content.
- Twin primes in (N,+,P): ∀x ∃p>x (P(p) ∧ P(p+2)), unbounded existential, arithmetically Π^0_2. Goldbach is one level lower than twin primes.

Position of Goldbach on the map [推过]: it sits one step outside every decidable fragment in two independent directions at once. Remove the order and it becomes N19, decided by genericity. Bound the shift and it becomes a monadic statement, decided by genericity. Keep both and the ambient theory is (N,+,P), undecidable. No decidable fragment containing it is on record.

## (c) Mixed questions that were completely solved

| row | question | device | what it has that the unsolved neighbour lacks |
|---|---|---|---|
| N07 | x+y=1 in S-units | height: Subspace theorem, linear forms in logarithms | the multiplicative side is a group of FINITE RANK. Goldbach's multiplicative side is the set of generators of a group of infinite rank, and the condition is "is a generator", not "lies in the group" |
| A04 | few products force many sums | same | same finite-rank hypothesis, supplied by multiplicative Freiman |
| N12 | x^p - y^q = 1 | cyclotomic Galois modules | the constant 1 is a unit in every cyclotomic ring. Pillai's k >= 2 has no such unit |
| N11 | primitive divisors of a^n - b^n | cyclotomic factorisation | the additive expression is itself a norm, so the tie is resolved inside a product identity |
| N16 | Fermat | Frey curve + modularity | perfect powers make the conductor tiny against the discriminant. For p+q=N the conductor is as large as it can be |
| N03 | primes in progressions | characters | the additive condition is periodic and factors through a finite multiplicative group. "N-p is prime" is not periodic in p |
| N04, N17 | linear systems in primes, ternary Goldbach, Waring | rank: a spare free parameter | a second degree of freedom to average over. Binary Goldbach is the unique 3-term 1-parameter case and is the stated boundary of the theorem |
| N08, N14 (k<=2), N15, N20 | typical factorisation of p-1, Titchmarsh, Artin, discrepancy | level of distribution 1/2, GRH | none asks for parity of the number of prime factors of a shifted prime |
| N18 | Gauss sums | exact unbiasedness of the two character bases of F_p | a finite field: both structures are groups acting transitively. On [1,N] neither acts |
| B01, B03, S04 | deficiency-zero networks, toric models | deficiency zero; Birch's theorem | steady-state ideal is binomial. A binomial is a two-term tie and is log-linear. General networks have trinomial and longer steady-state equations |
| B02 | deficiency one | δ_l <= 1 with one terminal class each | one linear relation per linkage class: one carry, handled explicitly |
| P06 | spectrum of a sum of matrices | freeness (Haar relative position, N -> ∞) | relative position is generic and averaged. A specific pair has a specific commutator |
| P07 | range of spectra of A+B | honeycombs, saturation | asks for the set of possibilities, a polytope, not the value for a given pair |
| P01, P03, P04, P09, P10 | uncertainty, Trotter, BCH, duality, Golden-Thompson | the commutator series | the remainder is generated by one bilinear bracket and can be iterated |
| P11 | Stokes phenomenon | connection formulas | a finite rule for crossing the tie locus |
| P12 | Ten Martini | Aubry duality + Diophantine analysis | a self-duality exchanging the two terms |
| L02, L03, L16 | theories of R, Q_p, adeles | completion + QE | no definable discrete set with both operations |
| L06, L08, L09 | Presburger with 2^x; primes without order; monadic with primes | sparsity; Dickson/Schinzel genericity | a single reading of size |
| L10 | existential addition + divisibility | local-global | no quantifier alternation |
| A05 | few sums force many products | incidences | additive structure is given; the multiplicative conclusion is a count |
| A07 | expansion in SL_2(F_p) | sum-product + quasirandomness | mixing is the resource |
| A10 | tropical curve counting | dequantisation | the count is invariant under the deformation |
| A16 | multiplication table | probabilistic model of divisors | uses the additive order only, no additive equation |
| C02 | carries of random addends | Markov chain | addends are random |
| C09, C10 | multiplication on shared or encrypted data | resharing; bootstrapping | an explicit step that clears the remainder |
| S03 | mixture identifiability | Kruskal rank | three independent views |
| S10, E07 | affine random recursion | renewal theory | randomness of the coefficients |
| E08, E09 | CES family; exponential discounting | the deformation family; Cauchy's equation | — |

Three contrasts asked for:

- **S-unit equations against Goldbach** [推过]. Both are points on the line x+y=1 (divide p+q=N by N). In the S-unit case the coordinates lie in a group of finite rank r, and the bound is exponential in r. In Goldbach the coordinates p/N, q/N lie in no fixed finite-rank group as N varies; for a single N the relevant group is generated by all primes below N, rank about N/log N, and the bounds are vacuous. The solved case bounds solutions from ABOVE. Goldbach asks for a solution to EXIST. Height inequalities only ever give upper bounds; this is a second, independent gap.
- **Deficiency zero against general networks** [推过]. δ = dim(ker Y ∩ im I_a): the number of independent linear relations among the monomial exponents that the reaction graph does not show. δ=0: the map from graph to monomials is injective on the relevant span, steady states are binomial, the system is toric. Each unit of δ adds one polynomial condition of length >= 3.
- **Free sums against general sums** [推过]. The spectra determine the spectrum of the sum iff the eigenbases are in generic position. The Hardy-Littlewood prediction for Goldbach is the free-convolution answer (density 1/log p times 1/log q) corrected by the singular series, which is the finite list of places where the two structures are visibly not in generic position. The conjecture says there is no further non-freeness.

## (d) The tie-locus hypothesis, row by row

Hypothesis: after taking logarithms multiplication is addition and addition is a maximum, except where two or more terms are comparable; the hard mixed questions are exactly those that live on that exceptional locus.

Marks in the tables: T+ = hard and on the tie locus (supports); T0 = tame and off it (supports); X1 = hard but not on a tie locus (contradicts "only if"); X2 = on the tie locus and tame or solved (contradicts "if"); — = the notion does not apply (commutator and scale-choice rows).

Counts: T+ 36, T0 3, X1 23, X2 18, not applicable 34.

**Supporting rows (T+)**: L11, L18, A01, A02, A03, A04, A06, A10, A11, A12, A14, A15, P11, P12, C01, C02, C07, C09, C10, C12, S01, S02, B04, N01, N02, N05, N06, N09, N10, N12, N13, N14, N16, N17, N19, N21

**Supporting rows (T0)**: L06, L08, L09

**Contradicting rows, X1 (hard, no tie)**: L01, L04, L05, L07, L10, L12, L13, L14, L15, L16, L17, L19, L20, A16, A17, C03, C04, C05, C06, C08, C13, C14, S10

**Contradicting rows, X2 (tie, yet tame)**: L02, L03, A05, A07, P07, C15, S03, S04, B01, B03, N03, N04, N07, N08, N11, N15, N18, N20

What the contradictions say [推过]:

1. X1 is two populations. The logic rows (L01, L04, L05, L07, L10, L12-L17, L19, L20) are hard through discreteness and a second reading, with no reference to comparable sizes. The computation rows (C03, C04, C05, C06, C08, C13, C14) and S10, A16, A17 are counting problems with a critical exponent. The hypothesis as stated misses discreteness entirely.
2. X2 sorts into five ways of being on a tie and still tame, and each is one missing ingredient:
   - continuous or complete carrier (L02, L03): the tie locus is a definable set of lower dimension;
   - the tie has two terms only (B01, B03, S04, N11): a binomial is log-linear;
   - finite rank on the multiplicative side (N07; also A04);
   - a spare parameter to average over (N04, S03, N20);
   - generic relative position (N03, N18, P07, A05, A07, N08, N15).
3. C15 inverts the hypothesis: (min,+) matrix product is harder than the ring product because Strassen's method needs cancellation. C07 says the same from the other side: the determinant is easy because of cancellation and every unproved lower bound is about circuits that cancel. A tie is a resource for algorithms and an obstruction for lower bounds and for existence proofs.
4. Repaired form [推过]: a mixed question is hard iff it is (i) a tie among at least three terms, (ii) over a discrete carrier, (iii) with the multiplicative side of unbounded rank, (iv) with no spare parameter, (v) with relative position prescribed, not generic. Each solved neighbour of Goldbach in (c) drops exactly one of (i)-(v). Binary Goldbach has all five: p+q=N is three terms; all three are comparable at the archimedean place and are units, hence tied, at every prime not dividing N; the carrier is Z; the rank is π(N); one parameter; and the position is prescribed by N.
5. The commutator rows are outside the hypothesis: the BCH correction depends on relative position, not relative size, and vanishes for commuting operators of equal norm. For integers the two notions merge: p and q tie at a prime l exactly when p ≡ -q mod l, a statement about residues, which is relative position. The p-adic tie locus of p+q is the set of primes dividing N. So for Goldbach "tie locus", "carry" and "relative position" are one object, the factorisation of N, and the singular series is its generating function.

## (e) Loose resemblances, not stated as claims [灵感]

1. Every taming device in the ledger is a homomorphism from one structure into the other (exp, log, a character, a valuation, the Teichmuller section, Fourier transform, ghost map, R-transform, cumulants, Mobius inversion). Every difficulty is that device failing to respect the second structure. The failure is always a two-argument correction: carry cocycle (A11, C02), commutator (P03, P04), Ito term (S01), Jensen gap (E01, S08), RERI (S06), carry polynomial C_p of the arithmetic derivative (A12), chain drift (E05), deficiency (B01). These look like one object, a 2-cocycle or curvature of the linking map, seen in eight fields.
2. Function fields have abc by a derivation (A15). Z has no derivation; its substitute δ(x) = (x - x^p)/p is non-additive by exactly the carry polynomial. "Z is the ring whose derivative has carries" and "Z is the ring where abc was hard" look like the same sentence.
3. Twice in the ledger two terms are easy and three are a new problem: binomial against trinomial steady states (B03), Golden-Thompson for two against three matrices (P10), two views against three for mixtures in reverse (S03), and x+y=1 itself. The tropical line has one vertex and that vertex is P^1 minus three points; Belyi's theorem makes that curve universal for arithmetic. The hard cell of every row may be this one vertex.
4. Undecidability results keep converting irregularity of the second structure into computation: Hildebrand-Maier gaps (L07), rich sequences (L20), two incommensurable bases (L05). Sarnak's conjecture (N10) asserts the same irregularity as a freeness statement. "Mobius is free from deterministic sequences" and "primes plus addition is universal" may be the positive and negative readings of one fact.
5. Deficiency for a set of integers: take the exponent vectors of N, p, q in the free abelian group on primes; their additive relation p+q=N is one linear relation among "complexes" not visible multiplicatively. A number-theoretic deficiency would count additive relations among multiplicatively independent elements below N. For S-units it is finite by N07. Its growth rate for the primes is the Goldbach count.
6. The CES family (E08) and Maslov dequantisation (A10) are the same one-parameter deformation from sum through product to max. Hyperfields (A13) make the limit an algebraic object in which addition is multivalued exactly on ties. A Goldbach statement over the hyperfield of signs or the tropical hyperfield is trivially true; the smallest hyperfield quotient of Z in which it is not trivial is unidentified.
7. Level of distribution 1/2 shows up as a literal count in N14: the top ⌈k/2⌉ coefficients are reached. The Sheng-Suzuki barrier (P05) is an order barrier 2 in a commutator setting. Sum-product is stuck near 4/3. These exponents may all be the same "second-order" limit of methods that use the linking law once.
8. With order removed, Dickson decides the Goldbach-shaped sentence (L08, N19). The archimedean place is the one place where Z has no Witt-vector description and no named carry class (A11). The missing object may be an archimedean carry cocycle.

## Access record

No row is tagged [read text]: no full paper was opened this round. Rows tagged [abstract] rest on an arXiv abstract page fetched this round (L07, L19, L20, A01, A02, A06, N09, N14), on a news report of a preprint (C05), or on search-result snippets of the cited page (the remaining [abstract] rows); twoops.jsonl records which. All other rows are [memory]. Claims of November-December 2026 machine-written proofs (C05, C06 ω <= 9/4, N09 ordinary two-point Chowla) are cited as preprints under the project's fact baseline and marked [依赖预印本].
