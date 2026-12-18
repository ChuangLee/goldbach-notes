# R50 · Signed and unsigned versions of one sum: pairs, bridges, obstructions

Question: a signed quantity and an unsigned quantity are built from the same terms. One is tractable, invariant or governed by a principle; the other is wanted. Which devices make them agree or convert one into the other, and what stops those devices.

Method: literature and reasoning, no numerics. 100 rows, 123 sources in `bridges.jsonl` (ids `R50-<short>`).

Tags: `[read text]` full text opened this round with line locators; `[abstract]` abstract fetched this round, or a search snippet where the jsonl locator says so; `[memory]` recalled. Rows: 85 memory, 10 memory + abstract, 4 abstract, 1 read text.

Bridge codes: **O** orientation making all terms the same sign · **R** restriction to a class where signs agree · **I** isolation to a unique term · **C** categorification / grading · **P** a positivity theorem · **S** a symmetry killing the odd part · **T** truncation with controlled error · **H** reference signal / heterodyne · **N** none known · **X** outside the list.

Column *easy side*: **S** the signed quantity is the tractable one, **U** the unsigned one is.

## Table

### A · algebra and computation (16 rows)

| # | Signed quantity; what governs it | Unsigned quantity; why wanted | Easy side; by how much | Bridge | Obstruction to the bridge | Gross minus net | Year | Source | Tag |
|---|---|---|---|---|---|---|---|---|---|
| A01 | Determinant; multiplicative, Gaussian elimination | Permanent; counts perfect matchings of bipartite graphs | S. P against #P-complete; dc(perm_n) >= n^2/2 | **O** Polya sign change of entries so per = det | K_{3,3} matching minor (bipartite); otherwise #P inside P | per - det = twice the weight of odd permutations | 1913, 1979, 1999 | R50-perm, R50-pfo | [memory] |
| A02 | Pfaffian; Pf^2 = det | Hafnian; perfect matchings of general graphs, Gaussian boson sampling amplitudes | S. P against #P-hard | **O** Pfaffian orientation | no characterisation of Pfaffian non-bipartite graphs | twice the weight of negatively signed matchings | 1961 | R50-pfo, R50-kup | [memory] |
| A03 | Pfaffian of a Kasteleyn-oriented adjacency matrix | Dimer partition function on a surface graph | S. One Pfaffian in the plane; 4^g Pfaffians at genus g | **O** Kasteleyn orientation; sum over 2^{2g} orientations weighted by Arf invariant | genus: orientations form a torsor over H^1(surface; Z/2) = spin structures | per orientation: matchings in the wrong homology class of the surface | 1961, 1999, 2007 | R50-fkt, R50-cimres | [memory] |
| A04 | Pfaffian sum after a basis change with engineered cancellations | Counts of solutions of planar constraint systems | S. Polynomial for realizable signatures; e.g. counting mod 7 easy where mod 2 is hard | **O** holographic basis change into matchgates | matchgate (Grassmann-Pluecker) identities; planarity; dichotomy theorems | none | 2004-2008 | R50-holo | [memory] |
| A05 | Immanant with character chi; det at the sign character | Permanent at the trivial character; intermediate immanants | S. Polynomial when boxes right of first column are bounded, #P-hard otherwise | **P** Schur: on PSD matrices imm_chi/chi(1) >= det, so per >= det; immanants of totally positive matrices are >= 0 | complexity dichotomy in the shape of the partition | per - det >= 0 on PSD matrices | 1918, 1985, 2021 | R50-imm | [memory] |
| A06 | Parity of the number of witnesses, or a unique witness | Existence of a witness | S (unique case). Randomised reduction, success Omega(1/n) | **I** random hash constraints leave exactly one solution | deterministic isolation implies circuit-class collapse; 1/n not improvable by black-box means | none | 1986, 2011 | R50-vv, R50-dkmw | [memory] |
| A07 | Parity counts (parity-P), exact counts (#P) | Truth of alternating-quantifier formulas (PH) | S as oracle: PH inside BPP^{parity-P} inside P^{#P} | **I** isolation at each quantifier, then amplification of parity to counts mod 2^k | union-bound blow-up at each alternation; 2025: that factor dominates and is sometimes unavoidable | none | 1991, 2025 | R50-toda, R50-toda25 | [memory]; 2025 item [abstract] |
| A08 | Count mod 2 (per mod 2 = det mod 2) | Count over Z | S for the permanent; but parity-2SAT is parity-P-complete while 2SAT is in P | **N** mod 2^k for fixed k is polynomial for the permanent; nothing lifts parity to the integer | class collapse | the count minus its parity is even: no content | 1979, 2006 | R50-perm, R50-parp | [memory] |
| A09 | Inclusion-exclusion partial sums S_1 - S_2 + ... | Probability of a union | U wanted, S computable term by term; 2^n terms in full | **T** Bonferroni: truncations alternate above and below | terms S_k grow until k reaches the mean multiplicity | S_1 - P(union) = expected excess multiplicity | 1936 | R50-bonf | [memory] |
| A10 | Moebius function mu(0,1) = reduced Euler characteristic of the order complex | abs(mu) = number of NBC bases = top Betti number | S by recursion; U needs the lattice structure | **P** Rota sign theorem on geometric lattices; shellability puts homology in one degree | posets with homology in several degrees | total Betti number minus abs(chi) | 1935, 1964, 1980 | R50-inc | [memory] |
| A11 | Intersection sizes of at most k of n sets, optimally weighted | Size of the union | S. For k <= O(sqrt n) the union is free within a factor Theta(n/k^2); for k >= Omega(sqrt n) it is fixed to 1+O(e^{-2k/sqrt n}) | **T** linear form with Chebyshev coefficients | pair of families agreeing on all k-wise intersections (LP dual); T_k root spacing 1/k^2 against grid 1/n | none | 1990 | R50-ln | [read text] |
| A12 | Signed sum over systems of lattice paths = determinant | Number of non-intersecting path systems | S. Determinant against enumeration | **S** tail-swap involution cancels every intersecting system | sources and sinks not planar-compatible | weight of intersecting systems, which cancels exactly | 1973, 1985 | R50-lgv | [memory] |
| A13 | Chromatic / characteristic polynomial with alternating coefficients | Acyclic orientations = abs(chi(-1)); NBC sets = abs(coefficients) | equal cost; the signed polynomial carries the unsigned counts | **P** Whitney broken circuits, Stanley reciprocity, log-concavity | none for matroids; fails for general simplicial complexes | none | 1932, 1973, 2018 | R50-ahk | [memory] |
| A14 | Generating function evaluated at q = -1 | Number of fixed points of an involution on the counted set | S. One evaluation | **S** q = -1 phenomenon, cyclic sieving | holds only for specific generating functions | elements in non-trivial orbits | 1994, 2004 | R50-csp | [memory] |
| A15 | Permanent or hafnian of matrices with signed or complex entries | Permanent of non-negative matrices; magnitude abs(Per)^2 | U side easy: FPRAS for non-negative entries; signed entries hard to approximate | **R** non-negative entries; or entries near 1 (zero-free disc, truncated Taylor series of log per) | PH collapse (boson sampling); 2026: weak anticoncentration proved for permanents, polynomial small-ball bound for Gaussian hafnians | none | 2004, 2011, 2017, 2026 | R50-perm, R50-bos, R50-barv, R50-meng26, R50-zhao26 | [memory]; 2026 items [abstract] |
| A16 | Even minus odd Eulerian orientations | Existence of a list colouring; number of Eulerian orientations | S usable as certificate when nonzero; U count is #P-hard | **N** only the one-way inequality abs(net) <= gross | net can vanish with gross positive | none | 1992 | R50-cn | [memory] |

### B · topology and geometry (15 rows)

| # | Signed quantity; what governs it | Unsigned quantity; why wanted | Easy side; by how much | Bridge | Obstruction to the bridge | Gross minus net | Year | Source | Tag |
|---|---|---|---|---|---|---|---|---|---|
| B01 | Euler characteristic; additive, multiplicative, local (Gauss-Bonnet, point counts) | Total Betti number; size of the topology | S. Cell count against ranks of boundary maps | **R** spaces with cells only in even dimension (flag varieties, toric varieties): chi = total Betti | odd-degree classes; on a surface exactly the genus | 2 x sum of odd Betti numbers | 1750, 1895, 1973 | R50-euler | [memory] |
| B02 | Alternating sum of critical points = chi | Number of critical points, bounded below by sum b_k | S. Any Morse function gives chi | **R** perfect Morse functions; lacunary principle (all indices even) | cancelling pairs of adjacent index; torsion | number of critical points in cancelling pairs | 1925, 1982 | R50-morse | [memory] |
| B03 | Lefschetz number = alternating trace on homology | Number of fixed points | S. Linear algebra on homology | **C** Floer homology: nondegenerate Hamiltonian maps have at least sum b_k fixed points; holomorphic maps have all indices +1 | non-Hamiltonian maps; degenerate fixed points | fixed points in pairs of opposite index | 1926, 1988 | R50-lef, R50-arnold | [memory] |
| B04 | Degree = signed count of preimages; homotopy invariant | Number of preimages | S. Homological | **R** holomorphic or orientation-preserving maps: all local signs +1 | folds, where preimages are born in opposite-sign pairs | 2 x number of orientation-reversing preimages | 1911 | R50-deg | [memory] |
| B05 | Signature of the trace form; sign variations of a Sturm chain or of coefficients | Number of real (or positive) roots | S. Linear algebra | **P** Hermite-Sylvester: number of real roots equals the signature exactly; Descartes gives an upper bound and the parity | Descartes alone: slack in multiples of 2 | rank - signature = 2 x number of complex-conjugate pairs | 1637, 1829, 1853 | R50-sturm | [memory] |
| B06 | Welschinger invariant; invariant under moving the points | Number of real rational curves through real points | S. Tropical or recursive computation | **P** positivity and logarithmic equivalence with the complex count on toric del Pezzo surfaces | positive genus: 2026 invariance holds with boundary conjugate pairs and fails with interior ones | complex count - signed real count = non-real curves plus twice the negatively signed real ones | 2003, 2026 | R50-wel, R50-ss26 | [memory]; 2026 item [abstract] |
| B07 | Signature of a quadratic-form-valued count | Rank of the same form = complex count | both read from one object | **C** enrichment to the Grothendieck-Witt ring: rank and signature of one form (27 lines = 15<1> + 12<-1>) | relative orientability; characteristic 2, 3; 2025 conjectural match with Welschinger-Witt invariants proved for degree >= 6 | rank - signature = 2 x number of <-1> summands | 2017, 2023, 2025 | R50-kw, R50-klsw, R50-brw25 | [memory]; 2025 item [abstract] |
| B08 | Casson invariant; surgery formula | Number of irreducible SU(2) representations of pi_1 | S. Surgery formula against representation varieties | **C** instanton Floer homology with Euler characteristic 2 x Casson | reducible connections; non-degenerate perturbation needed | rank of Floer homology - abs(chi) | 1985, 1988, 1990 | R50-casson | [memory] |
| B09 | Seiberg-Witten invariant; diffeomorphism invariant | Number of monopoles / pseudo-holomorphic curves | S | **P** Taubes: on symplectic manifolds SW equals a curve count and is +-1 on the canonical class; monopole Floer homology grades it | positive scalar curvature; wall-crossing at b+ = 1 | none | 1994, 1996, 2007 | R50-sw, R50-floer | [memory] |
| B10 | Alexander polynomial; determinant formula, skein relation | Knot Floer homology rank; genus, fibredness | S. Polynomial time against much harder | **C** knot Floer homology; on alternating knots rank = sum of abs(coefficients) | thick knots: cancellation between adjacent Maslov gradings | rank - sum abs(a_i) | 1923, 2003 | R50-floer | [memory] |
| B11 | Jones polynomial; state sum | Khovanov homology rank; unknot detection | S weaker: Khovanov detects the unknot, Jones not known to | **C** Khovanov homology; thin on alternating knots | thick knots | rank - sum abs(coefficients) | 1984, 1999, 2010 | R50-kh, R50-km | [memory] |
| B12 | Signature b+ - b-; characteristic number | b_2 = b+ + b- | S | **P** Hodge index theorem fixes b+ on Kaehler surfaces; Donaldson: definite forms are diagonal; Furuta: b_2 >= (10/8) abs(sigma) + 2 for spin | indefinite forms; the 11/8 constant is open | 2 x min(b+, b-) | 1954, 1983, 2001 | R50-sig, R50-sw | [memory] |
| B13 | Integral of Gauss-Kronecker curvature = chi | Total absolute curvature, at least the sum of Betti numbers | S | **R** tight embeddings: equality | manifolds with no tight embedding | twice the integral of the negative part of curvature | 1957, 1958 | R50-tac | [memory] |
| B14 | Algebraic intersection number; homological | Geometric intersection number | S | **R** Whitney trick in dimension >= 5 with pi_1 = 1: opposite-sign pairs are removed | dimension 4; fundamental group | 2 x number of Whitney discs needed | 1944, 1961, 1983 | R50-whit | [memory] |
| B15 | Writhe, linking number | Crossing number | S | **R** alternating diagrams: reduced alternating is minimal, Jones span = crossing number | non-alternating knots | crossings removable by isotopy | 1987 | R50-tait | [memory] |

### C · physics (16 rows)

| # | Signed quantity; what governs it | Unsigned quantity; why wanted | Easy side; by how much | Bridge | Obstruction to the bridge | Gross minus net | Year | Source | Tag |
|---|---|---|---|---|---|---|---|---|---|
| C01 | Witten index Tr(-1)^F e^{-beta H}; deformation invariant | Number of zero-energy states; whether supersymmetry breaks | S. Computable at weak coupling | **N** only abs(index) <= number of ground states | boson-fermion pairs can leave or reach zero energy together | 2 x min(n_B, n_F): the pairs that may lift | 1982 | R50-wi | [memory] |
| C02 | Superconformal index / helicity supertrace | Black hole microstate degeneracy e^{S} | S. Protected, computed at weak coupling | **S** horizon rotational symmetry forces J = 0, so (-1)^F = 1 on every horizon microstate; 2025: the unsigned BPS trace is itself perturbatively protected and localises to ensembles of indices | hair modes; (-1)^F oscillations at finite N | states cancelled in boson-fermion pairs | 2009, 2010, 2025 | R50-dgms, R50-cabo | [memory]; 2025 item [abstract] |
| C03 | Fermionic partition function as a sum of signed weights | The same sum with absolute weights (bosonic system), sampleable | U. Average sign = exp(-beta N Delta f) | **N** none in general | NP-hard in general: a generic cure puts NP in BPP | Z_abs - Z = e^{-beta F_B}(1 - <sign>); Delta f is a free-energy density | 2005 | R50-tw | [memory] |
| C04 | Ground-state amplitudes with Marshall signs | Positive amplitudes after sublattice rotation | U after rotation | **O** Marshall sign rule: flip spins on one sublattice | non-bipartite lattice: odd loops, geometric frustration | none | 1955 | R50-nsp | [memory] |
| C05 | Fermion determinant of either sign | Product of two equal real factors | U after pairing | **S** particle-hole, time-reversal or Majorana reflection symmetry pairs the eigenvalues | doping or any term breaking the symmetry | none | 1985, 2005, 2015 | R50-ljy | [memory] |
| C06 | Off-diagonal matrix elements with phases | Stoquastic (non-positive off-diagonal) Hamiltonian | U. StoqMA against QMA | **O** diagonal unitary gauge; 2026: possible exactly when the geometric phase around every cycle of the transition graph vanishes | non-vanishing cycle phase; chiral central charge and topological spins; recognising the condition is PSPACE-complete in general | none | 2016, 2020, 2026 | R50-gsr, R50-vgp | [memory]; 2026 item [abstract] |
| C07 | Oscillatory path integral on the real contour | Integral with constant phase on a deformed contour | U after deformation | **O** Lefschetz thimbles, contour deformation, complex Langevin | many thimbles with different phases; residual sign from the complex Jacobian | none | 2010-2026 | R50-thim | [abstract] |
| C08 | Fermion operators with exchange signs | Boson or spin operators | equal in 1D | **O** Jordan-Wigner string; in 2D a Z_2 gauge field with modified Gauss law | choice of spin structure; 2^{2g} of them on genus g | none | 1928, 2018 | R50-ckr | [memory] |
| C09 | Pfaffian of the Dirac operator, including its sign | abs(Pf) = sqrt(det), always defined | U | **R** anomaly cancellation: field content with an even number of doublets | mod 2 index; pi_4(SU(2)) = Z/2; a cobordism class | none | 1982 | R50-ganom | [memory] |
| C10 | Torus partition function with (-1)^F inserted; elliptic genus | Thermal partition function | S. Protected and holomorphic | **O** sum over all spin structures (GSO), the same 2^{2g} sum as Kasteleyn's | genus; modular invariance needs all sectors together | twice the fermionic-state contribution | 1977, 1987 | R50-wi, R50-cimres | [memory] |
| C11 | Index n+ - n- of a Dirac or Dolbeault operator; characteristic number | Number of zero modes n+ + n-; dimension of a moduli space | S | **P** vanishing theorems (Kodaira, Lichnerowicz, Aharonov-Casher) kill one chirality | jumping loci where both kernels are nonzero | 2 x min(n+, n-) | 1963, 1979 | R50-asit | [memory] |
| C12 | Geometric phase, sign change around a conical intersection | Probability density, blind to it | U measured directly | **H** interference with a reference path | non-zero flux of Berry curvature: no global real positive gauge | none | 1958, 1959, 1984 | R50-gphase | [memory] |
| C13 | Path integral with boson-fermion cancellation under a supercharge | Sum over fixed points of the supercharge | S exact | **I** localisation: everything off the fixed locus cancels in pairs | needs an off-shell supercharge; non-compact or non-isolated fixed loci | all non-BPS configurations | 1982, 1988, 2007 | R50-pestun | [memory] |
| C14 | Spin correlations with couplings of mixed sign | Correlations of the ferromagnet | U. Monotone, non-negative, Lee-Yang zeros on a circle | **P** GKS, FKG, Lee-Yang for ferromagnetic couplings | frustration: a loop with an odd number of negative couplings | none | 1952, 1967 | R50-gks | [memory] |
| C15 | Pfaffian / Kac-Ward determinant of the planar Ising model | Partition function; ground state of a spin glass | S. Polynomial in the plane, NP-hard off it | **O** Kasteleyn orientation of the decorated lattice | non-planarity; genus | none | 1952, 1966, 1982 | R50-bara, R50-fkt | [memory] |
| C16 | Quasi-probability (Wigner) representation with negative cells | Genuine probability distribution to sample | U. Sampling cost grows as negativity squared | **R** stabiliser and Gaussian states and operations: no negativity | contextuality | l1 norm - 1 = twice the negative mass | 2012, 2015 | R50-pwb | [memory] |

### D · number theory (17 rows)

| # | Signed quantity; what governs it | Unsigned quantity; why wanted | Easy side; by how much | Bridge | Obstruction to the bridge | Gross minus net | Year | Source | Tag |
|---|---|---|---|---|---|---|---|---|---|
| D01 | Sums of mu or lambda; governed by zeros of zeta (RH is a theorem in this project's baseline) | Sums of Lambda; primes | equal for full sums; in two-point problems the signed side is ahead | **T** Lambda = mu * log, cut by Vaughan or Heath-Brown into Type I and Type II sums | the Type II range; parity | Lambda +- lambda-weighted sums separate P_1 from P_2 | 1977, 1982 | R50-vau | [memory] |
| D02 | Truncated Moebius sums over d dividing n, d <= D | Indicator of primes | S. Type I information suffices | **O** Selberg: square the weight so every term is >= 0 | upper bounds only, off by 2 at the linear sieve limit | the sieve majorant minus the prime indicator sits on P_2-like numbers | 1915, 1947 | R50-sels | [memory] |
| D03 | Liouville-twisted version of any sieve-admissible sequence | The sequence itself | neither: both have the same sieve data | **N** none inside sieve axioms | parity: the twist by lambda is invisible to Type I sums | twice the part with an odd number of prime factors | 1949, 2007 | R50-taop | [memory] |
| D04 | Lambda_k = mu * log^k for k >= 2 | Lambda = Lambda_1 | S. Asymptotic under level of distribution 1 | **T** Bombieri's asymptotic sieve; one bilinear condition added by Friedlander-Iwaniec reaches k = 1 | parity: k >= 2 sums are symmetric between even and odd factor counts | none | 1976, 1998 | R50-taop, R50-fi | [memory] |
| D05 | Split of the Selberg sum into primes and products of two primes | The symmetric sum: sum log^2 p + sum log p log q = 2x log x + O(x) | U. Elementary | **X** iteration of the symmetry formula on itself (Erdos-Selberg) | works for the full sequence only; no analogue in sifted sets | the P_1 - P_2 imbalance | 1949 | R50-taop | [memory] |
| D06 | Bilinear sums with Jacobi-symbol cancellation over Gaussian integers | Primes of the form x^2 + y^4 | U reached | **R** sequences carrying number-field structure that supplies Type II estimates | sparse sequences without such structure | none | 1998, 2001 | R50-fi | [memory] |
| D07 | Type II sums bounded by Gowers norms | Primes p^2 + n q^2 with p, q prime | U reached | **R** Type I/II in Q(sqrt(-n)) with concatenation and the quasipolynomial inverse theorem | n = 0 or 4 mod 6 only; binary additive problems have no such Type II input | none | 2024-2026 | R50-gs24 | [abstract] |
| D08 | Weighted sieve sums with switching | Representations N = p + p' | S side gives p + P_2 | **T** Chen: weighted sieve plus reversal of roles | parity stops it at P_2 | the P_2 representations | 1973 | R50-chen | [memory] |
| D09 | Multidimensional Selberg weights | Two primes among k shifts | S side gives bounded gaps | **R** ask a parity-neutral question: at least two of k | parity blocks gap 2 (gap 6 under GEH) | none | 2005, 2013 | R50-may | [memory] |
| D10 | Character sum -(w/2d) sum a chi(a), or L(1, chi) | Class number h(-d), a count | equal: an identity | **P** the count is >= 1, so L(1, chi) >= pi/sqrt(d) | Siegel zero for anything stronger unconditionally; absent under the GRH baseline | none | 1839, 1935 | R50-cnf | [memory] |
| D11 | Class numbers weighted by oscillating polynomials (Eichler-Selberg) | Unweighted class number sums (Hurwitz-Kronecker = divisor sums) | U. Closed form | **X** a trace formula identity: the signed sums are traces of Hecke operators | cusp-form contribution has no closed form | the cuspidal trace | 1860, 1956 | R50-cnf | [memory] |
| D12 | Root number: a product of local signs | Rank of the elliptic curve | S. Local computation | **I** analytic rank <= 1: the sign plus one non-vanishing fixes the rank exactly | the sign sees rank only mod 2; rank >= 2 | rank minus its parity | 1986, 1988, 2010 | R50-bsd | [memory] |
| D13 | Sum over zeros x^rho / rho; each term of size x^{1/2}/abs(rho) | The same sum in absolute value | U trivially bounded, loses log^2 x | **P** Weil positivity criterion, equivalent to RH | phases of x^{i gamma} are controlled only through pair correlation | the cancellation among zeros | 1859, 1952 | R50-expl | [memory] |
| D14 | Partial sums of lambda and mu | One-sided bounds L(x) <= 0, abs(M(x)) < sqrt(x) | neither | **P** conjectured positivity, false [已证伪]: Haselgrove 1958, Odlyzko-te Riele 1985 | linear independence of zero ordinates makes the sums change sign | none | 1919, 1958, 1985 | R50-polya, R50-mert | [memory] |
| D15 | lambda in almost all short intervals; two-point Chowla with log weights | Primes in almost all short intervals; twin primes | S far ahead: any length tending to infinity against x^{2/15} | **N** none | lambda is multiplicative at small primes, Lambda is not; parity | none | 2015, 2024 | R50-mr, R50-taoc, R50-gm | [memory] |
| D16 | Minor-arc integral of S(alpha)^2 e(-N alpha) | Integral of abs(S)^2 = N log N | U exact by Parseval, and larger than the main term | **N** ternary only: sup abs(S) times the L^2 integral | taking absolute values discards the one phase that matters | everything: gross exceeds the main term by log N | 1937, 2013 | R50-circ | [memory] |
| D17 | Sign patterns of lambda in binary decompositions | Primes in the same decompositions | S reached (2024 under GRH baseline; 2026) | **R** complete multiplicativity of lambda on integers below p | the argument is specific to completely multiplicative signs | none | 2024, 2026 | R50-shus, R50-meng | [abstract] |

### E · probability and statistics (12 rows)

| # | Signed quantity; what governs it | Unsigned quantity; why wanted | Easy side; by how much | Bridge | Obstruction to the bridge | Gross minus net | Year | Source | Tag |
|---|---|---|---|---|---|---|---|---|---|
| E01 | Signed measure mu | Total variation abs(mu) = mu+ + mu- | equal | **R** Hahn decomposition: a positive set and a negative set always exist | none: sets form a Boolean algebra, no cycles | 2 mu- | 1921 | R50-hahn | [memory] |
| E02 | Cumulants; additive under independence | Moments; tail bounds | S for sums of independent variables | **T** Moebius inversion on set partitions; Edgeworth truncation | Marcinkiewicz: truncating cumulants above order 2 never gives a positive law | none | 1939, 1959 | R50-cum | [memory] |
| E03 | Fermionic Wick sum = Pfaffian / determinant | Bosonic Wick sum = hafnian / permanent | S | **P** determinant of a PSD kernel is >= 0: the signed sum is itself a probability (determinantal process) | non-Hermitian kernels | per - det of the kernel minor: bunching minus anti-bunching | 1918, 1950, 1975 | R50-iss | [memory] |
| E04 | Mayer series: sum over connected graphs with signs | Sum over trees with absolute weights (majorant) | U bounds S | **P** Groeneveld alternation for repulsive potentials; Penrose tree-graph identity | radius 1/(e C(beta)) is set by a zero at negative activity | the cancelled non-tree graphs | 1937, 1962, 1963, 2026 | R50-py, R50-scola | [memory]; 2026 item [abstract] |
| E05 | Ursell functions (connected correlations) | Full correlations | S decays, U does not | **P** sign theorems for the Ising ferromagnet: u_4 <= 0, alternating signs of u_{2n} | non-ferromagnetic couplings | none | 1974, 1975, 1986 | R50-urs | [memory] |
| E06 | Polymer cluster expansion of log Z | Its majorant with absolute activities | U bounds S | **T** Kotecky-Preiss, Dobrushin, Fernandez-Procacci; 2022: necessary and sufficient for non-negative potentials through a sign-flipped Kirkwood-Salsburg operator | zero of Z at negative activity | none | 1986, 1996, 2007, 2022 | R50-fp, R50-jk | [memory]; 2022 item [abstract] |
| E07 | Independence polynomial at -p | Probability that no bad event occurs | S decides U | **T** local lemma e p (d+1) <= 1; Shearer's exact region; 2025 multi-body zero-free criterion | nearest zero on the negative real axis | none | 1975, 1985, 2005, 2025 | R50-ssok, R50-neu | [memory]; 2025 item [abstract] |
| E08 | S_1 minus pair terms | Family-wise error probability | S | **T** Hunter-Worsley: subtract pair terms along a spanning tree | pair terms closing a cycle are not allowed | S_1 - P(union) | 1976, 1982 | R50-worsley | [memory] |
| E09 | Alternating theta series for the Kolmogorov distribution | The same function as a positive series | S fast at large argument, U fast at small argument | **X** Jacobi theta inversion (Poisson summation) turns the alternating series into a positive one | needs a modular structure | none | 1933 | R50-ks | [memory] |
| E10 | Inclusion-exclusion for the probability of no event | Poisson value e^{-lambda} | U | **T** Chen-Stein and Janson: error from dependency neighbourhoods only | dense dependency graph | none | 1975, 1989, 1990 | R50-stein | [memory] |
| E11 | Covariances of mixed sign | Non-negative covariances of increasing events | U | **P** Harris / FKG on distributive lattices with log-supermodular measure | antiferromagnetic or non-monotone structure | none | 1960, 1971 | R50-fkg | [memory] |
| E12 | Derangement series n! sum (-1)^k / k! | The count itself = round(n!/e) | S. Depth k errs by n!/(k+1)! | **T** plain truncation; mean multiplicity is 1 | none | none | 1708 | R50-der | [memory] |

### F · chemistry, biology, economics, social science (12 rows)

| # | Signed quantity; what governs it | Unsigned quantity; why wanted | Easy side; by how much | Bridge | Obstruction to the bridge | Gross minus net | Year | Source | Tag |
|---|---|---|---|---|---|---|---|---|---|
| F01 | Net reaction flux J+ - J-; set by Delta G | One-way fluxes J+, J-; enzyme load, isotope turnover | S. Mass balance | **H** isotope tracer as reference; flux-force relation J+/J- = e^{-Delta G/RT} | multi-step pathways: the relation holds per elementary step | 2 J-: futile exchange | 2007 | R50-bq | [memory] |
| F02 | Net primary production | Gross primary production | S. Biomass change | **H** light-dark bottles, oxygen isotopes | respiration in the light differs from the dark | respiration | 1927 | R50-gpp | [memory] |
| F03 | Net exports X - M; savings-investment identity | Gross trade X + M; exposure, integration | both measured | **N** none | none | X + M - abs(X - M) = intra-industry trade | 1975 | R50-gl | [memory] |
| F04 | Net capital flow = current account | Gross inflows and outflows; financial fragility | S. Accounting identity | **N** none | gross positions are not pinned by any identity | two-way flows | 2011 | R50-fw | [memory] |
| F05 | Net employment change | Job creation + job destruction | S. Aggregate counts against establishment microdata | **N** none | none | excess reallocation = creation + destruction - abs(net) | 1992 | R50-dh | [memory] |
| F06 | Net directional selection (average rate ratio) | Total selection including opposing components | S. One ratio | **H** neutral sites as reference (McDonald-Kreitman); frequency-spectrum signatures | balancing selection leaves net change near zero | selection that cancels in the mean | 1966, 1991 | R50-mk, R50-bal | [memory] |
| F07 | Edge signs of a social network | A two-camp split with every edge satisfied | U after switching, when balanced | **O** Harary switching: flip one camp | a cycle with an odd number of negative edges; frustration index is NP-hard, polynomial on planar graphs | frustration index = minimum unsatisfied edges | 1953, 1982, 2019, 2025 | R50-sg, R50-aref, R50-meso, R50-bara | [memory] |
| F08 | Vote margin; decides the seat | Turnout; legitimacy, wasted votes | both counted | **N** none | none | turnout - margin = 2 x losing votes | 2015 | R50-eg | [memory] |
| F09 | Net charge sum c_i z_i; pinned at 0 by electrostatics | Ionic strength (1/2) sum c_i z_i^2; total ion count | S fixed a priori | **H** conductivity and colligative properties read the unsigned total | none | twice the counter-ion charge | 1921, 1923 | R50-ion | [memory] |
| F10 | Net synaptic current; drives spiking | Total excitatory and inhibitory conductance; gain, energy | S seen in the membrane potential | **I** voltage clamp at one reversal potential silences one sign | space-clamp errors; tight balance leaves a small residual | the cancelled current, of the order of each input in loose balance | 1996, 2021 | R50-am | [memory] |
| F11 | Net exposure of each dealer | Gross notional; counterparty risk | S | **O** compression: delete closed chains of exposures, every net position kept | chains crossing institutions that do not take part; bilateral-only netting | compressible notional = cycle mass of the exposure graph | 2017 | R50-dr | [memory] |
| F12 | Enantiomeric excess; read by optical rotation | Total concentration of both enantiomers | both | **H** chiral reference (chiral column or shift reagent) separates the two | achiral probes read only the total, optical rotation only the difference | 2 x minor enantiomer | 1848 | R50-ee | [memory] |

### G · signal and data (12 rows)

| # | Signed quantity; what governs it | Unsigned quantity; why wanted | Easy side; by how much | Bridge | Obstruction to the bridge | Gross minus net | Year | Source | Tag |
|---|---|---|---|---|---|---|---|---|---|
| G01 | Signal with sign or phase | Magnitudes of linear measurements | U is what detectors give | **R** generic oversampling: 2n-1 real or about 4n complex magnitudes fix the signal up to global phase | global phase always lost; in the real case the complement property | none | 1972, 2006 | R50-pr | [memory] |
| G02 | Rank-one PSD lift x x* | Quadratic magnitude data, now linear in the lift | S after lifting | **P** PhaseLift: positivity of the lift selects the solution | structured (Fourier) measurements break the guarantee | none | 2011 | R50-pl | [memory] |
| G03 | Complex optical field | Recorded intensity | U | **H** holography: add a known reference wave | coherence length | none | 1948 | R50-holog | [memory] |
| G04 | Amplitude and phase of a carrier | Detector power | U | **H** heterodyne / homodyne mixing with a local oscillator; lock-in detection | oscillator phase noise | none | 1901, 1941 | R50-het, R50-lock | [memory] |
| G05 | Baseline phases corrupted by station errors | Closure phases around triangles | U invariant | **S** station errors are a coboundary and cancel on every closed loop | N-1 of the N(N-1)/2 phases stay free | none | 1958 | R50-clo | [memory] |
| G06 | Fourier phase | Bispectrum; power spectrum | U estimable under unknown shifts | **S** triple correlation is shift-invariant and keeps phase | sample cost 1/SNR^3 | none | 1963, 2017 | R50-bis, R50-mra | [memory] |
| G07 | Complex visibility | Squared modulus of visibility from intensity correlations | U. No optical phase stability needed | **S** third-order correlations give the cosine of the closure phase; 2025: first on-sky attempt, lab validation | cosine only; signal falls with order | none | 1956, 2025 | R50-hbt, R50-hess | [memory]; 2025 item [abstract] |
| G08 | Signs of random projections | Magnitudes, discarded | S. One bit per sample; direction recovered, norm not | **H** dither: known random thresholds restore the norm | scale invariance of the sign | none | 2008, 2011 | R50-pv | [memory] |
| G09 | One thresholded bit of each magnitude | Full magnitudes | S. O(n) samples | **H** a known threshold plays the reference | sparse case costs k^2-type samples | none | 2024-2026 | R50-cy | [abstract] |
| G10 | Pairwise relative signs or angles | Node values up to one global sign | S local, U global | **O** synchronisation: spanning-tree integration, eigenvector or SDP | inconsistent cycles under noise; worst case is frustration index | number of violated pairs | 2009 | R50-sing | [memory] |
| G11 | Wrapped phase gradients | Unwrapped phase surface | S measured | **O** integrate along paths avoiding branch cuts | residues: elementary loops with non-zero sum; pairing them is a matching problem | none | 1988 | R50-insar | [memory] |
| G12 | Structure-factor phases | Diffraction intensities | U measured | **P** direct methods: positivity and atomicity of the density constrain triplet phase sums; heavy-atom reference as second route | large structures: triplet relations lose strength as 1/sqrt(N) | none | 1952, 1953 | R50-dm | [memory] |

## (a) Bridge types by field

| Field | O | R | I | C | P | S | T | H | N | X | rows | absent |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A algebra and computation | 4 | 1 | 2 | · | 3 | 2 | 2 | · | 2 | · | 16 | C, H |
| B topology and geometry | · | 6 | · | 5 | 4 | · | · | · | · | · | 15 | O, I, S, T, H |
| C physics | 6 | 2 | 1 | · | 2 | 2 | · | 1 | 2 | · | 16 | C, T |
| D number theory | 1 | 4 | 1 | · | 3 | · | 3 | · | 3 | 2 | 17 | C, S, H |
| E probability and statistics | · | 1 | · | · | 4 | · | 6 | · | · | 1 | 12 | O, I, C, S, H |
| F chemistry, biology, economics, social science | 2 | · | 1 | · | · | · | · | 5 | 4 | · | 12 | R, C, P, S, T |
| G signal and data | 2 | 1 | · | · | 2 | 3 | · | 4 | · | · | 12 | I, C, T |
| all | 15 | 15 | 5 | 5 | 18 | 7 | 11 | 10 | 11 | 3 | 100 | |

Easy side by field (signed / unsigned / neither or both): A 13/2/1; B 14/0/1; C 6/9/1; D 7/6/4; E 7/4/1; F 8/1/3; G 5/7/0.

Readings of the count table.

- Categorification (C) occurs only in topology. Number theory, probability, physics, the social fields and signal processing have no instance in this ledger. The nearest things elsewhere are A10 (shellability puts the homology in one degree) and B07 (a quadratic form whose rank and signature are the two counts).
- Reference signal (H) occurs in physics, the applied fields and signal processing, and nowhere in algebra, topology, number theory or probability.
- Truncation (T) is the main bridge of probability and of sieve theory and is absent from topology, physics, the applied fields and signal processing.
- Orientation (O) is the main bridge of physics and of matching theory. Number theory has one instance (D02, squaring the sieve weight), and it gives an inequality, not an equality.
- Isolation (I) is rare everywhere: A06, A07, C13, D12, F10.
- Number theory is the only field with a row where the conjectured positivity theorem was false (D14) and the only field whose central row (D03) has neither side easy.
- Direction of the pair. In algebra and topology the signed side is the easy one in 27 of 31 rows. In physics and signal processing the unsigned side is the easy one in 16 of 28 rows (the detector or the sampler gives magnitudes). Number theory is split 7 / 6 / 4: the sieve hands over the unsigned symmetric sum (D05, D16), the Liouville results hand over the signed one (D15, D17), and the wanted quantity sits between them.

## (b) Obstructions grouped by shape

**Shape 1 · a cycle whose sign product is negative** `[推过]`

One object under seven names. A graph carries a sign (or phase) on each edge. Vertex switching changes the signs by a coboundary. All signs can be made positive exactly when every cycle has product +1, i.e. when the class in H^1(G; Z/2) (or H^1(G; U(1))) is zero.

| Field | Name of the class | Row |
|---|---|---|
| social networks | unbalanced cycle; frustration index | F07 |
| spin systems | frustrated plaquette | C14, C15 |
| quantum Monte Carlo | failure of the Marshall rule on a non-bipartite lattice; non-vanishing geometric phase on the transition graph (2026) | C04, C06 |
| matching theory | graph with no Pfaffian orientation; K_{3,3} | A01, A02 |
| interferometry | non-zero closure phase (here the class is the signal, the coboundary is the noise) | G05, G07 |
| radar, MRI | residue of the wrapped phase | G11 |
| synchronisation | inconsistent cycle | G10 |
| multiple testing | pair terms may be subtracted along a tree and not around a cycle | E08 |
| finance | closed chain of exposures (here the cycle is the removable part) | F11 |

Deciding whether the class vanishes is a breadth-first search. Finding the smallest repair is MAX-CUT, NP-hard, and polynomial on planar graphs (Barahona) through matchings, i.e. through the Kasteleyn bridge of row A03. The planar case of the obstruction in one field is solved by the bridge of another.

**Shape 1' · the same class on a surface: genus** `[推过]`

Kasteleyn orientations on a genus-g surface (A03), spin structures for bosonisation (C08) and the GSO sum over fermion boundary conditions (C10) are one set: a torsor over H^1(surface; Z/2) with 2^{2g} elements and an Arf invariant. The repair is the same in all three: sum over all 2^{2g} choices with Arf signs. Cost of the bridge is 4^g.

**Shape 2 · cancellation between adjacent degrees of a complex** `[推过]`

Odd Betti numbers (B01; on a surface this is again the genus, b_1 = 2g), critical points of adjacent index (B02), thick knots (B10, B11), posets that are not Cohen-Macaulay (A10), both kernels of a Dirac operator non-zero (C11), boson-fermion pairs at zero energy (C01), opposite-sign preimages at a fold (B04), opposite-sign intersection points (B14), complex-conjugate root pairs (B05). In each case gross − net = 2 × (number of cancelling pairs), and the bridge is a vanishing theorem that empties one parity (R or P) or a grading that keeps the pairs apart (C).

Shapes 1, 1' and 2 are one statement at different levels: the obstruction lives in odd degree.

**Shape 3 · an involution on worlds that fixes all accessible data and flips the wanted quantity** `[推过]`

Sieve parity (D03: twist by Liouville), Linial–Nisan (A11: two set families equal on all k-wise intersections, existence by LP duality, `[read text]` l.86–98, l.195), root numbers (D12: rank visible mod 2), Descartes (B05: slack in steps of 2), parity-P against #P (A08), the mod 2 index anomaly (C09), global phase in phase retrieval and scale in one-bit sensing (G01, G08), racemates under optical rotation (F12), balancing selection under rate ratios (F06). The involution is global: it is an H^0-type ambiguity, where shape 1 is H^1.

**Shape 4 · a complexity-class collapse** `[推过]`

#P into P (A01), NP into BPP (C03), PH collapse (A15), circuit collapses for deterministic isolation (A06), PSPACE-completeness of recognising the sign-free class (C06). These appear exactly where shape 1 is present with no planarity or bipartiteness: the collapse is the unrestricted form of the cycle obstruction.

**Shape 5 · a zero of the generating function on the negative real axis** `[推过]`

Mayer radius (E04), cluster expansions (E06), local lemma and Shearer's region (E07). The unsigned majorant is the signed series evaluated at a negated argument, so the signed series converges exactly as far as the unsigned one stays finite. Taken up in (c).

**Shape 6 · dimension or locality threshold**

Whitney trick needs dimension ≥ 5 (B14); Jordan–Wigner is free of gauge fields only in dimension 1 (C08); Kasteleyn needs the plane (A03). Each is shape 1 or 1' vanishing for lack of room for cycles or presence of room to undo them.

## (c) Critical depth of truncated alternating expansions

| Expansion | Parameter | Depth or radius at which control starts | What sets it | Row |
|---|---|---|---|---|
| Derangements | mean multiplicity λ = 1 | every depth k; error 1/(k+1)! | Poisson tail | E12 |
| Bonferroni, raw | mean multiplicity λ | k > e·λ (terms λ^k/k! start to fall) | Stirling | A09 |
| Brun's pure sieve | λ = Σ_{p<z} κ/p ≈ κ log log z | k ≈ c·κ·log log z with c > e; hence z = x^{1/(c log log x)} | same | D02 |
| Chen–Stein, Janson | λ fixed, dependency degree d | error b_1 + b_2 ≈ λ·d·p | local dependence | E10 |
| Local lemma | degree d, event probability p | e·p·(d+1) ≤ 1; exact: p ≤ (d−1)^{d−1}/d^d → 1/(e·d) | first negative zero of the independence polynomial | E07 |
| Kotecký–Preiss | activity w, incompatibility degree | Σ_{γ'≁γ} \|w(γ')\| e^{a(γ')} ≤ a(γ) | tree count | E06 |
| Mayer | C(β) = ∫\|f\| | \|z\| ≤ 1/(e·C(β)) | Penrose trees; zero at negative activity | E04 |
| Cumulant truncation | order | 2 or ∞, nothing between | Marcinkiewicz | E02 |
| Linial–Nisan, optimal weights | n sets | k ≈ √n; below it factor n/k², above it 1+O(e^{−2k/√n}) | root spacing 1/k² of T_k against grid 1/n `[read text]` l.296–303 | A11 |
| Rosser–Iwaniec / Selberg sieve, optimal weights | s = log D / log z, dimension κ | lower bound positive for s > β_κ; β_1 = 2; error in the fundamental lemma e^{−s log s} | delay-differential equation; at κ = 1 the extremal sets are the parity sets | D02, D03 |

Common form `[推过]`: **e × (number of neighbours) × (weight per neighbour) ≤ 1**. Raw Bonferroni, Brun, the local lemma, Kotecký–Preiss and Mayer are this inequality with λ, κ log log z, p(d+1), Σ|w| and C(β)|z| in the role of neighbours × weight. The constant e is the growth rate n^{n−1}/n! of labelled trees; the Penrose identity makes that literal for Mayer and Fernández–Procacci. Depth and radius are the same statement: with ratio ρ = e·λ the truncation at depth k errs by ρ^k, so accuracy ε needs k = log(1/ε)/log(1/ρ), which diverges as ρ → 1.

Second form `[推过]`: with weights optimised instead of raw, the depth drops. Without independence (Linial–Nisan) it drops from n to √n, the Chebyshev square root, the same one as the approximate degree of OR. With near-independence (sieve) it drops from κ·log log z factors to a bounded s. Selberg and Rosser–Iwaniec weights are approximate inclusion–exclusion in the Linial–Nisan sense on a family that is almost independent.

Third form `[推过]`: at the critical depth the witness of failure is a pair of worlds equal on all data below that depth. Linial–Nisan Theorem 1 is stated as two families A_i, B_i with equal k-wise intersections and unions differing by the stated factor, and it is obtained as the value of a linear program (l.195). Selberg's parity examples are the same kind of pair for the linear sieve at s = 2. Shearer's extremal measure is the same kind of object for the local lemma. In all three the pair is the dual solution of an LP whose primal is the choice of weights.

The depths do not share one formula. They share one mechanism in two regimes: tree counting (e·d·w ≤ 1) for raw truncation, extremal polynomials (Chebyshev, or the sieve's delay-differential functions) for optimal weights.

## (d) Loose resemblances

1. `[灵感]` Friedlander–Iwaniec as heterodyne. Signal processing cures a global-sign loss (shape 3) with a reference signal. Number theory has no H row. A Type II estimate correlates the sequence with a second structured sequence, which is what mixing with a local oscillator does. D06, D07 and G03, G04 may be one bridge.
2. `[灵感]` H^0 against H^1. The parity problem is a global character invisible to the data; frustration is a cycle class. Fields with an H^1 obstruction have orientation bridges with a 2^{2g} or NP cost. Fields with an H^0 obstruction have reference-signal bridges with a cost of one extra measurement. Binary Goldbach sits on the H^0 side by D03 and on the "gross exceeds the main term" side by D16.
3. `[灵感]` The quadratic-form count (B07) and Hermite's trace form (B05) return rank and signature of one object. A sieve analogue would be a single form over the sifted set whose rank is the P_1 ∪ P_2 count (D05) and whose signature is the P_1 − P_2 imbalance.
4. `[灵感]` Black-hole index (C02): a symmetry of the *counted objects* forces every one of them to the same sign, so net = gross with no computation. The 2025 claim that the unsigned trace is itself protected is the same situation as D05, where the unsigned Selberg sum is the elementary one.
5. `[灵感]` Compression in finance (F11) removes cycles while keeping every net position. It is Whitney's trick (B14) on an exposure graph, and the residue pairing of phase unwrapping (G11).
6. `[灵感]` Voltage clamp at a reversal potential (F10), neutral sites in the McDonald–Kreitman test (F06) and chiral columns (F12) all choose a measurement in which one sign contributes zero. The sieve's switching trick (D08) changes which variable is sifted and does not zero a sign.
7. `[灵感]` Theta inversion (E09) turns an alternating series into a positive one by duality. The explicit formula (D13) is a duality of the same family; its positive side is the Weil functional.
8. `[灵感]` The intrinsic sign problem (C06) says some phases of matter admit no sign-free description in any local basis. A sequence-level analogue: sets for which no sieve-admissible reweighting breaks parity, against sets (D06, D07, D17) where structure does it.
9. `[灵感]` Furuta's inequality b_2 ≥ (10/8)|σ| + 2 (B12) bounds gross below by a constant above 1 times |net|. No row in number theory has a bound of this type.

