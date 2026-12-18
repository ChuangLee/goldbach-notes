# R49 · Existence-principle ledger across fields

2026-12-17. Literature and reasoning only; no numerics. Sources in `existence.jsonl` (ids `R49-*`).

Tags: **[read text]** = I extracted the paper's text this session and the claim is at the cited line/theorem; **[abstract]** = arXiv abstract page or search-result snippet only; **[memory]** = not fetched this session.

Columns
- **Principle**: PHP (pigeonhole, injective), WPHP (weak pigeonhole / abundance / approximate counting), PAR (undirected parity, handshake, involution, mod-2 count), DPAR (directed/signed parity, index, degree), POT (potential / well-founded descent / local optimum), FIX (topological fixed point = DPAR + compactness), CPT (compactness / weak König), AVG (averaging / first moment / interlacing), CNT+ (counting with positivity: main term minus error), EXPL (explicit construction or identity), SYM (symmetry/representation forcing).
- **Eff**: P = deterministic poly time; RP = randomized poly; cond = under a hypothesis; C-c = complete for class C; open.
- **Cnt**: `count` = the proof yields a number, asymptotic or lower bound for the number of witnesses; `mod m` = count modulo m only; `signed` = signed count; `one` = shows one witness only.
- **Par**: Y if a parity or involution argument is in the proof.

## Table

### 1. Total search problems (TFNP)

| # | Statement | Principle | Eff | Cnt | Par | Year · source | Tag |
|---|---|---|---|---|---|---|---|
| 1 | PPP: circuit [2^n]→[2^n−1] has a collision (Pigeon) | PHP | PPP-c | one | N | Papadimitriou 1994; definition as in R49-thapen l.355–358 | [read text] |
| 2 | PPADS: f: pigeons→holes with g back; some x has g(f(x))≠x (Left pigeon) | PHP with one-sided inverse = DPAR sink | PPADS-c | one | N | R49-thapen l.360–363 | [read text] |
| 3 | PPAD: directed graph of in/out-degree ≤1 with a source has another endpoint | DPAR | PPAD-c | signed (sources−sinks=0) | Y (signed) | Papadimitriou 1994 | [memory] |
| 4 | PPA: graph of degree ≤2 with one leaf has another; arises from reducibility to ⊕P | PAR | PPA-c | mod 2 | Y | Papadimitriou 1994; R49-thapen l.18–19 | [read text] |
| 5 | PLS: a succinct DAG with a potential has a sink; arises from reducibility to P^NP; matches theory T^1_2 | POT | PLS-c | one | N | JPY 1988; R49-thapen l.19, l.68, l.162 | [read text] |
| 6 | CLS = PPAD ∩ PLS; gradient-descent KKT point is complete | POT ∧ DPAR on the same instance | CLS-c | one | N | Fearnley–Goldberg–Hollender–Savani 2021 | [memory] |
| 7 | PWPP: circuit [2^n]→[2^{n−1}] has a collision (Weak pigeon); home of collision-resistant hashing; Factoring randomized-reduces to PWPP ∩ PPA | WPHP | PWPP-c | count (≥ half the domain collides) | N | Jeřábek 2016, R49-jerabek-factoring | [abstract] |
| 8 | PPA_p: bipartite/mod-p counting; Chevalley–Warning zero finding lies here | count mod p | PPA_p | mod p | Y (mod p) | Göös–Kamath–Sotiraki–Zampetakis 2020 | [memory] |
| 9 | LOSSY: C:{0,1}^n→{0,1}^{n−1}, D back; some x with D(C(x))≠x (Lossy-Code = retraction WPHP). Complete for APC_1: every TFNP problem APC_1 proves total reduces to it | WPHP (retraction form) | RP; det. open | count (≥ half fail) | N | Jeřábek 2007; R49-tfzpp l.106–111, l.142–143 | [read text] |
| 10 | TFZPP = TFNP ∩ APEPP (Thm 1.3): total problems with randomized poly algorithms; black-box separated from every uniform TFNP class if NP ⊄ quasi-P | abundance (range avoidance) | RP by definition | count | N | Fleming–Grosser–Jain–Li–Ren–Shirley–Yuan 2025, R49-tfzpp l.18–27, Thm 1.3 | [read text] |
| 11 | Bertrand–Chebyshev search: given N output a prime in [N,2N]. In TFZPP; only known upper bound is Lossy-Code^Factoring; not known in PLS or PPA; best deterministic time ≈ N^{1/2}; "unclear how to define … in the black-box model" | CNT+ (PNT density) — no syntactic principle | RP; det. open | count Θ(N/log N) | N | R49-tfzpp l.153–165, fn.3 l.318–320 | [read text] |
| 12 | Weak-Bertrand (prime between 2^n and 2^{32n}): under GRH in LOSSY^PPA, LOSSY^PPP, PPADS^PPA, PPADS^PPP, PPP^PPP (Thm 6.4); in PPA if in PPA^Factor (Thm 6.5) | WPHP relative to a PAR oracle | cond | count | Y (via PPA factoring) | Ghentiyala–Li 2025 v3 2026, R49-gl l.264–273 | [read text] |
| 13 | Self-lowness: PPA^PPA=PPA, PLS^PLS=PLS, LOSSY^LOSSY=LOSSY; open for PPAD, PPADS, CLS, UEOPL | closure of a principle under its own oracle | — | — | — | R49-gl l.37, Thm 5.2, 5.8, l.390 | [read text] |
| 14 | Ward–Szabó: an N-colouring of K_{N²} with ≥2 colours has a bichromatic triangle; PPP-complete | PHP | PPP-c | one | N | Ishizuka 2025, R49-ishizuka abstract + Thm 3 | [read text] |
| 15 | Ramsey (find mono clique/independent set of size n/2 in a graph on 2^n vertices): not black-box reducible to Pigeon; t-PPP hierarchy (generalized pigeonhole) is strict | iterated PHP / approximate counting | open | one | N | Jain–Li–Robere–Xun 2024, R49-jlrx | [abstract] |
| 16 | PLC (long choice) captures iterated pigeonhole; relation to PPP^PPP open; APPROX proposed as home for Ramsey; Weak pigeon reduces (non-uniformly) to Ramsey | iterated PHP | open | one | N | PPY 2023; R49-gl l.392–396; R49-thapen l.176–231 | [read text] |
| 17 | Nephew: f,g on V; find v with f(f(g(v)))≠f(v) or f(g(v))=v. In PWPP ∩ TFZPP, conjectured not reducible to Lossy-Code; derived from a minimal axiom of infinity | finiteness (no model of an infinity axiom) via max level | RP | count | N | R49-tfzpp l.29–31, l.325–337 | [read text] |
| 18 | Factoring: every composite has a nontrivial factor; randomized reductions to PPA and PWPP; uses a witnessing theorem applied to quadratic reciprocity; unconditional membership open | well-ordering for totality; PAR for the search | open | one | Y | Buresh-Oppenheim 2006; Jeřábek 2016, R49-jerabek-factoring | [abstract] |
| 19 | Refuter(MAJ ∉ AC^0[2]): given a small circuit output an input where it errs. In TFZPP; "not aware of any non-trivial TFNP upper bound" | CNT+ (average-case hardness) | RP | count | N | R49-tfzpp l.169–178 | [read text] |
| 20 | Random-oracle world: PPAD average-case hard; UEOPL separated from EOPL; PWPP and PPA do not reduce to PLS under public-coin reductions | separation | — | — | — | Fleming–Göös–Guan–Korten–Mitropolsky–Pitassi–Riazanov–Sokolov–Yang–Yuan, Nov 2026, R49-rom | [abstract] |
| 21 | Deterministic and randomized black-box reductions coincide out of PPP, PPAD, PPA, t-PPP complete problems; known separations lift to randomized | separation | — | — | — | Kiselev, Jun 2026, R49-kiselev | [abstract] |
| 22 | Black-box picture of the five classical classes is complete: every containment not following from the definitions fails relative to an oracle | separation | — | — | — | Beame et al. 1998; Göös–Hollender–Jain–Maystre–Pires–Robere–Tao 2022, R49-ghj | [memory] |

### 2. Bounded arithmetic and proof complexity

| # | Statement | Principle | Eff | Cnt | Par | Year · source | Tag |
|---|---|---|---|---|---|---|---|
| 23 | Unboundedness of primes is provable in IΔ0 + WPHP(Δ0), hence in IΔ0+Ω1; open in IΔ0 and even in IΔ0(π) | WPHP | — | one | N | Paris–Wilkie–Woods 1988; R49-jerabek-flt l.32; R49-nguyen l.23–31 | [read text] |
| 24 | Sylvester's theorem (some y+1..y+x has a prime factor >x) in IΔ0 + PHP(Δ0); this proof gives no Ω(n/ln n) count | PHP | — | one | N | Woods 1981; R49-nguyen l.1086–1093 | [read text] |
| 25 | Bertrand's postulate and π(2n)−π(n)=Θ(n/ln n) in IΔ0(π, lbc) (IΔ0 plus the prime-counting function and log of the central binomial coefficient) | CNT+ with counting function as primitive | — | count | N | Nguyen 2008, R49-nguyen abstract, l.51–60 | [read text] |
| 26 | Prime number theorem in IΔ0+exp (Selberg's proof); in IΔ0(count) ≈ number part of VTC^0 | CNT+ | — | count | N | Cornaros–Dimitracopoulos 1994; R49-avigad l.597–599; R49-nguyen l.66–70 | [read text] |
| 27 | Lagrange four squares in IΔ0 + WPHP(Δ0) | WPHP | — | one | N | Berarducci–Intrigila 1991; R49-jerabek-flt l.33 | [read text] |
| 28 | Fermat's little theorem in S^2_2 + iWPHP(PV) + PHP(PV) (Thm 4.2); S^1_2 does not prove it if RSA is secure; provability in S_2 open (Q 4.3) | PHP (exact) + WPHP | — | one | N | Jeřábek 2010, R49-jerabek-flt l.51–62, l.635, l.659; Krajíček–Pudlák 1998 | [read text] |
| 29 | Euler's criterion in the same theory (Thm 4.7); over S^1_2 equivalent to FLT plus existence of a quadratic nonresidue (Thm 4.6) | PHP + 2-to-1 squaring map | — | one | Y | R49-jerabek-flt l.745–764 | [read text] |
| 30 | Quadratic reciprocity with supplementary laws in T^0_2 + Count_2(PV) and IΔ0 + Count_2(Δ0) | PAR (mod-2 counting principle) | Jacobi symbol in P | mod 2 | Y | R49-jerabek-flt l.15–17, l.83–96, §5 | [read text] |
| 31 | Structure theorem for finite abelian groups in S^2_2 + iWPHP(Σ^b_1) | WPHP | — | one | N | R49-jerabek-flt l.11–13 | [read text] |
| 32 | Cyclicity of GF(p)^* (existence of a primitive root): open in S_2 + PHP(PV) (Q 4.8); the classical proof matches roots against degree | CNT+ (root count ≤ degree) | open det.; RP given factorization of p−1 | count φ(p−1) | N | R49-jerabek-flt l.776–777, l.811–813 | [read text] |
| 33 | AKS correctness in T_2^count = VTC^0_2; via S^1_2 + iWPHP + RUB + GFLT; lcm(1..2n) ≥ 2^n in S^1_2 | WPHP + exact counting (TC^0) | P | — | N | Jalali–Ježil 2025 (v2 Jan 2026), R49-jj abstract, l.2444 | [read text] |
| 34 | WPHP is provable in bounded arithmetic "and useful"; full PHP is not provable; finite Ramsey is provable; arguments needing only approximate counting go through | WPHP vs PHP | — | — | N | PWW 1988, Pudlák 1990, Ajtai 1994; R49-thapen l.189–195 | [read text] |
| 35 | Tight Resolution lower bounds ⇔ WPHP over constant-depth Frege with polynomial overhead, one invocation | WPHP | — | — | N | Arteche, 14 Dec 2026, R49-arteche | [abstract] |
| 36 | TFNP classes from PSPACE / PH correspond to Frege / constant-depth Frege; PPA from ⊕P | proof system ↔ principle | — | — | — | Thapen 2025, R49-thapen abstract | [read text] |
| 37 | Dirichlet's theorem on primes in progressions in PRA (via RCA_0 and Π_2-conservativity); expected in EFA | CNT+ | — | count | N | Cegielski 1992; R49-avigad l.553–559 | [read text] |
| 38 | Friedman's conjecture: every theorem of finitary number theory in the literature is provable in EFA | — | — | — | — | R49-avigad l.84–91 | [read text] |

### 3. Reverse mathematics

| # | Statement | Principle (axiom) | Eff | Cnt | Par | Year · source | Tag |
|---|---|---|---|---|---|---|---|
| 39 | Weak König's lemma ⇔ Heine–Borel ⇔ Brouwer fixed point ⇔ Peano existence for ODE (over RCA_0) | CPT (WKL_0) | not computable in general | one | N | Simpson 1984; Shioji–Tanaka 1990; R49-sosoa | [memory] |
| 40 | Bolzano–Weierstrass ⇔ König's lemma ⇔ RT^3_2 ⇔ ACA_0 | arithmetical comprehension | computes 0′ | one | N | Friedman 1975; Simpson, R49-sosoa | [memory] |
| 41 | Intermediate value theorem in RCA_0 | EXPL (bisection, non-uniform) | P per instance | one | Y (sign change) | R49-sosoa | [memory] |
| 42 | RT^2_2: strictly below ACA_0 (Seetapun), does not imply WKL_0 (Liu 2012), Π^0_3-conservative over IΣ^0_1 (Patey–Yokoyama) | iterated PHP with cohesiveness | no computable solution in general | one | N | R49-py | [abstract] |
| 43 | BRT^2_2 (colour-1 homogeneous sets bounded) is computably true | bounded PHP | computable | one | N | Le Houérou–Patey, Sep 2025, R49-lhp | [abstract] |
| 44 | Hindman's theorem: between ACA_0 and ACA_0^+; exact strength open. HT for sums of ≤2 terms, 2 colours not provable in RCA_0 | idempotent ultrafilter (compact semigroup fixed point) / iterated arithmetical comprehension | open | one | N | Blass–Hirst–Simpson 1987; R49-hindman-djsw | [abstract] |
| 45 | Adjacent Hindman's theorem follows from RT^2_2 and implies BΣ_3; Z-Ramsey for pairs has the strength of RT^2_2 | iterated PHP | — | one | N | Carlucci 2016; Aceves-Martínez Dec 2024, R49-adjht | [abstract] |
| 46 | Paris–Harrington: true, unprovable in PA | CPT applied to infinite Ramsey | computable, not provably total in PA | one | N | Paris–Harrington 1977; mentioned R49-avigad l.681 | [memory] |
| 47 | Kruskal's tree theorem not provable in ATR_0; Cantor–Bendixson ⇔ Π^1_1-CA_0 | minimal bad sequence | — | one | N | Friedman; R49-sosoa | [memory] |
| 48 | Infinite pigeonhole RT^1_{<∞} ⇔ BΣ^0_2 over RCA_0 | PHP as induction strength | computable non-uniformly | one | N | Hirst 1987 | [memory] |

### 4. Number theory

| # | Statement | Principle | Eff | Cnt | Par | Year · source | Tag |
|---|---|---|---|---|---|---|---|
| 49 | Euclid: a prime > n exists | EXPL (least divisor of n!+1) + well-ordering | witness of size n!; det. poly open (row 11) | one | N | Euclid | [memory] |
| 50 | Bertrand–Chebyshev: a prime in (n,2n] | CNT+ on prime factorization of C(2n,n) | RP | count | N | Chebyshev 1852; Erdős 1932 | [memory] |
| 51 | Dirichlet: primes ≡ a mod q | CNT+ (L(1,χ)≠0; positivity of Dedekind-zeta coefficients) | RP | count (density 1/φ(q)) | N | Dirichlet 1837; R49-avigad l.493–512 | [read text] |
| 52 | Linnik: least prime ≡ a mod q is ≪ q^L, L=5; sieve proof with L=75,744,000; ≪ q^{2+ε} under generalized Lindelöf | CNT+ (log-free zero density + zero repulsion) | P in q^L | count | N | Xylouris 2011; Friedlander–Iwaniec; Bruna Mar 2026, R49-bruna | [abstract] |
| 53 | Vinogradov / Helfgott: every odd n≥7 is a sum of three primes | CNT+ (circle method; bilinear minor-arc bound) | RP | count | N | Vinogradov 1937; Helfgott 2013 | [memory] |
| 54 | Chen: every large even N = p + P_2 | CNT+ (weighted sieve lower bound minus switched upper bound) | RP | count (lower bound) | Y (parity barrier fixes the "2") | Chen 1973 | [memory] |
| 55 | Lagrange four squares | three independent proofs: PHP (two residue sets of size (p+1)/2) + descent; Minkowski convex body; exact count r_4(n)=8σ*(n) | RP (Rabin–Shallit) | count (Jacobi) or one (descent) | N | 1770; Jacobi 1834; Rabin–Shallit 1986 | [memory] |
| 56 | Fermat two squares for p≡1 mod 4 | four independent proofs: PAR (Zagier involution with one fixed point), PHP (Thue), CNT+ (r_2=4(d_1−d_3)), EXPL (Cornacchia) | P (Schoof) | mod 2 / count / one | Y | Zagier 1990; Schoof 1985 | [memory] |
| 57 | Waring: g(k) finite | EXPL (Hilbert's polynomial identities) for existence; CNT+ (circle method) for G(k) | P (greedy) for g(k); RP at G(k) scale | one (Hilbert) / count (H–L) | N | Hilbert 1909; Hardy–Littlewood 1920s | [memory] |
| 58 | Primes in [x, x+x^θ]: θ=0.525 (lower bound); asymptotic for θ>17/30 from zero density N(σ,T) ≤ T^{30(1−σ)/13+o(1)} | CNT+ | RP | count | N | Baker–Harman–Pintz 2001; Guth–Maynard 2024, Annals 2026, R49-gm | [abstract] |
| 59 | A quadratic non-residue mod p exists; least one ≪ p^{1/(4√e)+ε}; < (log p)^2 under GRH; search is in PPA | existence: PAR (x↦x² is 2-to-1 via x↦−x); small bound: CNT+ (Burgess) | cond P; RP; det. open | count ((p−1)/2) | Y | Burgess 1957; Ankeny 1952; R49-jerabek-factoring; R49-lqnr | [abstract] |
| 60 | Every even number is a sum of two practical numbers | EXPL (multiplicative structure theorem makes practical numbers closed under controlled products; covering construction) | P | one | N | Melfi 1996, R49-melfi | [abstract] |
| 61 | Polynomial Goldbach, PID with infinitely many maximal ideals (Z[x], F[x] for any field): every polynomial of degree ≥1 is a sum of two irreducibles | EXPL (Eisenstein criterion + CRT pick coefficients) | P | one | N | Hayes 1965; Pollack 2011, R49-pollack | [abstract] |
| 62 | F_q[t] Goldbach with degree constraint (monic of degree n = irreducible of degree n + irreducible of degree n−1) for q odd, q > bound(n) | CNT+ (simultaneous primality via Galois/Chebotarev count as q→∞) | RP | count | N | Bender 2008, R49-bender; Bender–Pollack 2009 | [abstract] |
| 63 | F_q[t] three irreducibles for every odd-type monic of degree ≥2 (except t²+a in char 2) | CNT+ (circle method with RH for curves) | RP | count | N | Effinger–Hayes 1991, R49-pollack snippet | [abstract] |
| 64 | Twin irreducibles in F_q[t] with q fixed above a bound depending on p: infinitely many, with asymptotic | CNT+ after Möbius cancellation in short intervals (parity broken by geometry) | RP | count | Y (parity barrier addressed) | Sawin–Shusterman 2022 | [memory] |
| 65 | Minkowski: a symmetric convex body of volume >2^n det L has a nonzero lattice point; constrained-SIS / Blichfeldt | PHP | PPP (Blichfeldt, cSIS PPP-c) | one | Y (symmetry x↦−x) | Minkowski 1889; Sotiraki–Zampetakis–Zirdelis 2018 | [memory] |
| 66 | Dirichlet approximation: |α−a/q|<1/(qQ), q≤Q | PHP; also EXPL (continued fractions) | P | one | N | Dirichlet 1842 | [memory] |
| 67 | Chevalley–Warning: a system of low total degree over F_p with one zero has another | count mod p | PPA_p | mod p | Y (mod p) | Chevalley 1935; row 8 | [memory] |
| 68 | Binary Goldbach over Z: every even N≥4 is p+p′ | none known; exceptional set ≪ X^{0.72}; ternary and p+P_2 versions by CNT+ | RP if true (heuristic count N/log² N) | — | parity barrier blocks sieve-only CNT+ | Goldbach 1742; Pintz | [memory] |

### 5. Fixed points and equilibria

| # | Statement | Principle | Eff | Cnt | Par | Year · source | Tag |
|---|---|---|---|---|---|---|---|
| 69 | Sperner: a properly labelled triangulation has a rainbow simplex | DPAR (door-in door-out path) | PPAD-c | mod 2 (odd number) | Y | Sperner 1928; Papadimitriou 1994; R49-abb | [abstract] |
| 70 | Brouwer fixed point | FIX = Sperner + CPT | PPAD-c (approx.) | signed (degree) | Y | Brouwer 1911; row 39 | [abstract] |
| 71 | Kakutani fixed point | FIX | PPAD-c | one | Y | Kakutani 1941 | [memory] |
| 72 | Nash equilibrium of a finite game | FIX; for bimatrix: Lemke–Howson path, number of equilibria odd in nondegenerate games | PPAD-c | mod 2 | Y | Nash 1950; Wilson 1971; DGP/CDT 2006–09 | [memory] |
| 73 | Arrow–Debreu market equilibrium | FIX | PPAD-c in general; P for convex-program cases | one | Y | Arrow–Debreu 1954 | [memory] |
| 74 | Borsuk–Ulam / Tucker (2-D already) | PAR (antipodal symmetry, undirected path) | PPA-c | mod 2 | Y | Aisenberg–Bonet–Buss 2015/2020, R49-abb | [abstract] |
| 75 | Ham sandwich (discrete) | PAR via Borsuk–Ulam | PPA-c | mod 2 | Y | Filos-Ratsikas–Goldberg 2019, R49-frg | [abstract] |
| 76 | Necklace splitting, 2 thieves; consensus halving | PAR | PPA-c | mod 2 | Y | Filos-Ratsikas–Goldberg 2018/19, R49-frg | [abstract] |
| 77 | Necklace splitting, p thieves | count mod p (Z_p-Borsuk–Ulam) | in PPA_p | mod p | Y (mod p) | Alon 1987; FR–Hollender–Sotiraki–Zampetakis 2021 | [memory] |
| 78 | Connected envy-free cake division: ε-EF for 4 monotone agents efficient; non-monotone 4 agents PPAD-complete; in PPAD for all n; 3 agents discussed via Jordan-curve crossing | DPAR (Sperner on the cut simplex) | P for n≤4 monotone; PPAD-c otherwise | one | Y | Stromquist 1980; Su 1999; Hollender–Rubinstein 2023 (rev. 2025), R49-hr; R49-cakecurve Jun 2026 | [abstract] |
| 79 | Hairy ball: a tangent field on S² has a zero | DPAR (Poincaré–Hopf, index sum = 2) | PPAD-c | signed | Y | Goldberg–Hollender 2019 | [memory] |
| 80 | Schrijver graph chromatic number (find a monochromatic edge in a colouring with too few colours) | PAR via Borsuk–Ulam | PPA-c | mod 2 | Y | Lovász 1978; Haviv 2022 | [memory] |
| 81 | Tarski fixed point of a monotone map on a lattice; stable matching (Gale–Shapley) | POT (order/monotone iteration) | Tarski in PLS ∩ PPAD; stable matching P | one | N | Tarski 1955; Gale–Shapley 1962; Etessami et al. 2020 | [memory] |

### 6. Physics and chemistry

| # | Statement | Principle | Eff | Cnt | Par | Year · source | Tag |
|---|---|---|---|---|---|---|---|
| 82 | Lieb–Schultz–Mattis: a translation- and spin-rotation-invariant chain with half-odd-integer spin per cell has no unique gapped ground state; anomaly index in H³ with twisted U(1) coefficients forces long-range entanglement | SYM + PAR (2S per cell odd; mixed anomaly) | finding the low state: QMA-type hard in general | one (a second low state) | Y | LSM 1961; Liu–Yi–Zou Oct 2025, R49-lyz; Zou–Cheng review Apr 2026, R49-lsmrev | [abstract] |
| 83 | Kramers: with T²=−1 every level is evenly degenerate | PAR (antiunitary involution without fixed points) | — | mod 2 | Y | Kramers 1930 | [memory] |
| 84 | Index theorem: n_+ − n_− = topological integral, so ≥|index| zero modes | DPAR (signed count invariant under deformation) | — | signed | Y | Atiyah–Singer 1963 | [memory] |
| 85 | Nielsen–Ninomiya: a local, translation-invariant, chirally symmetric lattice fermion has equal numbers of left and right movers; generalized no-go for symmetric-mass-generation Hamiltonians: spectrum must be vectorlike | DPAR (Poincaré–Hopf on the Brillouin torus) | — | signed (sum = 0) | Y | Nielsen–Ninomiya 1981; Golterman–Shamir 2025/26, R49-gs | [abstract] |
| 86 | 't Hooft anomaly matching: the IR must carry the UV anomaly, so gapless modes, symmetry breaking or topological order exist; LSM is the lattice instance | SYM (cohomological obstruction) | — | one | Y | 't Hooft 1980; Cho–Hsieh–Ryu 2017, R49-chr | [abstract] |
| 87 | Ground state of a finite or confining Hamiltonian exists; atoms bind (Zhislin); positive unique ground state (Perron–Frobenius) | CPT (variational minimum) + positivity | local-Hamiltonian ground energy QMA-c | one | N | Zhislin 1960; Kitaev 1999 | [memory] |
| 88 | Leray: global weak solutions of 3-D Navier–Stokes exist; smoothness open; 2026 AI blow-up claims circulate without settled verification | CPT (Galerkin + weak limits) | — | one, uniqueness not given | N | Leray 1934; R49-nsstatus | [abstract] |
| 89 | Pure Yang–Mills existence: a Lean-verified construction reported in 2026; mass gap unclaimed | EXPL/CPT (construction) | — | one | N | nLab status file 30 Nov 2026, R49-ymstatus | [abstract] |
| 90 | Hohenberg–Kohn / Levy–Lieb: a universal density functional exists | EXPL as constrained minimization; non-constructive in practice | evaluating it QMA-hard | one | N | 1964; Levy 1979; Lieb 1983 | [memory] |
| 91 | Longuet-Higgins: if the electronic wavefunction changes sign around a loop in nuclear configuration space, a degeneracy (conical intersection) lies inside | PAR (sign around boundary ⇒ interior point; Sperner-shaped) | P by loop bisection | mod 2 | Y | Longuet-Higgins 1975 | [memory] |
| 92 | Jahn–Teller: a nonlinear molecule in an orbitally degenerate state has a symmetry-lowering distortion | SYM (case check over point groups) | P | one | N | Jahn–Teller 1937 | [memory] |
| 93 | Goldstone: a broken continuous symmetry gives a gapless mode | SYM (conserved current) | — | count (one per broken generator) | N | Goldstone 1961 | [memory] |

### 7. Combinatorics: existence before construction

| # | Statement | Principle | What made it constructive | Eff now | Cnt | Par | Year · source | Tag |
|---|---|---|---|---|---|---|---|---|
| 94 | Diagonal Ramsey graphs: N-vertex graphs with no clique/independent set of size 2 log N | AVG/WPHP (first moment over random graphs) | two-source extractors: explicit with K = (log N)^{O(1)}; 2 log N itself open | P at polylog; open at O(log N) | count (almost all) | N | Erdős 1947; Chattopadhyay–Zuckerman 2016; Li 2023, R49-li | [abstract] |
| 95 | Off-diagonal Ramsey lower bounds | AVG (random + alteration / nibble) | algebraic/geometric families: explicit R(3,t)=Ω(t^{3/2}); r(5,t)=Ω(t^{7/4}); R(33,t) ≥ t^{2−o(1)}; all below the probabilistic bounds | P, weaker bound | count | N | Kocbek Jul 2025, R49-kocbek; Kandasamy–Zhou–Segal Oct 2026, R49-kzs; R49-alg33 Aug 2026 | [abstract] |
| 96 | Bounded-degree expanders | AVG (Pinsker: random graphs) | representation theory (Margulis), number theory (LPS, Deligne), then purely combinatorial zig-zag | P | count | N | 1973; 1988; 2000 | [memory] |
| 97 | Bipartite Ramanujan graphs of every degree | AVG on roots (interlacing family: some member has largest root ≤ that of the expected polynomial) | the expected polynomial is computable; follow the interlacing tree | P (Cohen 2016) | one | N | Marcus–Spielman–Srivastava 2013 | [memory] |
| 98 | Kadison–Singer / Weaver partition | AVG on roots (interlacing + barrier) | — | open | one | N | MSS 2013 | [memory] |
| 99 | Lovász local lemma | weighted counting (probability of avoiding all bad events >0, exponentially small) | resampling + entropy compression: a long run would compress random bits (a Lossy-Code-shaped argument) | P / RP | one (exp. small density) | N | Erdős–Lovász 1975; Beck 1991; Moser–Tardos 2010, R49-mt | [abstract] |
| 100 | Spencer: discrepancy ≤ 6√n for n sets on n points | PHP on partial colourings (entropy method) | SDP-guided random walk; later Gaussian walk in the polytope | P | one (exp. small density under naive sampling) | N | Spencer 1985; Bansal 2010, R49-bansal; Lovett–Meka 2012 | [abstract] |
| 101 | Functions of near-maximum circuit complexity; rigid matrices; all objects from the union bound | WPHP as range avoidance (APEPP); hard truth table is APEPP-complete | single-valued FS_2P / FP^NP-with-advice algorithms for Avoid; full FP^NP would give E^NP lower bounds | not in P; pseudodeterministic with NP oracle | count (almost all) | N | Shannon 1949; Korten 2021, R49-korten; Chen–Hirahara–Ren and Li 2023–24, R49-chr24 | [abstract] |
| 102 | Deterministic-looking primes: an infinitely-often pseudodeterministic poly-time algorithm outputs a canonical n-bit prime; holds for every dense poly-time property | CNT+ (density) + win-win over hardness vs randomness | — | i.o. pseudodeterministic RP | count | N | Chen–Lu–Oliveira–Ren–Santhanam 2023 (rev. Dec 2025), R49-clors | [abstract] |
| 103 | Codes meeting Gilbert–Varshamov | AVG (random linear codes) | concatenation (Justesen); expander-walk bias amplification (Ta-Shma) near GV for ε-balanced | P near GV in one regime | count | N | 1952/57; 1972; 2017 | [memory] |

Rows: 103. Per field: 22 / 16 / 10 / 20 / 13 / 12 / 10.

## (a) Principles recurring in at least three fields

1. **Undirected parity / involution (PAR)** — six fields. TFNP 4, 18; bounded arithmetic 29, 30; number theory 56, 59, 65; equilibria 74–77, 80; physics 82, 83, 91; reverse mathematics only as sign change (41). The same object each time: a fixed-point-free involution on a finite set, or a graph of degree ≤2, forcing the solution count to be even/odd. Quadratic reciprocity needs exactly Count_2 (30) and that same reciprocity is what places factoring and non-residue search in PPA (18, 59).
2. **Directed parity / signed count / index (DPAR, FIX)** — four fields. TFNP 2, 3; equilibria 69–73, 78, 79; physics 84, 85; reverse mathematics 39 (Brouwer at WKL_0). The proof gives a signed count that is invariant under deformation; the unsigned count is not controlled.
3. **Exact pigeonhole (PHP)** — five fields. TFNP 1, 14; bounded arithmetic 24, 28, 29; reverse mathematics 42, 43, 45, 48; number theory 55, 56, 65, 66; combinatorics 100.
4. **Weak pigeonhole / abundance / approximate counting (WPHP)** — four fields. TFNP 7, 9, 10, 12, 17; bounded arithmetic 23, 27, 31, 33, 34, 35; combinatorics 94, 99, 101; number theory enters only through bounded-arithmetic formalizations (23, 27). This is the one principle whose totality proof also yields a randomized algorithm (10).
5. **Compactness (CPT)** — three fields. Reverse mathematics 39, 40, 46; equilibria 70–73 (passage from Sperner to Brouwer); physics 87, 88. Never yields a finite search principle by itself; in every row it is paired with another principle that does the finite work.
6. **Potential / well-founded descent (POT)** — four fields. TFNP 5, 6; number theory 49 (least divisor), 55 (descent step); equilibria 81; physics 87 (variational minimum is POT in the continuum).
7. **Counting with positivity (CNT+)** — four fields. Number theory 50–54, 58, 62–64; bounded arithmetic 25, 26, 32, 37; TFNP 11, 19; combinatorics 102. Outside number theory and its formalizations it appears only as average-case hardness (19).
8. **Averaging over a family (AVG)** — combinatorics 94–98, 103; TFNP through APEPP (101); physics as variational upper bounds (87). The interlacing variant (97, 98) averages roots rather than indicator variables and gives one witness with no count.
9. **Symmetry forcing (SYM)** — physics 82, 86, 92, 93; equilibria 74 (antipodal action); number theory 65 (central symmetry). Always reduces to PAR or count mod p once the group is finite.
10. **Explicit identity/construction (EXPL)** — number theory 49, 57, 60, 61, 66; reverse mathematics 41; combinatorics 96. Rows 60 and 61 are Goldbach-shaped statements carried entirely by EXPL: the "primes" there are closed under an operation (controlled multiplication; Eisenstein shifts) that lets one summand be built to order.

## (b) Believed or proved total, with no known existence principle

| Statement | Status | What is missing |
|---|---|---|
| Bertrand–Chebyshev as a search problem (11) | proved total; in TFZPP | not known reducible to Lossy-Code, PLS or PPA; no black-box formulation exists (R49-tfzpp l.318–320) |
| Factoring (18) | proved total | only randomized reductions to PPA, PWPP |
| Refuter(MAJ ∉ AC^0[2]) (19) | proved total | no nontrivial TFNP upper bound |
| Fermat's little theorem inside S_2 (28); cyclicity of GF(p)^* inside S_2+PHP (32) | true; provability open | exact PHP on the group is the only route known; root-counting has no bounded-arithmetic form |
| Unboundedness of primes inside IΔ0 (23) | true; provability open | WPHP itself is not known in IΔ0 |
| Hindman's theorem (44) | proved; exact axiom open between ACA_0 and ACA_0^+ | no combinatorial principle known to be equivalent |
| Kadison–Singer partition search (98); Ramsey graphs at O(log N) (94) | proved to exist | AVG gives no search path; no class membership below TFNP/APEPP |
| Binary Goldbach (68); Legendre (prime in (n²,(n+1)²)); twin prime above x; prime n²+1 above x; Erdős–Straus; Collatz termination | conjectured total | no principle of any kind; heuristic counts only |
| Smooth global Navier–Stokes solutions (88) | open | CPT gives weak solutions without regularity |

Common features:
1. **The instance is a bare integer, not a succinct object.** Every syntactic TFNP class takes a circuit encoding an exponentially large structure and finds a substructure. Rows 11, 18, 68 have no circuit; the structure is the fixed arithmetic of ℤ. R49-gl l.16–20 states this as the reason standard classes do not capture factoring-dependent problems; R49-tfzpp fn.3 states it for Bertrand.
2. **Witnesses are dense, and density is the only handle.** Every item in the number-theory block is in TFZPP shape: a random candidate works with probability 1/polylog. No map on the candidate set (neighbour, involution, potential) is known under which solutions are the endpoints, fixed points or sinks.
3. **The defining predicate is multiplicative while the search domain is an additive interval.** The principles that succeed elsewhere act on structure native to the domain: order (POT), a group action (PAR, SYM), a continuous map (FIX). On an interval of integers the only native maps are translations and reflections, and primality is not equivariant under them.
4. **Where a proof exists, it runs through exact or approximate counting of a global quantity** (π(x), root counts, |G|), and the unprovability or open-ness in weak theories sits exactly at the point where that count must be made (23, 25, 28, 32).
5. **Relativization is unavailable.** Separations and placements in TFNP are black-box; these statements cannot be posed relative to an oracle, so the classification machinery has nothing to act on.

## (c) Statements for which counting with positivity is the only known route

No proof by pigeonhole, parity/involution, fixed point, potential or explicit construction is known for any of these:

- Dirichlet's theorem for general (a,q) (51, 37). Euclid-style EXPL proofs exist only for a² ≡ 1 mod q (Murty's theorem) [memory].
- Linnik's theorem (52), including the sieve proofs.
- Bertrand's postulate and primes in short intervals (50, 58, 25). Sylvester's theorem via PHP (24) gives a large prime *factor* in an interval, not a prime; the step from factor to prime is the counting step.
- Vinogradov three primes (53); Chen (54).
- Waring at the G(k) scale (57); Hilbert's EXPL proof covers only existence of some g(k).
- F_q[t] Goldbach with degree constraints (62), three irreducibles (63), twin irreducibles (64).
- Least quadratic non-residue being small (59): existence is PAR, smallness is CNT+ only.
- Existence of primitive roots mod p (32).
- Refuter problems for average-case lower bounds (19).
- Pseudodeterministic prime construction (102).

What distinguishes them from rows 55, 56, 60, 61, 65, 66, which have non-counting proofs:

1. **The witness set has no algebraic closure.** Sums of squares are norms (a multiplicative semigroup, a lattice); practical numbers and Eisenstein polynomials are closed under operations that build a witness for N from witnesses for smaller data. Primes in an interval or in a residue class are closed under nothing. EXPL, PHP and PAR all need an operation on candidates.
2. **The count is far above 1 and the proof cannot see less.** In each case the proved count is a positive proportion of the heuristic count. PAR proofs certify "odd", PHP proofs certify "≥1", FIX certifies "signed sum ≠ 0"; CNT+ certifies "≈ M with M→∞". There is no instance in the table where CNT+ is the sole route and the true count is bounded.
3. **The proof is a spectral decomposition with one positive term.** Main term = trivial character / major arcs / pole at s=1; error = everything else, bounded in absolute value. Existence is the statement that one eigencomponent dominates. This is why hypotheses about zeros enter (52, 58, 59, 12) and why these statements sit at IΔ0+exp or need counting functions as primitives (25, 26), never at Count_2.
4. **Two variables with only upper-bound sieves or one variable with parity ambiguity is where CNT+ stops** (54, 68): the positive term cannot be separated from a term of the same size with opposite sign. Rows 62 and 64 succeed in F_q[t] by gaining an extra large parameter (q) or geometric cancellation of Möbius; row 61 succeeds by leaving CNT+ for EXPL after dropping the degree constraint.
5. **In TFNP terms they are TFZPP problems not known to be in LOSSY** (10, 11): abundance is proved analytically, not by exhibiting a compressing map whose failure points are the witnesses. A LOSSY membership proof would be exactly a counting proof turned into a pair of circuits; for Bertrand the only such pair known needs a Factoring oracle (11).
