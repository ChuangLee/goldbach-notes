# R60 · Excluding exact cancellation at one specified point: cross-field ledger

2026-12-18 · [A] · literature and reasoning, no numerics. Sources with locators: `nonvanish.jsonl`.

Fields: NT number theory; AN analysis, PDE; PC probability, combinatorics; PH physics; CL computation, logic; GT geometry, topology; BE biology, chemistry, economics, engineering.

Methods: POS all terms made one sign (square, norm, positive kernel) · INT integer or algebraic integer with controlled conjugates · GAL a group acts, conjugates vanish together · UNC uncertainty / zero-counting budget · DOM one term dominates through an extra free variable · ANTI anti-concentration from unstructured coefficients · TOP topological invariant · MODEL counts objects, one exhibited · CONT deformation with no zero crossing · SYM-ZERO the quantity does vanish and a symmetry or structure explains it · PROP a proportion only · OPEN. First method listed is the primary one and is the one counted in (a).

Tags: [read text] page text fetched this round; [abstract] abstract or search digest of the abstract read this round; [memory] recalled, not opened this round. Column 'accidental zeros' records whether vanishing in that setting is always structural and whether that is a theorem.

Rows: 136.

## Table

| # | Field | Quantity @ specified point | Size vs trivial bound | Method | Structure the method needed | Accidental zeros | Year, source | Tag |
|---|---|---|---|---|---|---|---|---|
| 1 | NT | L(1,χ), χ real primitive mod q | typical ≍1; nonzero ⇒ ≥ c·q^{-1/2} (class number h≥1); GRH: ≫1/loglog q | POS+INT | ζ(s)L(s,χ)=ζ_K(s) has coefficients ≥0 (Landau); L(1,χ)=2πh/(w√q) with h a count ≥1 | no zero; theorem | Dirichlet 1837; Landau 1903 | [memory] |
| 2 | NT | L(1,χ), χ complex mod q | ≍1; nonzero ⇒ ≫1/log q | POS+GAL | Π_χ L(s,χ)=ζ_{Q(ζ_q)}(s) coefficients ≥0; a zero of one factor is shared by its conjugate, double zero beats the simple pole | no zero; theorem | Dirichlet 1837; de la Vallée Poussin 1896 | [memory] |
| 3 | NT | ζ(1+it), every t≠0 | abs ≥ c/(log t)^{2/3+ε}; no trivial bound | POS | 3+4cosθ+cos2θ=2(1+cosθ)²≥0 applied to log of the Euler product: needs Euler product and a pole at s=1 | no zero; theorem | Hadamard, de la Vallée Poussin 1896; Mertens 1898 | [memory] |
| 4 | NT | ζ(σ+it), σ>1/2, every t (RH) | — | POS+INT | an off-line zero becomes one-sided growth by Landau's theorem; anvil is a Chebyshev divisibility-versus-size bound | no zero off the line; theorem (project baseline) | Alpöge–Claude 2026; exposition Rubinstein et al., local refs via R59/engine.jsonl | [memory] |
| 5 | NT | L(1,χ) lower bound uniform in q (Siegel) | truth ≫1/loglog q; proved q^{-ε} ineffective before GRH | POS | two characters: ζ·L(χ1)·L(χ2)·L(χ1χ2) ≥0 coefficients; a hypothetical exceptional χ1 is used as the engine | under GRH (theorem here) no exceptional zero | Siegel 1935; GRH Alpöge–Claude 2026-11-21 | [memory] |
| 6 | NT | L(1/2,χ_d), d specified fundamental discriminant (Chowla) | typical (log d)^{1/2-ish} fluctuations; no lower bound for nonzero value | OPEN | —; GRH puts zeros on the line and says nothing about the point 1/2 | heuristic: no zero (χ real, root number +1, no arithmetic meaning of a zero). Over F_q(t) FALSE: Li 2018 gives infinitely many quadratic χ with L(1/2,χ)=0 | Chowla 1965; Li, JNT 2018 | [memory] |
| 7 | NT | L(1/2,χ_8d) over the family of d | 7/8 nonzero; 15/16 under GRH | PROP | mollified first and second moments; mollifier length θ<1/2 caps the proportion | — | Soundararajan 2000; Özlük–Snyder 1999 | [memory] |
| 8 | NT | L(1/2,χ), χ primitive mod prime q | 1/3 → 0.3411 → 5/13 nonzero | PROP | two-piece mollifiers; Čech–Matomäki 2025: Michel–Vanderkam is optimal among balanced two-piece mollifiers, Iwaniec–Sarnak among one-piece | — | Iwaniec–Sarnak 1999; Bui 2012; Khan–Milićević–Ngo 2022; arXiv 2501.12526 (v3 2025-10) | [abstract] |
| 9 | NT | L(1/2,χ), even χ mod prime q with root number in a shrinking arc | positive proportion | PROP | mollified moments restricted by root-number angle | — | Earnst arXiv 2603.22124 (2026-03); arXiv 2601.21642 (2026-01) | [abstract] |
| 10 | NT | L(1/2,f), f in a family of holomorphic newforms, root number +1 | ≥50% nonzero; any proportion >50% with a lower bound kills Landau–Siegel zeros | PROP | mollifier; the 50% wall is tied to an exceptional character exactly as sieve parity is | — | Iwaniec–Sarnak 2000 | [memory] |
| 11 | NT | L(1/2,f⊗χ_d) for specified d | equals κ·c(abs d)²/abs(d)^{k-1/2} | POS | Waldspurger/Kohnen–Zagier: the value is a square of a half-integral-weight Fourier coefficient. Sign settled (≥0); non-vanishing transferred to one coefficient c(d)≠0 | zeros of c(d) not classified; Goldfeld: 50% rank 0 | Waldspurger 1981; Kohnen–Zagier 1981 | [memory] |
| 12 | NT | L'(E,1) for specified E, Heegner field K | = c·ĥ(y_K), height ≥0 | POS | Gross–Zagier: derivative is a Néron–Tate height (positive definite). Non-vanishing ⇔ y_K non-torsion, an exhibited point | zero ⇔ torsion point (structural) | Gross–Zagier 1986; Kolyvagin 1988 | [memory] |
| 13 | NT | L(E,χ,1), χ of p-power conductor (cyclotomic tower) | nonzero for all but finitely many χ | GAL | L-values algebraic (Shimura) and Galois-equivariant: all conjugates of χ vanish together; orbit average is ≠0 for large conductor | finitely many exceptions, unexplained | Rohrlich 1984; arXiv 2610.03976 (2026, totally split prime-power twists); Kriz–Nordentoft arXiv 2310.20678 | [abstract] |
| 14 | NT | Heegner points in the anticyclotomic tower (Mazur's conjecture) | non-torsion for all but finitely many layers | GAL | Galois orbit + equidistribution of CM points (Ratner) | finitely many exceptions | Vatsal 2002; Cornut 2002 | [memory] |
| 15 | NT | Iwasawa μ-invariant of Kubota–Leopoldt p-adic L: a coefficient ≢0 mod p | — | ANTI | digits of p-adic integers behave as normal numbers; no arithmetic conspiracy in the coefficients mod p (Sinnott: algebraic independence) | no zero mod p; theorem (abelian fields) | Ferrero–Washington 1979; Sinnott 1984 | [memory] |
| 16 | NT | rank of E^d, d specified; density over d | 50% rank 0, 50% rank 1 under BSD; even-parity half proved for analytic rank | PROP | 2^∞-Selmer distribution (not mollifiers): reaches the ceiling the root number allows; still no specified d | vanishing forced by root number −1 (SYM-ZERO); beyond that zeros ⇔ rational points (BSD) | Smith arXiv 2503.17619 (2025-03); Burungale–Tian (as cited by search) | [abstract] |
| 17 | NT | Λ=Σ b_i log α_i at specified algebraic α_i, integer b_i | nonzero ⇒ abs Λ > B^{-C} | UNC+INT | auxiliary function with many zeros + zero estimate, closed by Liouville on a nonzero algebraic integer | zero only when the logs are Q-dependent; theorem (Baker) | Baker 1966 | [memory] |
| 18 | NT | nonzero algebraic integer α of degree d, height H | abs α ≥ H^{-(d-1)}; integers: ≥1 | INT | norm is a nonzero integer; conjugates bounded | — | Liouville 1844 | [memory] |
| 19 | NT | a+b=c, coprime: c versus rad(abc) | c < K_ε rad(abc)^{1+ε}: near-cancellation between smooth numbers excluded | INT | height inequality over number fields [用 ABC]; proof not read here | exceptions finite per ε; theorem (project baseline) | Alpöge–Claude 2026-12-07 | [memory] |
| 20 | NT | sum of S-units a_1x_1+…+a_nx_n=0 | finitely many non-degenerate solutions | UNC+INT | Subspace theorem; vanishing subsums are the only infinite families | infinite vanishing ⇔ vanishing subsum (structural); theorem. Finitely many sporadic solutions exist | Evertse–Schlickewei–Schmidt 2002 | [memory] |
| 21 | NT | sum of m roots of unity of order n = 0 | nonzero ⇒ abs ≥ exp(-c·φ(n)) via norm | INT+GAL | Z[ζ_n] structure: every vanishing sum is a Z-combination of rotated regular p-gons, p dividing n | no accidental zeros; theorem. With ≥3 prime factors subtraction of polygons is needed (Lam–Leung) | Mann 1965; Conway–Jones 1976; Lam–Leung 2000 | [memory] |
| 22 | NT | τ(n), any n (Lehmer) | abs τ(p) typically p^{11/2}; nonzero ⇒ ≥1; Sato–Tate chance of 0 is p^{-11/2}, summable | OPEN | known: least zero is prime (Lehmer); τ(p)=0 has density 0 (Serre); τ(n)≠0 for n<8·10^23; τ(n)∉{±1,±3,±5,±7,±691} by primitive divisors of Lucas sequences (INT). Lean4Human lists it as an open target 2026-12-16 | heuristic: none; weight 12 leaves no room | Lehmer 1947; Balakrishnan–Craig–Ono–Tsai arXiv 2005.10354; github lean4human L4H-20261216 README | [read text] |
| 23 | NT | Poincaré series P_{k,m,N} ≢ 0 (weight 12 level 1: ⇔ τ(m)≠0) | explicit ranges of k,m per level N | DOM | diagonal term beats the Kloosterman–Bessel sum in a range of m relative to k; the range never reaches fixed k=12, all m | — | Andersen–Donahey–Ellingford arXiv 2612.25054 (2026-12-15) | [abstract] |
| 24 | NT | a_p(f)=0, f non-CM weight 2 (supersingular primes of E/Q) | expected ≈ c·√x/log x zeros up to x | SYM-ZERO | each zero is a local symmetry: E mod p acquires extra endomorphisms. Elkies forces infinitely many by lifting CM | accidental at the global level, structural mod p; infinitely many exist; theorem | Elkies 1987; Lang–Trotter 1976; Zywina arXiv 1508.07682 | [memory] |
| 25 | NT | a_n(f)=0 for CM f, p inert | half of all primes | SYM-ZERO | CM by K: f=f⊗χ_K forces a_p=0 at inert p. Serre: non-CM forms are not lacunary (positive density of n with a_n≠0) | lacunary ⇔ CM (weight ≥2); theorem | Serre 1981, 1985 | [memory] |
| 26 | NT | Gauss sum g(χ) mod q | abs = √q exactly | POS+INT | g·ḡ=q: the norm is computed exactly | no zero; identity | Gauss 1811 | [memory] |
| 27 | NT | Kloosterman sum K(a,b;p), p prime | abs ≤2√p; nonzero by congruence | INT | sum of p−1 p-th roots of unity ≡ −1 mod (1−ζ_p) | over F_{2^m}, F_{3^m} zeros EXIST (Lachaud–Wolfmann); none for p>3 (Kononen–Rinta-aho–Väänänen 2010) | Kloosterman 1926; KRV 2010 | [memory] |
| 28 | NT | every minor of (ζ_p^{ij}), p prime | — | INT | minor divided by a power of (1−ζ) reduces mod (1−ζ) to a Vandermonde-type determinant ≢0 mod p. Gives abs supp f + abs supp f̂ ≥ p+1 | composite n: zeros exactly from subgroups (SYM-ZERO). 2024–25: order pq (Loukaki), principal minors squarefree n (Caragea), real/finite-field versions (Emmrich–Kunis) | Chebotarev 1926; Tao arXiv math/0308286; arXiv 2412.08600, 2505.24326, 2506.02947 | [abstract] |
| 29 | NT | u_n=0 for a linear recurrence, n specified or any | zero set = finite ∪ finitely many full progressions | UNC | p-adic analytic interpolation; Strassmann: a p-adic power series with infinitely many zeros in Z_p vanishes identically | infinite vanishing is structural (ratio of roots a root of unity); the finite part is accidental and not known computable | Skolem 1934; Mahler 1935; Lech 1953 | [memory] |
| 30 | NT | max over a window ν∈(m,m+n] of abs Σ_{j≤n} b_j z_j^ν | ≥ (n/(2e(m+n)))^n·abs Σb_j | UNC | n terms cannot cancel at n consecutive exponents (Vandermonde); one good ν per window, never a specified ν | — | Turán 1953 | [memory] |
| 31 | NT | r_Q(n)>0, Q positive ternary, n specified large | main term n^{1/2±ε}; cusp part ≪ n^{1/2−1/28+ε} | DOM | genus (Eisenstein) term versus cuspidal coefficient with a power saving (Iwaniec/Duke bound for half-integral weight); Siegel ineffectivity removed by GRH | failures: local, or spinor exceptions t·m² (theta lift of a unary form: SYM-ZERO), or finitely many sporadic small n | Duke–Schulze-Pillot 1990; Ono–Soundararajan 1997; Earnest arXiv 2203.02620 | [memory] |
| 32 | NT | r_3(n)>0, n≠4^a(8b+7) | r_3(n)=12·h-type class number ≫ n^{1/2−ε} | MODEL+INT | Gauss: r_3 counts classes of binary forms; a class number is ≥1 | zero ⇔ local obstruction at 2; theorem | Gauss 1801 | [memory] |
| 33 | NT | r_4(n)>0 every n | =8Σ_{d∣n,4∤d} d ≥ 8 | POS | no cusp forms in the space: exact divisor formula; or quaternion norm multiplicativity + descent | no zero; theorem | Lagrange 1770; Jacobi 1834 | [memory] |
| 34 | NT | r_Q(n)>0, Q quaternary or higher, n specified | main n^{k/2−1}; cusp n^{k/4−1/2+ε} | DOM | singular series vs Deligne bound: one extra variable pair gives the margin. 290-theorem: finite list of specified n suffices | only local or finitely many exceptions | Kloosterman 1926; Tartakowsky 1929; Bhargava–Hanke | [memory] |
| 35 | NT | representation by SOME form in the genus of Q | Σ_genus r_{Q'}(n)/o(Q') = product of local densities >0 | POS | Siegel–Weil: genus average is an Euler product of positive local factors; specified form reached only when class number is 1 | — | Siegel 1935 | [memory] |
| 36 | NT | r(N)=Σ_p 1_P(N−p), N specified even (Goldbach) | average 𝔖(N)·N/log²N; trivial bound for nonzero: 1 | OPEN | count of non-negative terms, each possibly 0; see §(d) | heuristic: no zero for N≥4 | Goldbach 1742 | [memory] |
| 37 | NT | E(X)=#{N≤X even: r(N)=0} | ≪X^{7/12+ε} given a common zero-free half-plane; exponent g(θ)=θ(5−4θ)/(2(2−θ)), g(1/2)=1/2 with GRH | PROP | Pintz explicit major-arc formula + Maynard–Pandey–Radziwiłł exponential sum; L² in N | — | Pintz–Althöfer arXiv 2610.15559 (2026-10-11); Bhowmik–Grimmelt arXiv 2607.27282 | [abstract] |
| 38 | NT | r_3(N)>0, N specified odd ≥7 (three primes) | main N²/log³N; minor arcs ≪ N²/log^A N | DOM | third variable: minor arc ≤ sup abs S · ∫abs S² , Parseval absorbs two copies and the sup carries the saving | no zero; theorem | Vinogradov 1937; Helfgott arXiv 1312.7748 | [memory] |
| 39 | NT | #{p≤N: N−p=P_2}>0, N specified large even | ≥0.67·𝔖(N)N/log²N | POS | lower-bound sieve weights minus a switched upper bound; parity stops it at P_2 | — | Chen 1973 | [memory] |
| 40 | NT | N=p_1+p_2+2^{a_1}+…+2^{a_K}, N specified | K=8 unconditional, 7 under GRH | DOM | K extra variables of density (log N)^K/N-type supply the missing log; exceptional set of binary problem is thinner than the 2-power sumset | — | Linnik 1951; Heath-Brown–Puchta 2002; Pintz–Ruzsa | [memory] |
| 41 | NT | #{n≤X: λ(n)=ε_1, λ(n+h)=ε_2}>0 for each sign pattern, each large X | X/4+O(X/(log X)^c) | DOM | ordinary two-point Chowla: correlation sum O(X/(log X)^c) for fixed non-proportional affine forms; determinant framework [依赖预印本: OpenAI two-point Chowla] | — | OpenAI manuscript 2026-09-24 (87 pp.), github openai/math; log-averaged Tao 2015 | [abstract] |
| 42 | NT | ζ'(ρ)≠0 at a specified zero ρ (simplicity) | 19/27 of zeros simple under RH | PROP | pair correlation / mollified moments of ζ' | heuristic: all simple (GUE); zeros of Z(t) themselves are accidental, no symmetry | Montgomery 1973; Bui–Heath-Brown 2013 | [memory] |
| 43 | NT | ζ_K(1/2) for specified number field K | — | SYM-ZERO | Artin root number −1 of a symplectic constituent forces a zero | conjecturally every central zero of an Artin L-function is forced by root number | Armitage 1972; Fröhlich | [memory] |
| 44 | NT | x^p−y^q=1 | — | GAL | cyclotomic units and annihilators of class groups (Stickelberger, Thaine); no linear forms in logs in the final proof | only 3²−2³; theorem | Mihăilescu 2004 | [memory] |
| 45 | NT | Q(x)=0 has a rational point, Q quadratic form | — | SYM-ZERO | Hasse–Minkowski: failure is always local. Cubics: Selmer 3x³+4y³+5z³, explained by Brauer–Manin; beyond that Skorobogatov 1999 unexplained by Brauer–Manin | theorem for quadrics; false in general | Hasse 1923; Selmer 1951; Skorobogatov 1999 | [memory] |
| 46 | NT | Mahler measure / house of a non-cyclotomic algebraic integer | house ≥ 2^{1/(4d)}; M(α)>1 ⇒ M≥1.176 open | INT+UNC | integrality of power-series coefficients + rationality criterion via transfinite diameter (Dubinin/Pólya) | smallness ⇔ cyclotomic (Kronecker); quantitative Lehmer problem OPEN | Kronecker 1857; Dimitrov arXiv 1912.12545 | [memory] |
| 47 | AN | u vanishing to infinite order at a point x_0, Lu=0 elliptic | — | UNC | Carleman weighted L² estimate or Almgren frequency monotonicity; coefficients Lipschitz, potential in L^{n/2} | u≡0; theorem. FALSE for Hölder coefficients (Pliś 1963, Miller 1974) | Carleman 1939; Aronszajn 1957; Jerison–Kenig 1985 | [memory] |
| 48 | AN | decay rate of u, −Δu+Vu=0, bounded V (Landis) | real planar: abs u ≤exp(−C abs x log^{1/2}) ⇒ u≡0; complex V: exp(−abs x^{4/3}) sharp | UNC | quasiconformal change of variables + holes in the nodal set (planar); n≥3 open | complex counterexample Meshkov 1991 | LMNN arXiv 2007.07034; Davey arXiv 2512.09839 (2025-12); Ueberschär arXiv 2511.21275; survey arXiv 2412.00788 | [abstract] |
| 49 | AN | nodal set of eigenfunction φ_λ | H^{n−1}(Z) ≥ c√λ; zeros are mandatory | TOP | orthogonality to the positive ground state forces sign change; doubling index ≤C√λ budgets how fast it can vanish (UNC) | vanishing forced; size both-sided | Donnelly–Fefferman 1988; Logunov arXiv 1605.02589 | [abstract] |
| 50 | AN | f and f̂ both O(e^{−πa x²}), O(e^{−πb ξ²}), ab>1 | — | UNC | Phragmén–Lindelöf on the entire extension | f≡0; equality only Gaussians | Hardy 1933 | [memory] |
| 51 | AN | f, f̂ supported on sets S, Σ of finite measure | ∫abs f² ≤ C e^{C abs S abs Σ}(∫_{S^c}abs f²+∫_{Σ^c}abs f̂²) | UNC | Turán-type lemma for exponential sums on random lattices | f≡0 | Benedicks 1985; Amrein–Berthier 1977; Nazarov 1993 | [memory] |
| 52 | AN | band-limited f on a thick set E | ∫_E abs f² ≥ c(γ)^{band·scale}∫abs f² | UNC | Bernstein inequality + Remez on good intervals | — | Logvinenko–Sereda 1974; Kovrijkine 2001 | [memory] |
| 53 | AN | f̂(ξ)≠0 at every real ξ | — | POS | Wiener: translates of f span L¹ ⇔ f̂ has no zero. Non-vanishing is the input (supplied by row ζ(1+it)); the theorem converts pointwise non-vanishing on a line into an asymptotic | one zero destroys density; exact criterion | Wiener 1932 | [memory] |
| 54 | AN | number of zeros of entire f in a disc / of exponential type | n(r) ≤ log(M(2r)/abs f(0))/log 2 | UNC | Jensen's formula: zeros are paid for by growth; Paley–Wiener class: density ≤ type/π | — | Jensen 1899; Paley–Wiener 1934 | [memory] |
| 55 | AN | all derivatives of f at one point, f in C{M_n} | — | UNC | Denjoy–Carleman: a log-convex class C{M_n} is quasi-analytic iff Σ M_{n−1}/M_n=∞ | flat non-zero functions exist exactly when the sum converges | Denjoy 1921; Carleman 1926 | [memory] |
| 56 | AN | exponential polynomial with n frequencies on a set E⊂I | sup_I ≤ (C abs I/abs E)^{n−1} sup_E | UNC | order n bounds smallness on any set of given measure; Cartan: abs P ≥(h/e)^n outside discs of total radius 2h. Excludes a SET, never a specified point | — | Remez 1936; Turán 1953; Nazarov 1993 | [memory] |
| 57 | AN | p_t(x,y) heat kernel at specified x,y,t; ∂_ν u at a boundary maximum | p_t>0 everywhere; Hopf: ∂_ν u≠0 | POS | maximum principle, comparison with a barrier; Harnack: sup ≤ C inf for positive solutions | no zero; theorem | Hopf 1927; Moser 1961 | [memory] |
| 58 | AN | ground state φ_0(x) at every x; simplicity of top eigenvalue | φ_0>0 | POS | positivity-improving operator on a cone (irreducible) | no zero; theorem | Perron 1907; Frobenius 1912; Jentzsch 1912; Krein–Rutman 1948 | [memory] |
| 59 | AN | (f*g) at the edge of its support | inf supp(f*g)=inf supp f+inf supp g | UNC | Titchmarsh convolution theorem; discrete analogue: leading coefficient of a product is the product of leading coefficients (no zero divisors). Edge points of a convolution never cancel; interior points may | — | Titchmarsh 1926 | [memory] |
| 60 | AN | p≥0 trigonometric polynomial as a square | one variable: p=abs q²; several variables: fails (Motzkin) | POS | Fejér–Riesz factorisation; Artin: sum of squares of rational functions only | POS certificate exists in dim 1, not as polynomial squares in dim ≥2 | Fejér 1916; Artin 1927; Motzkin 1967 | [memory] |
| 61 | AN | function localised near a fractal set in position and frequency | norm gain h^β | UNC | fractal uncertainty principle: porosity at all scales + Beurling–Malliavin multiplier | — | Bourgain–Dyatlov arXiv 1612.09040 | [memory] |
| 62 | AN | span of {x^{λ_n}} dense in C[0,1] | ⇔ Σ1/λ_n=∞ | UNC | Blaschke condition: a bounded analytic function cannot vanish on a non-Blaschke set | — | Müntz 1914; Szász 1916 | [memory] |
| 63 | PC | P(Σε_i a_i = x), x specified, a_i≠0 | ≤ C(n,n/2)/2^n ≈ n^{-1/2} | ANTI | Sperner antichain | — | Littlewood–Offord 1943; Erdős 1945 | [memory] |
| 64 | PC | same, a_i distinct | ≤ C n^{-3/2} | ANTI | Stanley: hard Lefschetz gives the Sperner property of the relevant poset (POS behind ANTI) | — | Sárközy–Szemerédi 1965; Stanley 1980 | [memory] |
| 65 | PC | ρ(a)=sup_x P(Σε_i a_i=x) ≥ n^{-C} | — | ANTI | inverse theorem: large concentration ⇒ almost all a_i in a generalised arithmetic progression of bounded rank; LCD version Rudelson–Vershynin | concentration ⇔ arithmetic structure; theorem | Tao–Vu 2009; Nguyen–Vu 2011; Rudelson–Vershynin 2008 | [memory] |
| 66 | PC | P(Q(ε)=x), Q quadratic form in Rademachers | ≤ C n^{-1/2} (resolved) | ANTI | decoupling fails to be sharp; new combinatorial argument | — | Kwan–Sauermann, Compositio 161 (2025) | [abstract] |
| 67 | PC | P(Σ a_i b_{π(i)} = x), π uniform permutation | inverse theorems on S_n | ANTI | anti-concentration without independence | — | Do–Nguyen–Phan–Tran–Vu arXiv 2512.21779 (v2 2026-03) | [abstract] |
| 68 | PC | det M_n≠0, M_n random ±1 | P(singular)=(1/2+o(1))^n | ANTI | inversion of randomness over lattice points of the normal vector. Probability over M, never a specified matrix | singularity dominated by two equal rows/columns (structural); theorem (Jain–Sah–Sawhney arXiv 2010.06553) | Komlós 1967; Tikhomirov arXiv 1812.09016 | [memory] |
| 69 | PC | det of random symmetric ±1 matrix | P(singular) ≤ e^{−cn}; (1/2+o(1))^n open | ANTI | inverse Littlewood–Offord for quadratic forms via conditioned random walks | — | Campos–Jenssen–Michelen–Sahasrabudhe arXiv 2105.11384 | [abstract] |
| 70 | PC | per(A), A specified doubly stochastic | ≥ n!/n^n | POS+CONT | terms already ≥0; lower bound by capacity of a real stable polynomial, stability preserved under partial derivatives | zero ⇔ Hall violation (never for doubly stochastic) | Egorychev, Falikman 1981; Gurvits 2008 | [memory] |
| 71 | PC | per(A), abs(a_ij −1) ≤0.5 complex | per≠0, log per approximable | CONT | zero-free disc along the path from the all-ones matrix + Taylor interpolation | — | Barvinok 2016 | [memory] |
| 72 | PC | matching polynomial μ_G(x), x non-real | all roots real, abs ≤2√(Δ−1) | CONT | interlacing along vertex deletion recursion | no zero off the real line; theorem | Heilmann–Lieb 1972 | [memory] |
| 73 | PC | one member of an interlacing family with extreme root ≤ that of the expected polynomial | exists | CONT | common interlacing ⇒ some summand is at least as good as the average; the member is not specified | — | Marcus–Spielman–Srivastava 2013 | [memory] |
| 74 | PC | P_G(4) for planar G (four colours) | planar chromatic roots accumulate at 4 from below | MODEL | reducible configurations + discharging: a colouring is exhibited. Analytic continuation is useless here: zeros are arbitrarily close to the specified point | P_G(q)>0 for q≥5 by induction (Birkhoff–Lewis) | Appel–Haken 1976; Royle 2008 | [memory] |
| 75 | PC | independence polynomial Z_G(λ), abs λ ≤ (Δ−1)^{Δ−1}/Δ^Δ; P(no bad event) in the local lemma | positive but exponentially small | CONT+POS | Shearer's region; inductive ratio bounds. Needs bounded dependence degree | zeros appear right outside Shearer's disc | Shearer 1985; Scott–Sokal 2005; Bencs–Csikvári–Srivastava–Vondrák arXiv 2204.04868 | [abstract] |
| 76 | PC | f(s_1,…,s_n)≠0 for some s in a grid, given coefficient of Πx_i^{t_i} ≠0 | — | UNC | Combinatorial Nullstellensatz: degree budget per variable; converts one non-vanishing coefficient into one non-vanishing value at an unspecified grid point | — | Alon 1999 | [memory] |
| 77 | PC | EE(G)−EO(G), signed count of Eulerian orientations; even minus odd Latin squares of order n | — | OPEN | Alon–Tarsi: signed count ≠0 ⇒ list-colourable. Latin square case known only for n=p+1 (Drisko), p−1 (Glynn): a mod-p argument (INT) is the only tool | odd n: zero by symmetry (SYM-ZERO) | Alon–Tarsi 1992; Drisko 1997; Glynn 2010 | [memory] |
| 78 | PC | every x∈Z/p lies in A+B | needs abs A+abs B>p (density >1/2 each) | POS | pigeonhole: x−A and B intersect; Cauchy–Davenport abs(A+B) ≥min(p,abs A+abs B−1) | failure of growth ⇔ coset structure (Kneser 1953); theorem | Cauchy 1813; Davenport 1935; Kneser 1953 | [memory] |
| 79 | PC | every n is a sum of ≤h elements of A, σ(A)>0 | h ≤ ⌈1/σ⌉-type; σ(A+B) ≥min(1,σA+σB) | DOM | Schnirelmann density; primes: Cauchy–Schwarz with a sieve upper bound gives σ(P+P)>0 | — | Schnirelmann 1930; Mann 1942 | [memory] |
| 80 | PC | number of 3-term progressions in A⊂[N] | A of density ≥exp(−c(log N)^{1/9}) contains one; claimed exp(−c(log N)^{1/6}/loglog N) | DOM | density increment / sifting; translation-invariant equation, no specified point | — | Kelley–Meka arXiv 2302.07211; Bloom–Sisask arXiv 2309.02353; Raghavan arXiv 2603.27045 (2026) | [abstract] |
| 81 | PC | c^ν_{λμ}>0 (Littlewood–Richardson), specified triple | — | MODEL | honeycombs/hives: the coefficient counts integer points of a polytope with an integral vertex; saturation: c^{kν}_{kλ,kμ}>0 ⇒ c^ν_{λμ}>0 | nonzero ⇔ Horn inequalities; theorem | Knutson–Tao arXiv math/9807160 | [memory] |
| 82 | PC | g(λ,μ,ν)>0 (Kronecker), specified triple | — | OPEN | no combinatorial model; positivity NP-hard; not saturated (g(kλ,kμ,kν)>0 with g(λ,μ,ν)=0 occur); 2025: classical poly-time for families thought quantum-only | accidental zeros exist (holes in the stretched cone) | Ikenmeyer–Mulmuley–Walter arXiv 1507.02955; Panova arXiv 2502.20253; Lee arXiv 2511.22856 | [abstract] |
| 83 | PC | plethysm coefficient a^λ_{d,n}>0 | — | OPEN | no model; positivity NP-hard; Foulkes conjecture open | — | Fischer–Ikenmeyer 2020 | [memory] |
| 84 | PC | w_i²−w_{i−1}w_{i+1} ≥0 for matroid characteristic polynomial | — | POS | Hodge–Riemann relations in a Chow ring with no variety behind it | — | Adiprasito–Huh–Katz arXiv 1511.02888; Brändén–Huh 2020 | [memory] |
| 85 | PC | χ^λ(μ)=0 in the character table of S_n | zeros are a positive-looking share of entries | SYM-ZERO | Murnaghan–Nakayama: no rim hook ⇒ 0 (structural), plus sporadic zeros; deciding vanishing is C=P-complete | accidental zeros exist | Miller 2019; Peluse–Soundararajan 2022; Ikenmeyer–Pak–Panova arXiv 2207.05423 | [memory] |
| 86 | PC | some g with χ(g)=0, χ irreducible non-linear | — | INT+GAL | product of abs χ(g)² over Galois conjugates ≥1 if all nonzero, but the average of abs χ² is 1: INT proves that a zero MUST occur | vanishing forced; theorem | Burnside 1903 | [memory] |
| 87 | PC | abs P(z) at every z on the unit circle, P with ±1 coefficients | c√n ≤abs P ≤C√n for a constructed P | MODEL | Rudin–Shapiro skeleton + discrepancy correction: a polynomial is exhibited; a specified P is out of reach | — | Balister–Bollobás–Morris–Sahasrabudhe–Tiba 2020 | [memory] |
| 88 | PH | ground state ψ_0(x), bosonic or one-particle | ψ_0>0, non-degenerate | POS | e^{−tH} positivity improving (Feynman–Kac) | fermions: nodes forced by antisymmetry (SYM-ZERO) | Glimm–Jaffe 1970; Simon 1979 | [memory] |
| 89 | PH | Z(β,h), ferromagnetic Ising, Re h≠0 | zeros on abs z=1 only | CONT | Asano contraction / multi-affine stability preserved when edges are added | no zero off the circle; theorem. 2025: FPTAS on the whole zero-free region; circle theorem proposed for 2D spin glass Z² | Lee–Yang 1952; Shao–Shi arXiv 2509.06623; Song arXiv 2503.09876 | [abstract] |
| 90 | PH | Z(β) at real β (Fisher zeros) | Z>0 trivially | POS | sum of Boltzmann weights; zeros in complex β only pinch the axis in the infinite-volume limit | — | Fisher 1965 | [memory] |
| 91 | PH | spontaneous magnetisation, O(N) model d≥3, low T | m²≥1−T·∫dk/E(k)>0 | POS+DOM | reflection positivity ⇒ infrared bound on every mode k≠0; sum rule fixes the total; the k=0 mode must carry the remainder | d≤2: m=0 forced (Mermin–Wagner, SYM-ZERO) | Fröhlich–Simon–Spencer 1976; Dyson–Lieb–Simon 1978; Mermin–Wagner 1966 | [memory] |
| 92 | PH | magnetisation of Ising d≥2 at low T | — | DOM | Peierls: Σ_ℓ 3^ℓ e^{−2βℓ}<1/2, contours counted against energy | — | Peierls 1936 | [memory] |
| 93 | PH | transition amplitude ⟨f∣d∣i⟩; level crossing | — | SYM-ZERO | Wigner–Eckart; non-crossing rule: crossings have codimension 2 or 3 without symmetry | generic theorem only. Hydrogen: hidden SO(4) explains it. Square box: 1²+7²=5²+5² gives a true accidental degeneracy (arithmetic) | von Neumann–Wigner 1929; Fock 1935 | [memory] |
| 94 | PH | Green's function denominators E−E_j in a random potential | P(dist(E,σ(H_Λ))<ε) ≤Cε abs Λ | ANTI | Wegner estimate from absolutely continuous disorder; Bernoulli disorder needs unique continuation on the lattice in place of regularity | resonances are accidental near-zeros, excluded with probability 1 (PROP in realisation) | Anderson 1958; Wegner 1981; Bourgain–Kenig 2005; Ding–Smart arXiv 1809.09041 | [memory] |
| 95 | PH | zero modes of a Dirac operator; gap between phases with different Chern number | index≠0 ⇒ zero mode; gap must close | TOP | Atiyah–Singer index; TKNN integer; Nielsen–Ninomiya doubling by Poincaré–Hopf | vanishing forced by topology | Jackiw–Rebbi 1976; TKNN 1982; Nielsen–Ninomiya 1981 | [memory] |
| 96 | PH | Jost function F(k), real k≠0; δ(0)−δ(∞) | =π·(number of bound states) | POS+TOP | Wronskian/flux identity gives F(k)≠0 on the axis; argument principle counts the zeros above it | — | Levinson 1949 | [memory] |
| 97 | PH | L² eigenfunction at energy E>0, V=o(1/r) | — | UNC | Rellich/Kato: Carleman or positive-commutator (Mourre) estimate | FALSE at the borderline: V~sin(2r)/r has an embedded eigenvalue (Wigner–von Neumann 1929) | Rellich 1943; Kato 1959; Froese–Herbst 1982 | [memory] |
| 98 | PH | ⟨sign⟩ in quantum Monte Carlo | ≈e^{−βVΔf} | OPEN | POS available only when a basis makes all weights ≥0 (stoquastic, Marshall sign rule); general case NP-hard | — | Troyer–Wiese 2005 | [memory] |
| 99 | PH | a small coupling or mass in an effective theory | — | SYM-ZERO | naturalness: a parameter may be ≈0 only if 0 enlarges the symmetry | heuristic; unexplained cancellations on record: N=5 supergravity at 4 loops (enhanced cancellation), cosmological constant | 't Hooft 1980; Bern–Davies–Dennen arXiv 1409.3089 | [memory] |
| 100 | PH | small divisors ⟨k,ω⟩ in perturbation theory | abs⟨k,ω⟩ ≥γ abs k^{−τ} for a full-measure set of ω | PROP | Diophantine condition; a specified ω is covered only if its continued fraction is known | resonant tori destroyed: zeros are structural (rational relations) | Kolmogorov 1954; Arnold 1963; Moser 1962 | [memory] |
| 101 | CL | f(r)≠0 at random r∈S^n, f≢0 of degree d | P(zero) ≤ d/abs S | PROP | degree budget (UNC behind it). A specified structured point is the hard direction: derandomising PIT ⇒ circuit lower bounds | — | Schwartz 1980; Zippel 1979; Kabanets–Impagliazzo 2004 | [memory] |
| 102 | CL | hitting set for constant-depth circuits: one point in a small explicit set where f≠0 | — | DOM | hardness-to-randomness from constant-depth lower bounds; 2025: VNC⁰-computable generator; debordering of determinantal ideals | — | Limaye–Srinivasan–Tavenas 2021; Andrews arXiv 2505.10675; Dey–Guo arXiv 2511.16492; survey arXiv 2510.13049 | [abstract] |
| 103 | CL | per_n as a projection of det_m, m=poly(n) | impossible (VP≠VNP, all fields) | INT | the determinant is cheap because of signed cancellation; Lean-certified separation, proof not read here (classical partial results: rank of Hessian/partial-derivative matrices, i.e. a determinant shown ≠0) | — | Valiant 1979; Anthropic and OpenAI Lean proofs 2026-11-23/24 | [memory] |
| 104 | CL | monotone circuit for per_n | size 2^{Ω(n)} | MODEL | without subtraction every produced monomial survives: rectangle/cover counting. One subtraction can be worth an exponential | — | Jerrum–Snir 1982; Valiant 1980 | [memory] |
| 105 | CL | tensor of rank 3 as a limit of rank-2 tensors | error →0 without exact identity | CONT | border rank: limits of low-complexity objects gain power; CONT fails as an exclusion tool here because the zero is reached only in the closure | — | Bini–Capovani–Lotti–Romani 1979; Kumar 2020 | [memory] |
| 106 | CL | is a given exp-log constant equal to 0 | decidable given Schanuel; with abs and sin on functions: undecidable | OPEN | Schanuel = no accidental algebraic relations among exponentials (the principle as a conjecture) | conjecture (Schanuel) | Richardson 1968, 1997; Macintyre–Wilkie 1996 | [memory] |
| 107 | CL | Σ√a_i −Σ√b_i, integers a_i,b_i ≤2^L, k terms | nonzero ⇒ ≥2^{−L·2^k} by norm; truth believed 2^{−poly} | INT | norm over 2^k conjugates: INT works but the conjugate count ruins the bound. Zero test in P (Blömer); sign test only in the counting hierarchy | — | Blömer 1991; Allender–Bürgisser–Kjeldgaard-Pedersen–Miltersen 2009; Bläser–Dörfler–Jindal arXiv 2403.00115 | [abstract] |
| 108 | CL | distance between distinct roots of P∈Z[x], degree n | ≥√3·n^{−(n+2)/2} abs D^{1/2} M(P)^{−(n−1)} | INT | discriminant is a nonzero integer | — | Mahler 1964 | [memory] |
| 109 | CL | does an integer linear recurrence have a zero (Skolem) | decidable order ≤4 (all algebraic, 2025); open order ≥5 | OPEN | Baker bounds for ≤3 dominant roots; p-adic route decidable under p-adic Schanuel + Skolem conjecture; positive characteristic settled | — | Mignotte–Shorey–Tijdeman 1984; Bacik arXiv 2409.01221 (TheoretiCS 2025-12); arXiv 2204.13417, 2504.14413, 2510.27603 | [abstract] |
| 110 | CL | is a GapP function exactly 0 on input x | C=P-complete; coC=P=NQP | OPEN | exact destructive interference of a quantum amplitude ⇔ exact vanishing of a signed count. Unsigned count >0 is NP (a witness is exhibited: MODEL) | — | Fenner–Green–Homer–Pruim arXiv quant-ph/9812056; Toda–Ogiwara 1992 | [memory] |
| 111 | CL | non-negative integer quantities defined by inequalities (e.g. differences in Cauchy, Ahlswede–Daykin, Karamata) | — | OPEN | many are not in #P unless PH collapses: ≥0 by a POS/INT argument, with no combinatorial model possible | — | Ikenmeyer–Pak arXiv 2204.13149 | [memory] |
| 112 | CL | det of Tutte/Edmonds matrix as a polynomial; unique minimum-weight matching | — | ANTI | isolation lemma: random weights make the minimum unique, so the leading term cannot cancel (DOM created by ANTI) | polynomial ≡0 ⇔ no perfect matching (MODEL) | Lovász 1979; Mulmuley–Vazirani–Vazirani 1987 | [memory] |
| 113 | CL | does a specified Diophantine polynomial have an integer zero | undecidable | OPEN | MRDP: no uniform method excludes integer zeros; over R decidable (Tarski) | — | Matiyasevich 1970 | [memory] |
| 114 | CL | multiplicity of λ in the coordinate ring of the orbit closure of det versus padded per | occurrence obstructions do not exist | SYM-ZERO | the multiplicities that had to vanish do not: a route that needed exact zeros was closed by proving positivity | — | Bürgisser–Ikenmeyer–Panova arXiv 1604.06431 | [memory] |
| 115 | GT | section s transverse to zero, s specified | generic s is; residual set | PROP | Sard/Baire; a specified section needs a separate argument | — | Sard 1942; Thom 1954 | [memory] |
| 116 | GT | zero of a vector field on S²ⁿ; fixed point of a map of the ball | χ≠0 ⇒ zero exists | TOP | Euler class / Lefschetz number | vanishing forced by topology | Poincaré 1885; Hopf 1926; Brouwer 1911 | [memory] |
| 117 | GT | Â(M), signature mod 16, Stiefel–Whitney numbers of specified M | — | TOP+INT | index theorem makes the number an integer; Lichnerowicz: scalar curvature >0 forces it to be 0 (POS proves vanishing) | — | Rokhlin 1952; Atiyah–Singer 1963; Lichnerowicz 1963 | [memory] |
| 118 | GT | SW(K) of a symplectic 4-manifold | =±1 | CONT+POS | deform by rω, r→∞: unique solution; Kähler case: complex orientation makes every point count +1 | vanishing forced by positive scalar curvature or connected sum | Witten 1994; Taubes 1994 | [memory] |
| 119 | GT | count of J-spheres through a point in class [S²×pt] | =1 for every tame J | CONT+POS | cobordism of moduli spaces, no bubbling at minimal energy; positivity of intersections | general GW numbers are rational and can be 0 or negative | Gromov 1985 | [memory] |
| 120 | GT | L^k: H^{n−k}→H^{n+k} injective; Hodge–Riemann form definite on primitives | — | POS | Kähler identities / weights; later without geometry (Soergel bimodules, matroids) | — | Hodge 1941; Deligne 1980; Elias–Williamson 2014 | [memory] |
| 121 | GT | H⁰(X,mD)≠0, D nef, aD−K_X nef and big | all m≫0; m=1 open in dim ≥3 | DOM | χ=Σ(−1)^i h^i is a nonzero polynomial in m; Kawamata–Viehweg vanishing deletes every term but h⁰. The signed sum becomes one unsigned term | — | Kawamata 1985; Shokurov 1985; Kawamata 2000 (effective conjecture) | [memory] |
| 122 | GT | HFK(K,g) at the Seifert genus g | ≠0 always; the Alexander coefficient at g (its Euler characteristic) may be 0 | POS | taut foliation (Gabai) → symplectic filling → non-vanishing contact class; categorification replaces a signed count by a rank | the signed count has accidental zeros, the rank has none; theorem | Gabai 1983; Ozsváth–Szabó 2004; Ni 2007 | [memory] |
| 123 | GT | Jones polynomial V_K=1 ⇒ K unknot | verified ≤24 crossings | OPEN | false for links (Eliahou–Kauffman–Thistlethwaite 2003). Khovanov homology detects the unknot through a spectral sequence to instanton Floer homology, whose non-vanishing comes from sutured decompositions | — | Kronheimer–Mrowka arXiv 1005.4346; Tuzun–Sikora 2021; arXiv 2501.12378 (status 2025) | [abstract] |
| 124 | GT | ADM mass m(g) | m≥0, =0 ⇔ flat | POS | Witten: m=∫(abs∇ψ²+R absψ²/4); Schoen–Yau: minimal surface | zero ⇔ full symmetry; theorem (rigidity) | Schoen–Yau 1979; Witten 1981 | [memory] |
| 125 | GT | number of fixed points of a Hamiltonian diffeomorphism | ≥Σb_k, while the Lefschetz count is only χ | TOP | Floer homology: unsigned rank bounds beat the signed count | — | Floer 1988 | [memory] |
| 126 | GT | Thurston norm of a class; norm-minimising surface | — | POS | taut foliations certify minimality; Seiberg–Witten/Floer basic classes detect the norm | — | Thurston 1986; Gabai 1983 | [memory] |
| 127 | BE | steady-state error of output y for every parameter value (robust perfect adaptation) | exactly 0 | SYM-ZERO | internal model principle: robust exact cancellation ⇒ an integrator is embedded; reaction networks: characterised by integral feedback motifs | no accidental exact adaptation; theorem | Francis–Wonham 1976; Yi et al. 2000; Aoki et al. 2019; Hirono–Gupta–Khammash arXiv 2307.07444; Araujo–Liotta 2023 | [abstract] |
| 128 | BE | orbital overlap along a reaction path; spin/term correlation | 0 when symmetry labels differ | SYM-ZERO | Wigner–Witmer correlation rules; Woodward–Hoffmann; Laporte | forbidden ≠ absent: vibronic coupling gives small nonzero rates; accidental same-symmetry conical intersections exist (Longuet-Higgins sign change detects them, TOP) | Wigner–Witmer 1928; Woodward–Hoffmann 1965; Longuet-Higgins 1975 | [memory] |
| 129 | BE | transmission through a molecule at the Fermi energy (meta-benzene) | ≈0 | SYM-ZERO | Coulson–Rushbrooke pairing of alternant hydrocarbons: a graph rule predicts the destructive interference | structural | Coulson–Rushbrooke 1940 | [memory] |
| 130 | BE | steady-state concentration of one species independent of totals; blocked fluxes | — | SYM-ZERO | conservation laws = left kernel of the stoichiometric matrix; absolute concentration robustness from deficiency one + two non-terminal complexes differing in one species | structural; theorem | Feinberg 1972; Shinar–Feinberg 2010 | [memory] |
| 131 | BE | arbitrage profit; existence of a strictly positive pricing functional | — | POS | Farkas/separating hyperplane: exactly one of (a non-negative combination reaches the target) or (a separating functional exists). The certificate of positivity is a dual object | — | Farkas 1902; Harrison–Kreps 1979; Dalang–Morton–Willinger 1990 | [memory] |
| 132 | BE | effect of parameter θ_i on the output not cancelled by θ_j; conditional independence without separation in the graph | generic | PROP | identifiable off a proper variety; faithfulness is assumed, and near-violations have non-negligible volume | axiom, quantitatively weak (Uhler et al.) | Rothenberg 1971; Spirtes–Glymour–Scheines 1993; Uhler–Raskutti–Bühlmann–Yu arXiv 1207.0547 | [memory] |
| 133 | BE | rank [B,AB,…,A^{n−1}B]=n for a specified (A,B) | generic rank from the graph | PROP | structural controllability: a matching in the graph gives generic full rank; a numeric realisation can sit on the exceptional variety; pole–zero cancellation is the structural failure | — | Kalman 1960; Lin 1974 | [memory] |
| 134 | BE | p(iω)≠0 for every polynomial in an interval family | four vertex polynomials suffice | CONT | zero exclusion: roots move continuously and cannot cross the axis unless the value set meets 0; Hermite–Biehler interlacing; Nyquist winding count (TOP) | — | Routh 1877; Hurwitz 1895; Nyquist 1932; Kharitonov 1978 | [memory] |
| 135 | BE | excess demand z(p)=0 has a solution; finiteness of equilibria | exists; generically finite | TOP | Brouwer/Kakutani forces the zero; uniqueness needs POS (gross substitutes); regularity is generic only (Sard) | vanishing forced by topology | Arrow–Debreu 1954; Debreu 1970 | [memory] |
| 136 | BE | every k×k minor of a code generator / frame with a prescribed zero pattern | nonzero ⇔ Hall-type inequalities on the pattern | INT | Reed–Solomon: Vandermonde product formula; GM-MDS: specified determinant ≢0 iff a combinatorial inequality holds (saturation-type statement); full-spark frames from Chebotarev | nonzero ⇔ inequality; theorem | Alexeev–Cahill–Mixon 2012; Lovett 2018; Yildiz–Hassibi 2018 | [memory] |

## (a) Method × field (primary method)

| Method | NT | AN | PC | PH | CL | GT | BE | Σ |
|---|---|---|---|---|---|---|---|---|
| POS | 11 | 4 | 3 | 4 | · | 4 | 1 | 27 |
| INT | 6 | · | 1 | · | 3 | · | 1 | 11 |
| GAL | 3 | · | · | · | · | · | · | 3 |
| UNC | 4 | 11 | 1 | 1 | · | · | · | 17 |
| DOM | 6 | · | 2 | 1 | 1 | 1 | · | 11 |
| ANTI | 1 | · | 7 | 1 | 1 | · | · | 10 |
| TOP | · | 1 | · | 1 | · | 3 | 1 | 6 |
| MODEL | 1 | · | 3 | · | 1 | · | · | 5 |
| CONT | · | · | 4 | 1 | 1 | 2 | 1 | 9 |
| SYM-ZERO | 4 | · | 1 | 2 | 1 | · | 4 | 12 |
| PROP | 7 | · | · | 1 | 1 | 1 | 2 | 12 |
| OPEN | 3 | · | 3 | 1 | 5 | 1 | · | 13 |
| Σ | 46 | 16 | 25 | 13 | 14 | 12 | 10 | 136 |

Tag counts: [memory] 113, [abstract] 22, [read text] 1.

Empty cells: POS×CL, INT×AN, INT×PH, INT×GT, GAL×AN, GAL×PC, GAL×PH, GAL×CL, GAL×GT, GAL×BE, UNC×CL, UNC×GT, UNC×BE, DOM×AN, DOM×BE, ANTI×AN, ANTI×GT, ANTI×BE, TOP×NT, TOP×PC, TOP×CL, MODEL×AN, MODEL×PH, MODEL×GT, MODEL×BE, CONT×NT, CONT×AN, SYM-ZERO×AN, SYM-ZERO×GT, PROP×AN, PROP×PC, OPEN×AN, OPEN×BE.

Secondary methods (not counted above): INT 7, GAL 3, UNC 1, CONT 1, POS 3, DOM 1, TOP 1.

Reading of the empty cells:
- GAL occurs only in number theory (and once as a secondary in combinatorics, Burnside). Every other field lacks a group acting on the *specified point* with algebraic values.
- TOP never excludes a zero; in every row it forces one (hairy ball, index, nodal sets, equilibrium). Topology is a source of mandatory vanishing, and enters non-vanishing proofs only through integrality of an index (INT) or through a positive theory behind a spectral sequence (POS).
- MODEL is absent from analysis, physics, geometry and the applied fields: exhibiting an object is a combinatorial act.
- ANTI is absent from analysis, geometry and the applied fields, and in every row it yields a probability, never a specified instance.
- PROP in number theory is concentrated in central values and exceptional sets; the same rows have OPEN as their specified-point status.


## (b) "No accidental zeros"

**Theorem** (every zero has a named structural cause):

| Field | Theorem | Cause of every zero |
|---|---|---|
| Vanishing sums of roots of unity | Mann 1965, Conway–Jones 1976, Lam–Leung 2000 | Z-combination of rotated regular p-gons |
| Fourier minors, prime order | Chebotarev 1926 | none exist; composite order: subgroups |
| Linear recurrences, infinite zero sets | Skolem–Mahler–Lech | ratio of two roots is a root of unity |
| S-unit sums | Evertse–Schlickewei–Schmidt | vanishing subsum |
| Linear forms in logarithms | Baker | Q-linear dependence of the logs |
| Quadratic forms over Q | Hasse–Minkowski | local obstruction |
| Ternary forms, large n | Duke–Schulze-Pillot | local obstruction or spinor exception (theta lift) |
| Lacunary modular forms, weight ≥2 | Serre | CM |
| Littlewood–Richardson | Knutson–Tao saturation | a Horn inequality fails |
| Sumset growth | Kneser | a coset stabiliser |
| Concentration of signed sums | Tao–Vu, Nguyen–Vu inverse Littlewood–Offord | coefficients in a low-rank progression |
| Singular ±1 matrices | Tikhomirov; Jain–Sah–Sawhney | two equal rows or columns, up to (1+o(1)) in probability |
| Knot Floer homology at the genus | Ozsváth–Szabó, Ni | none exist |
| ADM mass | Schoen–Yau, Witten | flat space |
| Robust perfect adaptation | Francis–Wonham; Hirono–Gupta–Khammash | embedded integrator |
| Absolute concentration robustness | Shinar–Feinberg | network deficiency structure |
| GM-MDS minors | Lovett; Yildiz–Hassibi | a Hall-type inequality fails |
| Small Mahler measure | Kronecker | cyclotomic |

**Heuristic** (believed, unproved): Chowla L(1/2,χ_d)≠0; Lehmer τ(n)≠0; simple zeros of ζ; Schanuel (zero-testing of constants); naturalness in physics; faithfulness in causal inference; Goldbach r(N)>0; central zeros of Artin L-functions all forced by root number; BSD as "every central zero beyond the forced one is a rational point".

**False** (accidental zeros exhibited):

| Field | The zero | What explains it, if anything |
|---|---|---|
| Quadratic L-functions over F_q(t) | L(1/2,χ)=0 for infinitely many χ (Li 2018) | Frobenius eigenvalue √q from supersingular factors |
| a_p of non-CM elliptic curves | infinitely many supersingular p (Elkies) | symmetry exists only after reduction mod p |
| Kloosterman sums over F_{2^m}, F_{3^m} | Kloosterman zeros | none; disappear for p>3 |
| Linear recurrences | finitely many sporadic zeros | none; not known computable |
| Kronecker coefficients | g=0 inside the stretched-positive cone | none |
| Character table of S_n | zeros beyond Murnaghan–Nakayama's structural ones | none; C=P-complete to decide |
| Unique continuation | Pliś, Miller; Meshkov for Landis | roughness of coefficients; complex potential |
| Embedded eigenvalues | Wigner–von Neumann potential sin(2r)/r | resonance exactly at the borderline decay |
| Level crossings | square box 1²+7²=5²+5² | arithmetic coincidence, r_2(50)=12 |
| Jones polynomial of links | non-trivial links with trivial Jones | none known |
| Alexander polynomial | coefficient at the Seifert genus can be 0 | cancellation in a signed count; the rank does not vanish |
| Cubic Diophantine equations | Selmer's cubic; Skorobogatov's surface | Brauer–Manin, then nothing |
| Supergravity amplitudes | enhanced cancellations | none known |
| Conical intersections | same-symmetry accidental intersections | codimension count allows them |
| Faithfulness | near-cancelling paths of non-negligible volume | none |

**What makes the difference.** Where the principle is a theorem, three things hold together: (1) the quantity lives in a rigid algebraic object with few relations (Z[ζ_p], a lattice polytope with integral vertices, a p-adic analytic function, a linear system with a parameter family); (2) the statement is about a family closed under a group or under perturbation, so a zero must persist along an orbit, and a persisting zero is an identity; (3) the object has finite complexity, so "persisting" is checkable (degree, order, rank). Where it fails, the quantity is one member with no orbit of its own (an integer n, a single matrix, a single knot), or the family is not closed (Kronecker: stretching leaves the set of zeros), or the complexity budget is exactly exhausted (sin(2r)/r, Hölder coefficients, Royle's roots at 4). Accidental zeros appear at borderlines of a budget and at points fixed by every available group.

r(N) sits in the second class on every count: N has a trivial Galois orbit, the family {r(N)} is not closed under any operation that preserves "r=0", and the Fourier budget (Parseval) is exhausted with a log to spare on the wrong side.

## (c) From a proportion to a specified point

**Upgraded:**

| From | To | What did it |
|---|---|---|
| Almost all even N are p+q (Chudakov, van der Corput, Estermann 1937–38; the comparison is structural, not chronological) | every odd N≥7 is p+q+r | one more variable: sup-norm on minor arcs times Parseval (DOM) |
| Log-averaged two-point Chowla (Tao 2015: average over scales) | ordinary two-point at every scale X | OpenAI 2026-09-24 determinant framework, bound O(X/(log X)^c) |
| Zero-density estimates (almost all zeros near the line) | RH, GRH for Dirichlet L | Alpöge–Claude: positivity (Landau) + divisibility-versus-size |
| Genus representation (average over classes, Siegel–Weil) | a specified ternary form, n large | power saving on the cuspidal coefficient (Iwaniec, Duke) |
| Genus representation | a specified form | class number one: the average has one term |
| Non-vanishing on average over a Galois orbit of characters | every character of large conductor in the tower | Galois equivariance of algebraic L-values: all-or-nothing on orbits |
| Stretched LR coefficient positive | the coefficient itself | hive polytope has an integral vertex (saturation) |
| Jones polynomial (signed, cannot detect for links) | Khovanov homology detects the unknot | categorification + spectral sequence to a theory with a positivity source (taut foliations) |
| Lefschetz number bounds fixed points by χ | Arnold bound Σb_k | Floer homology: rank in place of signed count |
| Unique continuation for analytic coefficients | Lipschitz coefficients, L^{n/2} potentials | Carleman weights |
| Sufficiently large odd N | every odd N≥7 | explicit constants + finite verification (Helfgott) |
| Universality on a finite test set {1,…,290} | every n | escalation lattice + DOM for quaternaries |
| Expected value positive | a specified outcome avoids all bad events | local lemma, bounded dependence |
| Rank-0 for 50% of twists by mollifiers | even-parity Goldfeld: the full half allowed by root number | Selmer-group distribution and p-converse; no mollifier |

**Stuck at a proportion, with the stated reason:**

| Result | Ceiling | Reason |
|---|---|---|
| L(1/2,χ) mod q: 5/13; quadratic family: 7/8 | <1 | mollifier length θ<1/2; Čech–Matomäki 2025: the known mollifiers are optimal in their classes, so the method itself is saturated |
| L(1/2,f) in weight/level families | 50% | passing 50% with a positive lower bound excludes Landau–Siegel zeros; parity-type wall |
| Sieve lower bounds for primes in a sifted set | P_2, or one of two alternatives | Selberg parity: the unmarked parity world of `x/rev/adversary.json` gives the same sieve data with zero primes |
| Simple zeros of ζ | 19/27 under RH | pair correlation is known only for restricted test functions |
| Goldbach exceptional set | X^{1/2+ε} with GRH (g(1/2)=1/2 in Pintz–Althöfer) | the bound is an L² statement in N: Σ_{N≤X}(r(N)−main)² ≪ X^{5/2+ε} in Λ-weighted form and each exception costs ≍X², so E ≪ X^{1/2+ε}; square-root barrier of the variance |
| Singular random matrices | probability, never a matrix | the method is ANTI over the ensemble |
| PIT | random point | a specified point is a circuit lower bound |
| Lang–Trotter, Lehmer | density 0 | Chebotarev gives density of the vanishing set, no pointwise information |
| Rohrlich-type theorems | all but finitely many | the finite set is where the orbit average is not yet dominant; ineffective constant |
| Turán power sums, Remez, Cartan | one good point per window / outside a small set | the method bounds the measure of smallness, by design |
| Transversality, identifiability, controllability | generic | Sard/Baire |
| Interlacing families | one unnamed member | averaging argument |

Pattern in the upgrades: an extra variable (DOM), a group making the statement all-or-nothing (GAL), a lattice/integrality fact (INT, saturation), or replacing a signed quantity by a rank (categorification). No upgrade on record was obtained by sharpening the proportion method itself.

## (d) Counts not known to be positive at a specified point

| Count | Average size | MODEL | POS as norm/square | INT | Why each fails |
|---|---|---|---|---|---|
| r(N)=#{p+q=N} | 𝔖(N)N/log²N | would be an explicit p(N) with N−p(N) prime; none | 1_P*1_P is not positive-definite (1_P*1_{−P} is, and that only bounds differences from above); no period formula | r(N)≥1 once nonzero: INT turns "nonzero" into "≥1", the wrong direction | below |
| Legendre: π((n+1)²)−π(n²) | n/log n | none | none | same | RH gives gaps ≪√p·log p; needed 2√p. One log short, as for r(N) |
| r_Q(n), Q ternary, n specified small or in a square class | n^{1/2±ε} | class-number model only for special Q | Waldspurger gives a square for the cusp part, not for r_Q | integrality used via Siegel's bound | effective version needs GRH for weight-2 newform L-functions as well as Dirichlet (Ono–Soundararajan); only the Dirichlet part is a theorem here |
| Kronecker g(λ,μ,ν) | exponential in typical ranges | none; positivity NP-hard | g=dim of an invariant space: a dimension, hence ≥0, with no positive formula | integer by definition | not saturated; no polytope |
| Plethysm a^λ_{d,n} | large | none | dimension | integer | same |
| Number of Hadamard matrices of order 4k | astronomically large where known | constructions for special k only | none | — | no uniform construction |
| Solutions of 4/n=1/x+1/y+1/z, n specified | polylog on average | polynomial identities cover all n outside square classes mod 840 | none | — | no identity can cover a quadratic residue class (Schinzel) |
| Even minus odd Latin squares of even order n | — | signed, not a count | none | mod-p argument for n=p±1 only | no prime nearby in general |
| τ(n)≠0 (not a count; listed for contrast) | n^{11/2} | none | Petersson norm of a Poincaré series: ≢0 only in ranges | integrality + congruences exclude small odd values | weight fixed, no free parameter |

**What they share.** (1) The specified point has no orbit: no group moves N while preserving the question. (2) There is no free averaging variable left: the count is the value of a two-fold convolution, a single multiplicity, a single coefficient. (3) The analytic expression is main term plus an oscillating part that is controlled only in mean square, and the mean square is at least as large as the main term. (4) The count has no known description as a number of points of an object with an exhibited point (polytope vertex, class group identity, a matching). (5) Deciding positivity is in NP (a witness exists if it is positive), while every available proof technique goes through a signed expression, which is the GapP/C=P side of the complexity ledger.

**r(N): why non-negative terms give nothing.** r(N)=Σ_{p≤N} 1_P(N−p) has N/log N terms, each 0 or 1. Non-negativity gives r(N)≥0 and r(N)≥ any subsum; a positive lower bound needs one index p with N−p prime, which is the statement itself. The expected number of nonzero terms is 𝔖(N)N/log²N, so the nonzero terms are a fraction ≍1/log N of the index set. Three precise forms of the failure:

- *Deletion.* Removing from P the ≤C·N/log²N primes p with N−p prime changes the relative density of P by a factor 1−O(1/log N), preserves every local distribution statistic to that accuracy, and makes r(N)=0. Any argument whose hypotheses are stable under deleting a o(1) fraction of the primes cannot prove r(N)>0. For three primes the same deletion needs a positive fraction (the sharp threshold is relative density 5/8, Shao).
- *Parseval.* With Λ-weights the main term is 𝔖(N)·N and ∫_0^1 abs S(α)²dα = Σ_{n≤N}Λ(n)² ≈ N log N. The minor-arc mass exceeds the main term by log N. Size bounds cannot close it; the saving must come from the phase e(−Nα) against abs S(α)², i.e. from N itself. With three summands sup abs S on the minor arcs supplies the saving and Parseval absorbs the other two factors.
- *Sieve duality.* A lower-bound weight w≤1_P with Σ_p w(N−p)>0 does not exist within linear sieve data: the unmarked parity world carries the same data with r(N)=0 (Selberg; Farkas alternative: the dual certificate of infeasibility is that world).

**Sums of non-negative, possibly-zero terms that were shown positive, and the density each needs:**

| Tool | Conclusion | Density needed | Available: 1/log N |
|---|---|---|---|
| Pigeonhole / Cauchy–Davenport | every x is a+b | abs A+abs B>N, i.e. >1/2 each; sharp (A=[1,N/2)) | short by a factor (log N)/2 |
| Schnirelmann, Mann | every n is a sum of ≤h elements | σ>0 with h≈1/σ; two summands need σ≥1/2 | h≈log N directly; via σ(P+P)>0 a bounded h; Helfgott gives h=4 for even N; the step 4→2 is the problem |
| Kneser | A+B contains all large n in the right classes | lower densities summing to ≥1 | 0 |
| Dense subsets of primes (Li–Pan, Shao; Matomäki) | A+A+A ⊇ all large odd if relative density >5/8; A+A has positive density in N, never all | relative, positive | three summands yes; two summands: positive density only |
| Roth-type (Kelley–Meka, Bloom–Sisask, Raghavan 2026) | some solution of a translation-invariant equation | exp(−c(log N)^{1/9}), claimed exp(−c(log N)^{1/6}/loglog N) | satisfied with room; the conclusion has no specified point and fails for non-invariant equations (A=odd numbers, x+y=odd) |
| Sum-product in F_p (Bourgain–Katz–Tao, Glibichuk–Konyagin, Hart–Iosevich) | k-fold sum-products cover F_p; AA+AA=F_p | abs A>p^δ with k=k(δ); abs A>p^{3/4} for four variables | far below 1/log N; paid for with both ring operations and ≥4 variables |
| Quasirandom groups (Gowers) | ABC=G | abs A abs B abs C>abs G³/m, m the least non-trivial representation dimension | three factors and no small characters; Z/N has N one-dimensional characters |
| Infrared bound (Fröhlich–Simon–Spencer) | the k=0 mode is occupied | sum rule + pointwise bound on every other mode | needs a sharp upper bound on every competitor; sieve upper bounds for r(N') carry a factor ≥2 |

Density is not the scarce resource: 1/log N is enormous by the standards of Roth, sum-product and quasirandomness. The scarce resource is the third variable (or second operation, or non-abelian mixing) that turns an L² bound into a pointwise one. With two summands and one linear equation the pointwise count at N equals α²N + Σ_{θ≠0} f̂(θ)²e(−Nθ), the general bound for the sum is Parseval αN, and the ratio is 1/α=log N.

## (e) Loose resemblances

1. [灵感] **Vanishing theorem instead of a bound.** Kawamata–Shokurov does not bound the higher cohomology; it deletes it, and the alternating sum becomes one unsigned term. In the explicit formula for r(N) the zero-sum is bounded (GRH) and never deleted. A Goldbach analogue would be a setting where the zero-sum term is identically 0 for a reason of positivity, with r(N) equal to the Euler characteristic.
2. [灵感] **Signed count versus rank.** Alexander coefficient at the genus can cancel; HFK cannot. Lefschetz number versus Floer rank. Jones versus Khovanov. r(N) is an unsigned count whose only analytic expression is signed. Every upgrade of this kind passed through a chain complex whose homology has the unsigned count as rank and whose differential explains the cancellation in the signed formula.
3. [灵感] **Sum rule plus bounds on all competitors.** Infrared bounds prove the specified mode is occupied by bounding every other mode and using an exact total. For Goldbach the total Σ_{N'≤X} r(N') is exact and upper-bound sieves bound each r(N'), with constant 2 (Selberg) to 4. The parity world shows constant 2 is attained by the sieve data, so the pattern closes only with a competitor bound of constant 1+o(1) on a set of N' that leaves N as the only place for the remainder.
4. [灵感] **Two-point Chowla with a moving shift.** The OpenAI theorem covers fixed non-proportional affine forms. The pair (n, N−n) with N=X is non-proportional with a shift that grows with the scale. Σ_{n<N}λ(n)λ(N−n)=o(N) is the Liouville sibling of r(N) and is the statement that the standard adversary's sign cannot align at the specified N. Whether the determinant framework tolerates h≍X is the first question to put to the manuscript.
5. [灵感] **One log, twice.** After RH: Legendre needs gaps <2√p and gets √p·log p. After GRH: r(N) needs minor-arc mass <N and gets N log N. Both are the same Parseval-versus-pointwise deficit; both are specified-point statements whose averaged forms are theorems.
6. [灵感] **Saturation for the prime monoid.** "kN is a sum of 2k primes for some k≥2" is a theorem (three primes). Goldbach is the k=1 case of a saturation statement. Knutson–Tao proved saturation by finding a polytope with an integral vertex; Kronecker coefficients show saturation is not automatic. No polytope is known whose lattice points are Goldbach representations.
7. [灵感] **Galois orbit of the specified point.** Rohrlich's mechanism needs the point to have conjugates. An integer N has none. In a number field K the count r_K(ν) is constant on Galois orbits of ν, and in a tower the orbits grow. An exceptional-set bound that is smaller than one orbit would force zero exceptions in that layer.
8. [灵感] **Isolation.** Mulmuley–Vazirani–Vazirani prevent cancellation by making one term strictly dominant through random weights. A weighted r_w(N)=Σ w(p)w(N−p) with generic w is ≠0 iff r(N)>0; the content is again PIT at a structured point, and VP≠VNP says structured points can be hard for a reason.
9. [灵感] **Budget borderlines.** Accidental zeros in analysis appear exactly where a growth or regularity budget is exhausted (sin(2r)/r, Hölder coefficients, planar chromatic roots at 4). For r(N) the budget is exhausted by one log. The four-colour theorem is the precedent for a specified point that analytic continuation cannot reach (zeros accumulate at it) and a combinatorial MODEL does.
10. [灵感] **Turán windows.** A sum of n oscillating terms is not small at one of any n consecutive exponents. In the explicit formula the number of terms is the number of zeros up to height T; the window this yields in N is the known short-interval result for Goldbach numbers. A Turán-type theorem in which the window has length 1 exists only when the frequencies are Q-linearly independent in a quantified way (Baker), which for zeros of L-functions is the linear independence conjecture.
