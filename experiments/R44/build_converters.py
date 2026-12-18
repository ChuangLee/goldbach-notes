#!/usr/bin/env python3
# R44: database of resolved barriers. Writes converters.jsonl and converters.md next to this file.
import json, os, collections

CL = {
 "S": "symmetry_or_eigenstructure", "F": "frobenius_or_extra_endomorphism", "D": "derivative_or_differential",
 "M": "monotone_quantity_or_entropy", "I": "induction_on_scales", "P": "polynomial_or_rank_method",
 "R": "interlacing_or_real_rootedness", "H": "independence_or_hypercontractivity",
 "E": "exact_identity_or_magic_function", "T": "transference_to_model", "B": "new_bilinear_structure",
 "G": "rigidity_of_measures", "C": "computer_exhaustion", "O": "other",
}
ROWS = []
def R(case, field, year, who, barrier, stall, mech, cls, need, gb, why, src="memory", c=None):
    ROWS.append(dict(case=case, field=field, year=year, who=who, barrier=barrier, stall_ratio=stall,
                     mechanism=mech, mechanism_class=CL[cls], needed_structure=need,
                     does_goldbach_have_it=f"{gb}: {why}", source=src, structureless=bool(c), c_note=c))

A = "analytic number theory"; AG = "arithmetic geometry"; AC = "additive combinatorics"; CO = "combinatorics"
HA = "harmonic analysis"; DY = "homogeneous dynamics"; TCS = "theoretical computer science"; PDE = "PDE"
PR = "probability"; SP = "spectral theory"; GE = "geometry"

# ---------------- arithmetic geometry / automorphic ----------------
R("Weil conjectures (RH over finite fields)", AG, 1974, "Deligne",
  "Weil's 1948 proof covered curves and abelian varieties; higher dimensions waited on the standard conjectures (a positivity statement nobody could prove).", None,
  "Frobenius acts on l-adic cohomology; Rankin's squaring trick applied to even tensor powers in a Lefschetz pencil with big monodromy forces the weights.",
  "F", "A Frobenius endomorphism with a Lefschetz trace formula, and a family in which tensor powers stay within the same class of objects.",
  "no", "integers carry no Frobenius and no tensor-power family")
R("Stepanov-Bombieri elementary RH for curves", AG, 1973, "Stepanov 1969; Bombieri 1973",
  "The square-root bound for point counts on curves was reachable only through Weil's intersection theory on the surface C x C.", None,
  "Build an auxiliary polynomial vanishing to high order at every rational point using x^q = x; its degree bounds the count.",
  "P", "The identity x^q = x on rational points, which lets a low-degree polynomial vanish to high order everywhere.",
  "no", "no identity like x^q=x singles out primes")
R("Ramanujan-Petersson for holomorphic forms", "automorphic forms", 1974, "Deligne (via Eichler-Shimura, Kuga-Sato)",
  "Rankin-Selberg (1939) gave tau(p) << p^{11/2+3/10}; analytic methods saved 2/5 of the gap between Hecke's bound and the truth.", 0.4,
  "Realise the Hecke eigenvalue as a Frobenius trace on the cohomology of a Kuga-Sato variety and apply the Weil conjectures.",
  "F", "The coefficients must be Frobenius traces of a geometric object.",
  "no", "prime indicator is not a Frobenius trace of anything known")
R("Mordell conjecture", AG, 1983, "Faltings",
  "Thue-Siegel-Roth approximation gave finiteness of integral points only; rational points on genus >= 2 curves had no method.", None,
  "Finiteness of isogeny classes of abelian varieties via the Faltings height and Frobenius traces, then Parshin's trick to pass from Shafarevich to Mordell.",
  "F", "Each solution produces an abelian variety whose Galois representation is pinned down by finitely many Frobenius traces.",
  "no", "a Goldbach pair produces no Galois representation")
R("Mordell-Lang", AG, 1991, "Vojta; Faltings 1991-94; Hrushovski 1996 (function fields, model theory)",
  "Faltings 1983 handled curves; subvarieties of abelian varieties needed a higher-dimensional Diophantine approximation.", None,
  "Vojta's auxiliary section of small height on a product with high vanishing index, Thue-Siegel style.",
  "P", "An ambient group variety with a height pairing so two far-apart solutions constrain an auxiliary section.",
  "no", "no quadratic height separating Goldbach representations")
R("Fermat / modularity of semistable elliptic curves", AG, 1995, "Wiles; Taylor-Wiles (full modularity: Breuil-Conrad-Diamond-Taylor 2001)",
  "Kummer's cyclotomic method stalls at irregular primes; after Frey-Ribet the problem was modularity, and no method proved a non-CM Galois representation modular.", None,
  "R = T: identify a deformation ring with a Hecke algebra by patching auxiliary levels, starting from Langlands-Tunnell at p = 3.",
  "F", "A Galois representation attached to a hypothetical solution, plus a residual case already known modular.",
  "no", "additive problem attaches no representation to a counterexample")
R("Serre's modularity conjecture", AG, 2008, "Khare-Wintenberger (with Kisin)",
  "Modularity lifting needed a modular residual representation to start from; for general mod p representations there was none.", None,
  "Induction on the prime and the level: lift to a compatible system, switch primes, and descend to a base case with no representations at all.",
  "F", "Compatible systems of Galois representations in which one may change the prime.",
  "no", "no compatible system indexed by auxiliary primes")
R("Sato-Tate", AG, 2008, "Clozel, Harris, Shepherd-Barron, Taylor; BLGHT 2011; Newton-Thorne 2019-21 (symmetric power functoriality)",
  "Equidistribution needs analytic continuation of every symmetric power L-function; functoriality reached only Sym^4 (Kim-Shahidi).", None,
  "Potential automorphy: modularity lifting on unitary groups along the Dwork family gives meromorphy of all symmetric powers over a larger field.",
  "F", "A motive whose tensor powers are again Galois representations accessible to lifting.",
  "no", "no L-function family whose nonvanishing is equivalent to Goldbach")
R("Fundamental lemma", "automorphic forms", 2008, "Ngo Bao Chau (Waldspurger's reduction to function fields)",
  "Orbital integral identities were checked group by group (Labesse-Langlands, Kottwitz, Waldspurger) with no uniform argument.", None,
  "Waldspurger transfers p-adic fields to F_q((t)); there the orbital integrals count points on Hitchin fibres and the decomposition theorem with Frobenius weights gives the identity.",
  "F", "The quantity must be a point count on a fibration over a function field.",
  "no", "representation counts r(N) are not known point counts")
R("Perfectoid tilting (weight-monodromy cases)", AG, 2011, "Scholze",
  "Weight-monodromy was known in equal characteristic (Deligne) and blocked in mixed characteristic where Frobenius is absent.", None,
  "Tilting: a perfectoid space in characteristic 0 has the same etale site as one in characteristic p, where Deligne's theorem applies.",
  "T", "A tower of ramified extensions whose limit is perfectoid, giving an exact dictionary to characteristic p.",
  "no", "no tilt of Z preserving additive prime structure is known")
R("Birch-Swinnerton-Dyer for analytic rank <= 1", AG, 1989, "Gross-Zagier 1986; Kolyvagin 1989",
  "Before 1977 not a single curve had a provably finite Tate-Shafarevich group; descent bounds rank only curve by curve.", None,
  "Gross-Zagier formula equates L'(E,1) with the height of a Heegner point; Kolyvagin's Euler system of Heegner points bounds the Selmer group.",
  "E", "A supply of explicit algebraic points (CM points) with a norm-compatible structure and an exact height formula.",
  "no", "no explicit formula producing a Goldbach representation")
R("Average rank of elliptic curves bounded", AG, 2010, "Bhargava-Shankar",
  "Bounded average rank was known only under GRH plus BSD (Brumer 2.3, Heath-Brown 2).", None,
  "Count Selmer elements as integral orbits of a coregular representation by geometry of numbers with a sieve at infinity of primes.",
  "S", "A group representation whose orbits parametrise the arithmetic objects and whose invariant ring is free.",
  "no", "Goldbach pairs are not orbits of a group representation",
  "https://arxiv.org/abs/1006.1002")
R("Catalan's conjecture", "Diophantine equations", 2002, "Mihailescu",
  "Tijdeman's Baker-method bound (1976) was effective but the computational gap could not be closed.", None,
  "Galois module structure of cyclotomic units and class groups (Stickelberger, Thaine) excludes solutions without computation.",
  "S", "The equation factors in a cyclotomic field with a large abelian Galois group acting.",
  "no", "p1+p2=N does not factor in any number field")
R("Linear forms in logarithms", "transcendence", 1966, "Baker",
  "Gelfond-Schneider handled two logarithms; class number one and effective Thue needed three or more.", None,
  "Auxiliary function in several variables with high-order vanishing at many points, extrapolated by interpolation.",
  "P", "Numbers that are values of an analytic function satisfying an algebraic addition law.",
  "no", "primes are not values of a function with addition law")
R("Ax-Schanuel (exp 1971; j 2016; Shimura 2019; variations of Hodge structure 2019)", "transcendence / Hodge theory", 2019,
  "Ax; Pila-Tsimerman; Mok-Pila-Tsimerman; Bakker-Tsimerman",
  "Numerical Schanuel is out of reach; even the functional version beyond exp lacked a method for 45 years.", None,
  "Differential algebra for exp; for period maps, o-minimal volume growth against algebraic degree.",
  "D", "The function satisfies an algebraic differential equation, so transcendence becomes a statement about differential fields.",
  "no", "integers carry no nontrivial derivation",
  "https://arxiv.org/abs/1711.02189")
R("Andre-Oort", AG, 2021, "Pila 2011 (modular curves products); Tsimerman 2015 (A_g); Pila-Shankar-Tsimerman with Esnault-Groechenig 2021 (all Shimura varieties)",
  "Edixhoven-Klingler-Yafaev needed GRH to make Galois orbits of special points large.", None,
  "Pila-Wilkie counting of rational points on o-minimal definable sets played against Galois-orbit lower bounds from height bounds (averaged Colmez, then p-adic Hodge theory).",
  "P", "A transcendental uniformisation definable in an o-minimal structure, plus polynomial lower bounds for Galois orbits.",
  "no", "no definable uniformisation whose rational points are Goldbach pairs",
  "https://arxiv.org/abs/2109.08788")
R("Uniform Mordell", AG, 2021, "Dimitrov-Gao-Habegger; Kuhne",
  "Vojta's count of rational points depended on the height of the curve.", None,
  "A height inequality on the universal family from non-degeneracy of the Betti map, plus equidistribution of small points in families.",
  "O", "A family over a moduli space with a uniform comparison between Neron-Tate and Weil heights.",
  "no", "no moduli family over which Goldbach varies algebraically",
  "https://arxiv.org/abs/2001.10276")
R("Geometric Langlands (unramified, characteristic 0)", "geometric representation theory", 2024,
  "Gaitsgory, Raskin, with Arinkin, Beraldo, Campbell, Chen, Faergeman, Lin, Rozenblyum",
  "The categorical equivalence was formulated around 2000-2012 and proved only for GL_n pieces; no functor was known to be an equivalence for general G.", None,
  "Show the Whittaker/Poincare coefficient functor is fully faithful and conservative via Kac-Moody localisation and an ambidexterity theorem.",
  "S", "A Hecke action whose joint spectrum is the stack of local systems.",
  "no", "no Hecke spectrum decomposes the Goldbach counting function",
  "https://arxiv.org/abs/2405.03599")
R("Milnor and Bloch-Kato conjectures", "motivic cohomology", 2011, "Voevodsky; Rost",
  "Merkurjev-Suslin reached degree 2; higher degrees had no cohomology theory with the right operations.", None,
  "Construct motivic cohomology with Steenrod operations and use norm varieties to run an induction on degree.",
  "O", "A cohomology theory with power operations on the objects of interest.",
  "no", "no cohomology theory in which primes are classes")
R("Log-concavity of matroid invariants (Heron-Rota-Welsh)", CO, 2015, "Huh 2012 (realisable); Adiprasito-Huh-Katz 2015",
  "Hodge index gave log-concavity only for matroids realised by a variety; general matroids have no variety.", None,
  "Build a combinatorial Chow ring and prove hard Lefschetz and Hodge-Riemann relations by induction through flips, with no geometry.",
  "R", "A graded ring with Poincare duality on which a Hodge-Riemann signature can be propagated by local moves.",
  "no", "no graded ring with signature attached to prime sums",
  "https://arxiv.org/abs/1511.02888",
  "The variety that Hodge theory needs does not exist for a general matroid. The positivity was rebuilt on a purely combinatorial ring and carried from a trivial case by an induction over local modifications.")

# ---------------- geometry / PDE ----------------
R("Poincare and geometrisation", GE, 2003, "Perelman (Hamilton's programme)",
  "Hamilton's Ricci flow stalled at singularities: no control of collapsing and no exclusion of the cigar soliton.", None,
  "Monotone W-entropy and reduced volume give kappa-noncollapsing, which classifies singularity models and permits surgery.",
  "M", "A flow on the object that is the gradient of a functional.",
  "no", "no flow on integer sets with a monotone functional")
R("Bieberbach conjecture", "complex analysis", 1984, "de Branges",
  "Coefficients were settled one at a time up to n = 6; asymptotic results (Hayman) left the middle range.", None,
  "Along the Loewner flow a weighted sum of logarithmic coefficients is monotone, by the Askey-Gasper positivity of Jacobi polynomial sums.",
  "M", "A flow deforming every object to the extremal one, with a positivity inequality making a functional monotone.",
  "no", "no deformation of N toward an extremal case")
R("Nash C^1 embedding and the h-principle", GE, 1954, "Nash; Kuiper; Gromov 1970s",
  "Rigidity theorems for C^2 isometric embeddings suggested short maps could not be made isometric.", None,
  "Add oscillations at geometrically increasing frequencies, each stage correcting the metric error left by the last.",
  "I", "An underdetermined relation whose convex hull contains the target, so high-frequency corrections converge.",
  "no", "Goldbach is not an underdetermined differential relation")
R("Onsager conjecture (flexible side)", PDE, 2016, "Isett; Buckmaster-De Lellis-Szekelyhidi-Vicol 2017",
  "Convex integration for Euler stalled at Holder exponent 1/5 against the conjectured 1/3.", 0.6,
  "Mikado flows that do not interact, with a gluing step that localises the Reynolds stress in time.",
  "I", "Building blocks that are exact stationary solutions with disjoint supports.",
  "no", "no convex-integration freedom in an exact counting problem",
  "https://arxiv.org/abs/1608.08301")
R("Navier-Stokes non-uniqueness of weak solutions", PDE, 2017, "Buckmaster-Vicol",
  "The dissipative term dominated convex integration building blocks, so the Euler schemes did not transfer.", None,
  "Intermittent Beltrami flows concentrate on small sets so the Laplacian is perturbative in L^2-based spaces.",
  "I", "Scaling in which concentration lowers the cost of the obstructing term.",
  "no", "no scaling freedom in the prime indicator",
  "https://arxiv.org/abs/1709.10033")
R("KAM theorem", "dynamical systems", 1963, "Kolmogorov 1954; Arnold; Moser",
  "Small divisors make perturbation series diverge (Poincare); invariant tori were expected to be destroyed.", None,
  "Newton iteration with quadratic convergence outruns the loss from small divisors on Diophantine frequencies.",
  "I", "A Diophantine condition bounding the divisors and a quadratically convergent correction scheme.",
  "no", "no Newton scheme whose fixed point is a prime pair")
R("Regularity structures (KPZ and singular SPDE)", PDE, 2013, "Hairer",
  "Products of distributions in KPZ and Phi^4_3 were undefined; solutions existed only through the Cole-Hopf trick.", None,
  "Local expansions against a model of renormalised stochastic objects, solved scale by scale.",
  "I", "Subcriticality: nonlinear terms become smaller at small scales.",
  "no", "Goldbach has no subcritical scaling")
R("Kato square root problem", HA, 2001, "Auscher, Hofmann, Lacey, McIntosh, Tchamitchian",
  "Dimension 1 fell in 1982 (Coifman-McIntosh-Meyer); higher dimensions lacked a testing criterion for non-smooth coefficients.", None,
  "A T(b) argument with test functions adapted to the operator and a stopping-time Carleson measure estimate.",
  "I", "Ellipticity giving off-diagonal decay at every scale.",
  "no", "no elliptic operator encodes prime pairs")
R("Carleson's theorem", HA, 1966, "Carleson; Fefferman 1973; Lacey-Thiele 2000",
  "Kolmogorov's L^1 counterexample left L^2 open; Littlewood-Paley methods fail because the maximal operator is modulation invariant.", None,
  "Decompose into wave packets organised by trees in the time-frequency plane so the modulation symmetry is respected.",
  "S", "An operator with a symmetry group larger than the tools previously respected; the fix is to decompose equivariantly.",
  "partially", "Goldbach sum is modulation covariant; minor arcs remain")
R("Four colour theorem", CO, 1976, "Appel-Haken; Robertson-Sanders-Seymour-Thomas 1997; Gonthier 2005 (Coq)",
  "Kempe chains prove five colours; reducibility arguments for four exploded in cases.", None,
  "Discharging produces an unavoidable set of 1,936 (later 633) reducible configurations checked by machine.",
  "C", "Local reducibility: a finite list of configurations covers every instance.",
  "no", "no finite reducible set; N is unbounded")
R("Kepler conjecture", GE, 1998, "Hales (Ferguson); Flyspeck 2014",
  "Local density bounds (Rogers 0.7797) cannot reach 0.7405 because local optima are not global.", None,
  "A score function making the problem a finite nonlinear optimisation, settled by interval arithmetic and about 10^5 linear programs.",
  "C", "A local-to-global decomposition reducing to finitely many compact cases.",
  "no", "no compactness; each N is a separate case")
R("Chromatic number of the plane >= 5", CO, 2018, "de Grey; Polymath16",
  "The bounds 4 and 7 stood from 1950; no hand construction beat the Moser spindle.", None,
  "Assemble a 1,581-vertex unit-distance graph from spindles and verify by SAT that it is not 4-colourable.",
  "C", "A finite witness exists.",
  "no", "a proof of Goldbach has no finite witness",
  "https://arxiv.org/abs/1804.02385")
R("Mertens conjecture disproved", A, 1985, "Odlyzko-te Riele",
  "|M(x)| < sqrt(x) held for all computed x and implied RH; analytic arguments could not decide it.", None,
  "Lattice basis reduction finds a height where many zeta-zero phases align, giving limsup M(x)/sqrt(x) > 1.06.",
  "C", "The statement depends on simultaneous Diophantine approximation of finitely many computable numbers.",
  "no", "Goldbach failure would need a single N, not phases")

# ---------------- sieve / primes ----------------
R("Elementary proof of the prime number theorem", A, 1948, "Selberg; Erdos",
  "Chebyshev's method gives the order of pi(x) and no asymptotic; it was believed that zeros of zeta on Re s = 1 were unavoidable.", None,
  "Selberg's symmetry formula for Lambda*log + Lambda*Lambda, then a Tauberian averaging argument.",
  "E", "A convolution identity whose main term is computable by elementary means.",
  "partially", "identity exists but is blind to parity of factor count", "memory",
  "The only input is the ring structure of Dirichlet convolution on the integers. The identity is parity-symmetric, which is why it gives primes plus products of two primes together and needs a second argument to separate them.")
R("Vinogradov three primes (GRH removed)", A, 1937, "Vinogradov",
  "Hardy-Littlewood 1923 needed GRH to bound exponential sums over primes on minor arcs.", None,
  "Decompose the sum over primes into Type I and Type II bilinear sums and bound Type II by Cauchy-Schwarz.",
  "B", "Three summands, so one sup-norm bound and two L^2 norms suffice.",
  "yes", "used; binary case lacks the spare summand")
R("Vaughan and Heath-Brown identities", A, 1977, "Vaughan 1977; Heath-Brown 1982",
  "Vinogradov's combinatorial sieve decomposition was intricate and lossy; zero-density routes needed zeta information.", None,
  "An exact identity writing Lambda as a short sum of Type I and Type II convolutions.",
  "E", "Lambda = mu * log, so truncations telescope exactly.",
  "yes", "used everywhere; delivers bilinear forms only to square-root range")
R("Large sieve", A, 1965, "Linnik 1941; Renyi; Roth; Bombieri 1965; Montgomery-Vaughan 1973 (sharp constant)",
  "Sieving by many residue classes per prime was outside the small sieve; individual character sums need GRH.", None,
  "Near-orthogonality of additive characters at well-spaced points; the dual operator norm is N + Q^2.",
  "S", "Well-spaced frequencies, so a Gram matrix is near diagonal.",
  "yes", "used; the Q^2 term is the source of level 1/2")
R("Bombieri-Vinogradov", A, 1965, "Bombieri; A. I. Vinogradov",
  "Siegel-Walfisz covers moduli up to a power of log; Barban reached level 3/8 on average.", 0.375,
  "Large sieve for characters applied to a bilinear decomposition of Lambda gives GRH on average up to level 1/2.",
  "B", "Bilinear structure of Lambda and orthogonality of characters.",
  "yes", "used; it is the half-barrier itself")
R("Chen's theorem p + P2", A, 1973, "Chen Jingrun",
  "With level 1/2 the weighted linear sieve gives N = p + P3; removing products of three primes is beyond the lower-bound sieve.", None,
  "Switching: count the unwanted N - p = p1 p2 p3 by an upper-bound sieve applied to the other variable.",
  "O", "The exceptional terms are themselves a sifted set of a different sequence.",
  "yes", "this is Goldbach; parity stops it at P2", "memory",
  "No new arithmetic information entered beyond Bombieri-Vinogradov. The gain came from reversing which variable is sieved, an operation the sieve axioms do not see.")
R("Goldbach exceptional set power saving", A, 1975, "Montgomery-Vaughan; Pintz (exponent 0.72)",
  "Vinogradov-type arguments gave an exceptional set x/(log x)^A because of a possible Siegel zero.", None,
  "Enlarge the major arcs to a power of x and absorb the exceptional character using Deuring-Heilbronn repulsion.",
  "O", "At most one exceptional character, which repels all other zeros.",
  "yes", "this is Goldbach; gives almost-all, never all")
R("Primes x^2 + y^4", A, 1998, "Friedlander-Iwaniec",
  "The parity barrier: a sieve cannot produce primes in any sequence, and this one has density x^{3/4}.", None,
  "Bombieri's asymptotic sieve fed with a Type II estimate obtained from cancellation of Jacobi symbols over Gaussian integers.",
  "B", "The sequence is a norm form restricted to a thin set, so it factors in Z[i] and bilinear sums carry a genuine oscillating symbol.",
  "no", "N - p has no multiplicative parametrisation by a norm form")
R("Primes x^3 + 2y^3", A, 2001, "Heath-Brown; Heath-Brown-Moroz (general binary cubics); Maynard 2015 (incomplete norm forms)",
  "Parity barrier in a sequence of density x^{2/3}.", None,
  "Type II sums from the multiplicative structure of ideals in Q(2^{1/3}) with one coordinate set to zero.",
  "B", "A norm form of a number field with a missing coordinate.",
  "no", "same: no norm-form factorisation of N - p")
R("Level of distribution beyond 1/2 for fixed residue", A, 1986, "Fouvry-Iwaniec; Bombieri-Friedlander-Iwaniec; Maynard 2020; Lichtman 2023; Pascadi 2025",
  "Bombieri-Vinogradov stops at 1/2 because the large sieve is sharp.", 0.5,
  "Linnik's dispersion method turns the remainder into sums of Kloosterman sums, bounded by the Kuznetsov formula and Deshouillers-Iwaniec (Weil bound inside).",
  "S", "A fixed residue a and well-factorable weights, so the moduli can be split and the spectral theory of GL2 applies.",
  "partially", "Goldbach residue is N itself, as large as x")
R("Bounded gaps between primes (Zhang)", A, 2013, "Zhang Yitang; Polymath8a",
  "Goldston-Pintz-Yildirim needed level of distribution strictly above 1/2.", 0.5,
  "Restrict to smooth moduli, factor each modulus to run dispersion, and bound the resulting incomplete Kloosterman-type sums by Weil and Deligne (Birch-Bombieri).",
  "B", "Freedom to choose the moduli smooth, hence factorable at any point.",
  "partially", "smooth moduli available; parity still blocks the lower bound")
R("Small gaps via Selberg weights (GPY)", A, 2005, "Goldston-Pintz-Yildirim",
  "Bombieri-Davenport and successors proved gaps below a fixed fraction (0.2486) of the mean; no method gave o(log p).", None,
  "Selberg-type weights on k-tuples built from truncated higher von Mangoldt functions, optimised over k and the truncation.",
  "O", "A problem that only asks for two primes among k candidates.",
  "no", "Goldbach names the pair; cannot choose among k candidates", "memory",
  "The inputs were Bombieri-Vinogradov and the Selberg sieve, both decades old. The gain came from changing the weight's dimension so that the level 1/2 sits exactly on the threshold.")
R("Bounded gaps via multidimensional sieve (Maynard-Tao)", A, 2013, "Maynard; Tao; Polymath8b",
  "GPY with level exactly 1/2 gives gaps o(log p) and no more; Zhang needed level above 1/2.", 0.5,
  "Selberg weights depending on all k divisors separately; the variational ratio M_k grows like log k, so any positive level suffices.",
  "O", "A problem that tolerates not knowing which of k shifts are prime.",
  "no", "Goldbach needs both named numbers prime simultaneously",
  "https://arxiv.org/abs/1311.4600",
  "No new equidistribution was used; even level of distribution 0.01 gives bounded gaps. The barrier fell by enlarging the family of sieve weights, and the result still obeys parity because it never says which pair is prime.")
R("Artin's conjecture with at most two exceptions", A, 1986, "Heath-Brown (after Gupta-Murty)",
  "Hooley's proof needs GRH for Kummer fields; unconditionally no single integer was known to be a primitive root infinitely often.", None,
  "Chen-type sieve with Bombieri-Friedlander-Iwaniec level above 1/2 gives primes p with p - 1 = 2 P2 type shape, forcing one of any three candidates to work.",
  "B", "Acceptance of an unnamed exception: the statement holds for all but two unknown bases.",
  "partially", "Goldbach has no three-candidate formulation")
R("Ternary Goldbach for all odd N >= 7", A, 2013, "Helfgott; Platt (GRH verification to bounded height)",
  "Vinogradov's theorem held from e^{3100} down (Liu-Wang) while computation reached 10^{22}.", None,
  "Explicit minor-arc bounds with optimised smoothing and large sieve, plus numerical verification of GRH for small conductors and of binary Goldbach to 4*10^18.",
  "C", "An asymptotic theorem already in hand, so only constants separate it from the full statement.",
  "partially", "binary is verified to 4*10^18; no asymptotic theorem to meet",
  "https://arxiv.org/abs/1312.7748",
  "No new structure in the primes was found. Every constant in a 1937 argument was pushed until a finite computation met it.")
R("Primes with a missing digit", A, 2016, "Maynard",
  "The set has density x^{log 9/log 10 - 1}; this is a binary-type problem where the circle method normally loses by sqrt.", None,
  "The Fourier transform of the digit set is an explicit product with an L^1 norm far below square root, which pays for a binary circle method with Harman's sieve.",
  "E", "One of the two sets has an explicit product-form Fourier transform with small L^1 norm.",
  "no", "both Goldbach sets are primes; L^1 norm is sqrt(N)",
  "https://arxiv.org/abs/1604.01041")
R("Linear equations in primes of finite complexity", A, 2010, "Green-Tao; Green-Tao-Ziegler (inverse theorem, Mobius-nilsequences) 2012",
  "The circle method handles systems controlled by Fourier analysis (three or more variables per equation) and nothing nonlinear.", None,
  "Transfer to a pseudorandom majorant, control by Gowers norms, inverse theorem, and orthogonality of Mobius to nilsequences.",
  "T", "Every pair of linear forms independent, so the count is controlled by a Gowers norm.",
  "no", "p and N - p are dependent forms; complexity infinite")
R("Arithmetic progressions in primes", A, 2004, "Green-Tao",
  "Szemeredi needs positive density; primes have density zero and van der Corput's circle method stops at length 3.", None,
  "Relative Szemeredi: a set of positive relative density in a pseudorandom majorant has a dense model.",
  "T", "A translation-invariant pattern with at least two free parameters and a sieve majorant.",
  "partially", "majorant exists; pattern has one free parameter")
R("Large gaps between primes (Erdos-Rankin)", A, 2014, "Ford, Green, Konyagin, Tao; Maynard",
  "Rankin's 1938 bound improved only in the constant for 76 years.", None,
  "Use prime k-tuples in residue classes found by Maynard's sieve or Green-Tao, then hypergraph covering.",
  "T", "A covering problem where primes are used as a resource, so sieve output suffices.",
  "no", "Goldbach uses primes as targets, not as resources",
  "https://arxiv.org/abs/1412.5029")
R("Multiplicative functions in short intervals", A, 2015, "Matomaki-Radziwill",
  "Short-interval averages of Liouville were known for intervals x^{1/6+eps} for almost all x, limited by zero-density estimates.", None,
  "Restrict to integers with prime factors in chosen ranges, factor the Dirichlet polynomial accordingly (Ramare identity), and iterate mean-value bounds.",
  "B", "Typical integers have a prime factor in every long dyadic range, giving a factorisation for free.",
  "no", "primes have no small prime factor to split off",
  "https://arxiv.org/abs/1501.04585",
  "Nothing about zeta zeros was used. The bilinear structure was manufactured from the anatomy of typical integers, which is why it works for Liouville and fails for Lambda.")
R("Logarithmically averaged two-point Chowla", A, 2015, "Tao; Tao-Teravainen (odd orders) 2017",
  "Two-point correlations of Liouville are a pure parity problem; no method gave any cancellation.", None,
  "Entropy decrement finds a scale where lambda(n+p) is nearly independent of n mod p; dilation by p then yields a bilinear sum handled by Matomaki-Radziwill-Tao.",
  "M", "Dilation symmetry lambda(pn) = -lambda(n) and logarithmic averaging.",
  "partially", "Lambda lacks dilation symmetry; fixed N forbids averaging",
  "https://arxiv.org/abs/1509.05422")
R("Erdos discrepancy problem", CO, 2015, "Tao (Polymath5 reduction; Konev-Lisitsa SAT for C = 2)",
  "Polymath5 reduced to completely multiplicative functions and stopped for lack of two-point Elliott correlations.", None,
  "Logarithmically averaged Elliott via entropy decrement, then a Fourier argument for the pretentious case.",
  "M", "Multiplicativity of the reduced object.",
  "partially", "multiplicativity present; statement is not a correlation average",
  "https://arxiv.org/abs/1509.05363")
R("Holomorphic quantum unique ergodicity", "automorphic forms", 2008, "Holowinsky; Soundararajan",
  "Lindenstrauss's ergodic method does not apply to holomorphic forms and triple-product subconvexity was unavailable.", None,
  "Two unconditional methods (weak subconvexity; sieve bounds for shifted sums of |lambda_f|) each fail on a thin set, and the two sets are disjoint.",
  "O", "Deligne's bound |lambda_f(p)| <= 2 and multiplicativity.",
  "partially", "multiplicativity present; no second method covering parity", "memory",
  "Neither method alone crosses its barrier, and neither gains a power. The proof is the observation that the failure sets of two half-strength tools do not intersect.")
R("Duffin-Schaeffer conjecture", "metric Diophantine approximation", 2019, "Koukoulopoulos-Maynard",
  "Pairwise overlap of the approximation sets was controlled only with extra divergence (Erdos-Vaaler, Beresnevich-Velani) because of integers sharing many small primes.", None,
  "GCD graphs: an iterative compression raising a quality functional until the graph has a common divisor structure.",
  "M", "A bipartite structure on denominators whose quality can only increase under prime-by-prime refinement.",
  "no", "no almost-all formulation closes a statement about every N",
  "https://arxiv.org/abs/1907.04593",
  "The inputs are elementary facts on integers with many small prime factors. The new object, a weighted graph with a monotone quality, was invented for the problem.")
R("Zero density / large values of Dirichlet polynomials", A, 2024, "Guth-Maynard",
  "Ingham's 1940 exponent 12/5 survived 84 years; at sigma = 3/4 the mean-value and Halasz-Montgomery large-value estimates meet and neither improves the other.", None,
  "Study the matrix M*M of the large-value set directly, expand a high trace, and bound the resulting sums by additive-energy and three-fold Poisson summation arguments.",
  "S", "Only that the frequencies are log n for consecutive integers n.",
  "partially", "feeds short-interval and almost-all results, not the binary sum",
  "https://arxiv.org/abs/2405.20552",
  "The coefficients are arbitrary and no property of zeta beyond the frequencies log n is used. The gain came from analysing a singular-value problem instead of applying a general-purpose inequality.")
R("At least 1/3 of zeta zeros on the critical line", A, 1974, "Levinson; Conrey 1989 (2/5); Pratt-Robles-Zaharescu-Zeindler 2019 (5/12)",
  "Selberg's 1942 mollifier gave a tiny positive proportion.", None,
  "Relate zeros of zeta on the line to zeros of a combination with zeta' left of the line, and mollify.",
  "D", "The derivative of the L-function carries the same Dirichlet structure.",
  "no", "proportion-of-zeros results do not reach individual N")
R("Maximum of zeta on short intervals (Fyodorov-Hiary-Keating)", A, 2020, "Najnudel 2016; Arguin-Belius-Bourgade-Radziwill-Soundararajan 2016; Arguin-Bourgade-Radziwill 2020-23",
  "Moment methods give the leading order log log T and miss the -3/4 log log log T correction.", None,
  "Approximate log|zeta| by a branching random walk over primes in multiplicative scales and apply a ballot/barrier argument with twisted moments.",
  "I", "Near-independence of prime contributions across multiplicative scales.",
  "partially", "scale independence exists; Goldbach is not an extreme-value statement",
  "https://arxiv.org/abs/2007.00988")
R("Kloosterman refinement / delta method (four squares, quaternary forms)", A, 1926, "Kloosterman; Duke-Friedlander-Iwaniec 1993; Heath-Brown 1996",
  "Hardy-Littlewood with absolute values on each arc needs five squares; four is the square-root-critical case, the exact analogue of binary versus ternary Goldbach.", 0.5,
  "Keep the phase across arcs with the same denominator; the sum over numerators is a Kloosterman sum with square-root cancellation.",
  "E", "The generating function is explicit on every arc a/q for all q up to sqrt(N), as a function of a.",
  "partially", "prime sums not explicit in a for q beyond log powers")
R("Equidistribution of integer points on spheres and CM points", A, 1988, "Duke (Iwaniec 1987 bound)",
  "Three squares is below the circle method; Linnik's ergodic method needed an auxiliary splitting condition.", 0.5,
  "Iwaniec's bound for Fourier coefficients of half-integral weight forms breaks the trivial (Salie-sum) exponent.",
  "S", "The generating function is a modular form, so the Petersson/Kuznetsov formula applies.",
  "no", "sum over primes of e(p alpha) is not automorphic")
R("Burgess bound", A, 1962, "Burgess",
  "Polya-Vinogradov is non-trivial only for intervals longer than q^{1/2}.", 0.5,
  "Shift the interval multiplicatively, apply Holder, and bound complete sums of products of shifted characters by Weil.",
  "F", "A completely multiplicative function modulo q, so shifts act and a complete sum over F_q appears.",
  "no", "Lambda is not multiplicative; no completion to a curve")
R("Exponential sums over small multiplicative subgroups", A, 2006, "Bourgain-Glibichuk-Konyagin (after Heath-Brown-Konyagin 1/4 via Stepanov)",
  "Weil-type bounds are non-trivial only for subgroups larger than p^{1/2}; Stepanov's method reached p^{1/4}.", 0.5,
  "Sum-product in F_p forces iterated sum-product sets of the subgroup to flatten, giving cancellation for size p^delta.",
  "O", "A set closed under multiplication in a field with no proper subfields.",
  "no", "primes are not multiplicatively closed")
R("Subconvexity for zeta (Weyl)", A, 1921, "Weyl; Hardy-Littlewood; van der Corput",
  "The functional equation with Phragmen-Lindelof gives exponent 1/4, exactly half way from trivial to Lindelof.", 0.5,
  "Weyl differencing lowers the degree of the phase; exponent 1/6.",
  "D", "A smooth phase whose derivatives are controlled.",
  "no", "prime phases have no smooth derivative structure")
R("Subconvexity for GL2 by amplification", "automorphic forms", 1994, "Duke-Friedlander-Iwaniec; Michel-Venkatesh 2010 (all aspects, uniform)",
  "The convexity bound is half way to Lindelof and is all the functional equation gives.", 0.5,
  "Embed the L-function in a family, weight by an amplifier built from Hecke eigenvalues, and estimate the amplified second moment.",
  "S", "A spectral family with Hecke operators so one member can be amplified.",
  "no", "Goldbach count is not a member of a Hecke family")
R("Subconvexity for GL_n standard L-functions", "automorphic forms", 2021, "Nelson (after Nelson-Venkatesh)",
  "Beyond GL2 and GL3 no family was small enough for moment methods.", 0.5,
  "Orbit method and microlocal calculus on Lie group representations localise vectors; periods give the L-value.",
  "S", "A period formula expressing the L-value as an integral over a homogeneous space.",
  "no", "no period integral for the Goldbach count",
  "https://arxiv.org/abs/2109.15230")
R("Twin primes and Chowla over F_q[T]", "function-field arithmetic", 2018, "Sawin-Shusterman",
  "Parity and the level 1/2 barrier persist over F_q[T] for fixed q.", 0.5,
  "In characteristic p the Mobius function of F is a quadratic character of a discriminant that varies through a low-degree polynomial when F is perturbed, because the derivative kills p-th powers; trace-function bounds then give level beyond 1/2 and Chowla.",
  "D", "A derivation with a large kernel (p-th powers) and q large relative to p.",
  "no", "Z has no derivation with a large kernel",
  "https://arxiv.org/abs/1808.04001")
R("Goldbach over F_q[T] for fixed q (2026 claim)", "function-field arithmetic", 2026, "S. Chen (AI-generated paper, Hexagon 2612.01695v1); C. Du (characteristic two, Lean, Hexagon)",
  "Sawin-Shusterman style results required q large in terms of p and the degree regime; fixed q with all large degrees was open.", None,
  "UNVERIFIED: MathWorld reports the claim, says the argument has not been checked by a human, and does not state the mechanism (paper title: Critical Polynomials and Factorization Patterns).",
  "O", "Not stated in the public source located.",
  "no", "whatever it is lives in characteristic p",
  "https://mathworld.wolfram.com/GoldbachConjecture.html")
R("Primality testing in P", TCS, 2002, "Agrawal-Kayal-Saxena",
  "Deterministic polynomial time needed GRH (Miller); unconditional methods were quasi-polynomial (APR).", None,
  "n is prime iff (X+a)^n = X^n + a mod (n, X^r - 1) for few a; Frobenius on a small cyclotomic extension.",
  "F", "Frobenius exists exactly when n is prime, and is checkable in a small quotient ring.",
  "partially", "certifies one prime; no coupling of p with N - p")
R("RH (project baseline)", A, 2026, "Alpoge-Claude (announced 2026-11-20, Lean certified 2026-11-21); exposition Banks arXiv:2612.09198",
  "All routes (positivity, operators, function-field analogy) lacked the object playing Frobenius; zero-free regions stayed logarithmic.", None,
  "project baseline; public status unverified by referees (Lean-certified per public reports); mechanism not stated in the public sources read.",
  "O", "Not stated in the public sources read.",
  "partially", "RH gives almost-all and E(x) << x^{1/2+eps}, not every N",
  "https://cairn-commons.com/problems/riemann-hypothesis")
R("GRH for Dirichlet L-functions (project baseline)", A, 2026, "Alpoge-Claude (Lean certified 2026-11-21)",
  "Same as RH, with the Siegel zero as an additional obstruction for real characters.", None,
  "project baseline; public status unverified by referees; mechanism not stated in the public sources read.",
  "O", "Not stated in the public sources read.",
  "partially", "GRH gives level 1/2 pointwise; binary sum needs more",
  "https://arxiv.org/abs/2612.09198")
R("ABC over number fields (project baseline)", AG, 2026, "Alpoge and colleague with Claude (announced 2026-12-07)",
  "Stewart-Yu exponential bounds were the best unconditional results; Mochizuki's claimed proof was not accepted.", None,
  "project baseline; public status unverified: statements only, the Lean files end in sorry; announcer says the key was finding the right definition; mechanism not public.",
  "O", "Not public.",
  "partially", "ABC constrains radicals of a+b=c, not primality of both",
  "https://www.neoteo.com/en/alpoges-claude-assisted-abc-conjecture-proof-claim-lean-files-hold-statements-not-proofs")
R("Non-existence of Landau-Siegel zeros (project baseline)", A, 2026, "OpenAI preprint 'Uniform exclusion of Landau-Siegel zeros' (2026-10); commentaries Banks arXiv:2610.15483, Kerr arXiv:2610.21099",
  "Siegel's ineffective bound from 1935; Goldfeld-Gross-Zagier gave only log-type effective bounds.", None,
  "project baseline; public status unverified (preprints, simplifications circulating); Kerr's summary: prime bias, conjugates in a biquadratic field, prime-power divisibility.",
  "O", "A real character, whose exceptional zero would bias small primes in a way visible in a biquadratic field.",
  "partially", "removes the exceptional character from the major arcs only",
  "https://arxiv.org/abs/2610.15483")

# ---------------- harmonic analysis / incidence geometry ----------------
R("Vinogradov mean value by efficient congruencing", A, 2012, "Wooley (cubic case complete 2014)",
  "Vinogradov's method lost a factor log k in the number of variables for 75 years.", 0.5,
  "A p-adic iteration in which congruence conditions of increasing strength are extracted at each step and recycled.",
  "I", "Translation-dilation invariance of the system of equations.",
  "no", "primes are not translation-dilation invariant",
  "https://arxiv.org/abs/1401.3150")
R("l^2 decoupling for the paraboloid", HA, 2014, "Bourgain-Demeter",
  "Square-function and restriction estimates had an endpoint gap; Wolff's decoupling lost in the exponent.", None,
  "Induction on scales combining multilinear Kakeya with parabolic rescaling.",
  "I", "Curvature and exact parabolic rescaling, so each cap looks like the whole.",
  "no", "prime frequencies lie on no curved manifold",
  "https://arxiv.org/abs/1403.5335")
R("Vinogradov main conjecture, all degrees", A, 2015, "Bourgain-Demeter-Guth",
  "Efficient congruencing reached the critical exponent only for degree 3.", None,
  "Decoupling for the moment curve by induction on scales with multilinear Kakeya at many intermediate dimensions.",
  "I", "A non-degenerate curve with affine self-similarity.",
  "no", "no self-similar curve carries the primes",
  "https://arxiv.org/abs/1512.01565")
R("Multilinear Kakeya", HA, 2006, "Bennett-Carbery-Tao; Guth 2010 (endpoint, polynomial method)",
  "Linear Kakeya was stuck; a multilinear version with transversality was open at the endpoint.", None,
  "Heat-flow monotonicity: the multilinear functional increases as the tubes are diffused into Gaussians.",
  "M", "Transversality, giving a Brascamp-Lieb functional monotone under heat flow.",
  "no", "no transversality among shifts of the prime indicator")
R("Kakeya over finite fields", HA, 2008, "Dvir",
  "Additive-combinatorial arguments stalled near dimension 4n/7 (Katz-Tao).", 0.57,
  "A nonzero polynomial of degree below q vanishing on a Kakeya set vanishes at infinity in every direction, hence identically.",
  "P", "The set contains whole lines in a vector space over the field.",
  "no", "primes contain no algebraic lines",
  "https://arxiv.org/abs/0803.2336")
R("Erdos distinct distances", CO, 2010, "Guth-Katz (Elekes-Sharir reduction)",
  "Incidence and crossing-number methods stalled at n^{0.8641} (Katz-Tardos 2004).", 0.864,
  "Reduce to line incidences in R^3, then polynomial partitioning and flecnode/ruled-surface arguments.",
  "P", "A symmetry group (rigid motions) converting the count into incidences of algebraic curves.",
  "no", "no group action turning prime pairs into incidences",
  "https://arxiv.org/abs/1011.4105")
R("Kakeya in R^3", HA, 2025, "Wang-Zahl (sticky case 2022)",
  "Wolff's hairbrush bound 5/2 (1995) is half way from trivial 2 to 3 and is sharp for Heisenberg-type models; Katz-Laba-Tao added an epsilon.", 0.5,
  "Induction on scales for unions of convex sets under non-clustering hypotheses, reducing every configuration to the sticky case or to a gain.",
  "I", "A statement stable under rescaling and passage to convex subsets, so failure at one scale propagates.",
  "no", "prime distribution is not self-similar under rescaling",
  "https://arxiv.org/abs/2502.17655")
R("Furstenberg set conjecture in the plane", HA, 2023, "Orponen-Shmerkin; Ren-Wang",
  "Wolff's elementary bounds and Bourgain's epsilon at s = 1/2 were the state for two decades.", None,
  "Split by branching structure into regular and well-spaced cases (projection theorems and high-low method) and induct on scales.",
  "I", "Multi-scale branching numbers that can be regularised.",
  "no", "no multi-scale regularisation of the primes helps a fixed N",
  "https://arxiv.org/abs/2308.08819")
R("Erdos-Volkmann ring conjecture / discretised sum-product", HA, 2003, "Edgar-Miller; Bourgain",
  "A Borel subring of R of dimension 1/2 was the model enemy for Kakeya 5/2, Falconer 1/2 and Furstenberg sets.", 0.5,
  "Discretised sum-product: a set cannot be approximately closed under both operations at any scale.",
  "O", "Two operations on the same set whose approximate invariant sets are incompatible.",
  "partially", "primes couple addition and multiplication; no half-dimensional ring exists")
R("Sum-product in F_p (Bourgain-Katz-Tao)", AC, 2004, "Bourgain-Katz-Tao; Bourgain-Glibichuk-Konyagin",
  "Szemeredi-Trotter is unavailable in finite fields and subfields are genuine counterexamples.", None,
  "Plunnecke-Ruzsa calculus shows an approximate subring is nearly a subfield; F_p has none.",
  "O", "Absence of intermediate substructures.",
  "partially", "Z has no subrings; quantitative use for primes absent", "memory",
  "The only structural input is that F_p has no proper subfields. Everything else is sumset calculus valid in any ring.")
R("Decay of Fourier transform / dimension of self-similar measures (Furstenberg intersection conjecture)", "fractal geometry", 2019, "Shmerkin; Wu (after Hochman 2014)",
  "Marstrand-type theorems hold for almost every direction; the conjecture needs every direction.", None,
  "Inverse theorem for L^q norms (entropy growth under convolution) applied to dynamically driven self-similar measures.",
  "M", "Exact self-similarity under two independent dynamics.",
  "no", "almost-all to all needed self-similarity the primes lack",
  "https://arxiv.org/abs/1609.07802")

# ---------------- additive combinatorics ----------------
R("Szemeredi regularity and hypergraph removal", CO, 2006, "Szemeredi 1975-78; Gowers; Nagle-Rodl-Schacht-Skokan",
  "Graph regularity with triangle removal gives Roth only; longer progressions need a counting lemma for hypergraphs.", None,
  "Energy increment: refine a partition until the structure is regular at every level, then count.",
  "M", "A bounded energy that increases under refinement.",
  "no", "regularity needs positive density and finite complexity")
R("Furstenberg correspondence and ergodic Szemeredi", "ergodic theory", 1977, "Furstenberg; Furstenberg-Katznelson",
  "Szemeredi's combinatorial proof did not extend to multidimensional or polynomial patterns.", None,
  "Transfer a dense set to a measure-preserving system and climb a tower of compact and weakly mixing extensions.",
  "T", "A translation-invariant density statement.",
  "no", "fixed-N statement has no invariant mean to transfer")
R("Density Hales-Jewett", CO, 1991, "Furstenberg-Katznelson; Polymath1 2009 (elementary)",
  "No group acts on combinatorial lines, so Fourier analysis and standard ergodic theory do not apply.", None,
  "Density increment on combinatorial subspaces using equal-slices measure and insensitive sets.",
  "M", "Only that restricting to a subspace returns the same problem.",
  "no", "restriction of Goldbach to a subset is a different problem", "memory",
  "There is no algebraic structure at all, only the self-similarity of the cube under passing to subspaces. The density increment needed a new measure and a new notion of structured set."),
R("Gowers norms and quantitative Szemeredi", AC, 1998, "Gowers; Green-Tao-Ziegler inverse theorem 2010",
  "Fourier analysis controls 3-term progressions only; quadratic phases are invisible to it and bounds for length 4 were of Ackermann type.", None,
  "Repeated multiplicative differencing defines U^k norms; a local inverse theorem via Freiman and Balog-Szemeredi-Gowers.",
  "D", "A pattern whose count is bounded by finitely many Cauchy-Schwarz steps.",
  "no", "binary sum is not bounded by any U^k norm")
R("Cap set", AC, 2016, "Croot-Lev-Pach; Ellenberg-Gijswijt; Tao (slice rank)",
  "Fourier density increment (Meshulam; Bateman-Katz) gives 3^n/n^{1+eps} and cannot give a power saving.", None,
  "The tensor of x+y+z=0 on F_3^n has slice rank far below 3^n because low-degree monomials are few.",
  "P", "Bounded torsion, so functions are low-degree polynomials in many variables.",
  "no", "Z/N has Behrend sets; polynomial method gives nothing",
  "https://arxiv.org/abs/1605.09223")
R("Three-term progressions: quasi-polynomial bounds", AC, 2023, "Kelley-Meka; Bloom-Sisask (exponent 1/9)",
  "Forty years of Fourier density increment reached N/(log N)^{1+c}; the logarithmic barrier seemed intrinsic to the method.", None,
  "Work in physical space: Holder lifting to high moments, sifting (dependent random choice) to find a dense structured piece, then almost-periodicity.",
  "O", "Only density in an abelian group; positivity of the convolution's spectrum.",
  "no", "applies to arbitrary dense sets; says nothing about a fixed pair of sets",
  "https://arxiv.org/abs/2302.05537",
  "The sets are arbitrary and every tool was at least ten years old. The barrier was in the order of operations: increment on a non-negative physical-space quantity instead of on one large Fourier coefficient.")
R("Polynomial Freiman-Ruzsa over F_2^n (Marton)", AC, 2023, "Gowers-Green-Manners-Tao",
  "Sanders 2012 reached quasi-polynomial exp(log^4 K); iteration lost a logarithm at each step.", None,
  "Entropic Ruzsa distance and a fibring identity: unless the variables are already near a subgroup, some derived pair has strictly smaller distance.",
  "M", "Bounded torsion so that sums and fibres stay in the same class.",
  "no", "integer case still open; needs torsion",
  "https://arxiv.org/abs/2311.05762")
R("Approximate groups", "group theory", 2011, "Breuillard-Green-Tao (Hrushovski 2009)",
  "Freiman-type structure was known for abelian, nilpotent and linear cases separately.", None,
  "Ultraproduct of a sequence of approximate groups is a locally compact group; Gleason-Yamabe gives a Lie model.",
  "T", "A statement stable under ultralimits.",
  "no", "ultralimit forgets the specific integer N")
R("Expansion in SL2(F_p) for arbitrary generators", "group theory", 2005, "Helfgott (growth); Bourgain-Gamburd",
  "Spectral gaps were known only for congruence quotients via Selberg's 3/16; thin subgroups had nothing.", None,
  "Product growth, then flattening of convolutions, then quasirandomness: every eigenvalue has multiplicity at least (p-1)/2.",
  "S", "A non-abelian group with no small-dimensional representations.",
  "no", "Z is abelian; all representations one-dimensional")
R("Union-closed sets: constant fraction", CO, 2022, "Gilmer; Alweiss-Huang-Sellke, Chase-Lovett, Sawin, Pebody ((3-sqrt5)/2)",
  "Forty years gave frequency Omega(1/log) only (Knill, Wojcik).", None,
  "If every element is rare, the union of two independent samples has larger entropy than one sample, contradicting closure.",
  "M", "Closure under an operation, so the image distribution lives on the same set.",
  "no", "primes are closed under no binary operation",
  "https://arxiv.org/abs/2211.09055",
  "The object is an arbitrary set family with a closure property. A four-page entropy comparison replaced decades of structural case analysis.")

# ---------------- combinatorics / probability ----------------
R("Diagonal Ramsey upper bound", CO, 2023, "Campos-Griffiths-Morris-Sahasrabudhe; Gupta-Ndiaye-Norin-Wei (3.8^k)",
  "Erdos-Szekeres 4^k from 1935; quasirandomness methods (Thomason, Conlon, Sah) gained only sub-exponential factors.", None,
  "The book algorithm: build a large monochromatic book step by step, tracking densities without any regularity.",
  "O", "None beyond the colouring; the algorithm chooses which colour to pursue adaptively.",
  "no", "adaptive choice impossible; Goldbach is not extremal",
  "https://arxiv.org/abs/2303.09521",
  "The object is an arbitrary two-colouring. The proof discards quasirandomness, the tool that was believed to be the only way in, and replaces it by a greedy process with careful bookkeeping.")
R("Off-diagonal Ramsey r(4,t)", CO, 2023, "Mattheus-Verstraete",
  "Random and semi-random constructions gave t^{5/2} against the upper bound t^3.", 0.833,
  "Take the O'Nan-configuration-free Hermitian unital graph over F_{q^2} and sample randomly inside it.",
  "F", "An algebraic object defined through the Frobenius conjugation x -> x^q that is optimally pseudorandom.",
  "no", "construction problem; Goldbach has nothing to construct",
  "https://arxiv.org/abs/2306.04007")
R("Erdos-Szekeres convex polygon problem", CO, 2016, "Suk",
  "The upper bound stayed near 4^n since 1935 against the conjectured 2^{n-2}+1: half way on a log scale.", 0.5,
  "Combine cups-caps with a positive-fraction Erdos-Szekeres theorem and Dilworth on a suitable partial order.",
  "O", "None new; two classical arguments apply to disjoint parts of the configuration.",
  "no", "extremal statement about arbitrary sets",
  "https://arxiv.org/abs/1604.08657",
  "Arbitrary planar point sets, tools from 1935 to 1998. The exponent was halved by arranging the configuration so two old arguments multiply instead of add.")
R("Sunflower lemma improvement", CO, 2019, "Alweiss-Lovett-Wu-Zhang; Rao; Bell-Chueluecha-Warnke",
  "Erdos-Rado's w^w bound moved only in lower-order terms for 60 years.", None,
  "A spread family survives random restriction: a random set contains a member with high probability, proved by iterated encoding.",
  "H", "Spreadness: no small set is contained in too many members.",
  "no", "statement about arbitrary families",
  "https://arxiv.org/abs/1908.08483",
  "The family is arbitrary; spreadness is obtained for free by a greedy reduction. The gain came from replacing induction on the kernel by a random restriction with a coding argument.")
R("Kahn-Kalai conjecture", "probabilistic combinatorics", 2022, "Park-Pham (fractional version: Frankston-Kahn-Narayanan-Park 2019)",
  "Thresholds were found one structure at a time; the second moment method loses logarithms unpredictably.", None,
  "Minimum fragments: either a random set nearly covers a member or the family has a cheap cover, by a counting argument.",
  "H", "Only monotonicity of the property.",
  "no", "threshold for random sets; primes are one fixed set",
  "https://arxiv.org/abs/2203.17207",
  "The property is an arbitrary increasing family. A six-page double count settled what had been attacked through delicate concentration inequalities.")
R("Algorithmic Lovasz local lemma", TCS, 2009, "Moser; Moser-Tardos",
  "Beck's 1991 algorithm and successors worked only with a weaker dependency condition than the existential lemma.", None,
  "Resample violated events; the execution log compresses the random bits, so long runs are impossible.",
  "M", "Events determined by independent variables with sparse dependency.",
  "no", "prime events are deterministic, nothing to resample",
  "https://arxiv.org/abs/0903.0544",
  "No structure beyond independence of underlying variables. The proof measures the algorithm's own history as a compressed encoding of its randomness.")
R("Constructive discrepancy (Spencer's six standard deviations)", TCS, 2010, "Bansal; Lovett-Meka 2012",
  "Spencer's bound came from pigeonhole/entropy and was conjectured to be algorithmically out of reach.", None,
  "A random walk whose increments are chosen by semidefinite programming to keep every constraint's variance small.",
  "O", "A convex relaxation that is feasible at every intermediate point.",
  "no", "no relaxation of prime indicator stays feasible",
  "https://arxiv.org/abs/1002.2259",
  "Arbitrary set systems. The existence proof by counting was replaced by a guided walk, converting a non-constructive pigeonhole into a process.")
R("Kadison-Singer", "operator theory", 2013, "Marcus-Spielman-Srivastava",
  "Random partitions lose a log n through matrix Chernoff; the problem needs a dimension-free bound.", None,
  "Interlacing families: expected characteristic polynomials are real-rooted, so some outcome has largest root at most that of the mean, bounded by a barrier function.",
  "R", "A family of polynomials whose every convex combination is real-rooted.",
  "no", "no real-rooted polynomial family averages over prime choices",
  "https://arxiv.org/abs/1306.3969")
R("Bipartite Ramanujan graphs of all degrees", "spectral graph theory", 2013, "Marcus-Spielman-Srivastava",
  "Explicit Ramanujan graphs existed only for degree q+1 through Deligne's theorem; random lifts achieve 2sqrt(d-1)+eps.", None,
  "The expected characteristic polynomial of a random 2-lift is the matching polynomial, real-rooted with roots inside the Ramanujan interval.",
  "R", "An exact identity for the mean polynomial plus interlacing.",
  "no", "no matching-polynomial identity for sums over primes",
  "https://arxiv.org/abs/1304.4132")
R("Sensitivity conjecture", TCS, 2019, "Huang Hao",
  "For 30 years the best lower bound for induced subgraph degree on more than half the hypercube was logarithmic against the needed sqrt(n).", None,
  "A signing of the hypercube adjacency matrix with A^2 = nI; Cauchy interlacing gives eigenvalue sqrt(n) on any 2^{n-1}+1 vertices.",
  "R", "A signed operator whose square is scalar, so its spectrum is two points of equal multiplicity.",
  "partially", "half-the-cube threshold mirrors parity; no signing known on integers",
  "https://arxiv.org/abs/1907.00847")
R("Critical probability of planar bond percolation is 1/2", PR, 1980, "Kesten (after Harris 1960)",
  "Harris proved p_c >= 1/2; equality needed excluding an intermediate phase.", None,
  "Self-duality of the square lattice plus a sharp-threshold argument for crossing events.",
  "S", "A duality exchanging the model at p with the model at 1-p.",
  "partially", "functional equation gives s <-> 1-s; no sharp threshold on integers")
R("Influences of Boolean functions (KKL)", TCS, 1988, "Kahn-Kalai-Linial; Friedgut; Talagrand",
  "The Poincare inequality gives maximal influence 1/n; the truth is log n / n.", None,
  "Bonami-Beckner hypercontractivity bounds the low-degree Fourier weight of functions with small influences.",
  "H", "A product measure with a noise semigroup.",
  "no", "integers carry no product structure in which Lambda is low-influence")
R("2-to-2 games theorem", TCS, 2018, "Khot-Minzer-Safra; Dinur-Kindler",
  "Unique-games-type hardness was unreachable by label cover reductions with perfect soundness analysis.", None,
  "Expansion of pseudorandom sets in the Grassmann graph, proved by a hypercontractive inequality for global functions.",
  "H", "A highly symmetric graph whose non-expanding sets are classified.",
  "no", "no classification of non-expanding sets for prime convolution")
R("Conformal invariance of critical percolation and Ising", PR, 2001, "Smirnov; Schramm (SLE) 1999; Lawler-Schramm-Werner",
  "Critical exponents were predicted by conformal field theory with no rigorous route.", None,
  "A discrete observable that is exactly discretely holomorphic, hence converges to a conformal map.",
  "E", "A lattice-specific exact local identity.",
  "no", "no exact local identity for the prime indicator")
R("Bernoulli conjecture / generic chaining", PR, 2013, "Talagrand (majorising measures 1987); Bednorz-Latala",
  "Dudley's entropy integral is off by logarithms for the supremum of a process.", None,
  "Chaining across all scales with partitions adapted to the metric, and a decomposition theorem for Bernoulli processes.",
  "I", "A metric controlling increments at every scale.",
  "no", "Goldbach is not a supremum of a process")
R("Sphere packing in dimension 8", GE, 2016, "Viazovska (Lean formalisation reported 2026)",
  "Cohn-Elkies linear programming was numerically tight to 10^{-30} but no exact auxiliary function was known.", None,
  "A radial Schwartz function with prescribed double zeros built from quasimodular forms by a Laplace transform.",
  "E", "An extremal lattice (E8) whose theta series is a modular form, so the dual certificate exists exactly.",
  "no", "sieve LP duality has a gap equal to parity",
  "https://arxiv.org/abs/1603.04246")
R("Sphere packing in dimension 24", GE, 2016, "Cohn, Kumar, Miller, Radchenko, Viazovska",
  "Same as dimension 8 with the Leech lattice.", None,
  "The same construction with weight and level changed; later interpolation formulas give universal optimality.",
  "E", "Leech lattice modularity.",
  "no", "same: no tight dual certificate for prime pairs",
  "https://arxiv.org/abs/1603.06518")
R("Unit distance conjecture disproved", CO, 2026, "OpenAI internal model (2026-05-20); explained by Alon, Bloom, Gowers, Litt, Sawin and others",
  "Lattice constructions gave n^{1+c/log log n} and this was believed optimal since 1946.", None,
  "Reported: point sets from number fields with many norm-one elements, using Golod-Shafarevich towers, give n^{1+delta}.",
  "S", "Number fields of unbounded degree with bounded root discriminant.",
  "no", "construction of a counterexample; Goldbach expects none",
  "https://openai.com/index/model-disproves-discrete-geometry-conjecture/")

# ---------------- dynamics ----------------
R("Oppenheim conjecture", DY, 1986, "Margulis",
  "The circle method needs many variables (21, later 5); three variables is beyond it.", None,
  "Every bounded orbit of SO(2,1) on SL3(R)/SL3(Z) is compact, by unipotent dynamics.",
  "G", "The problem is an orbit-closure statement for a group generated by unipotents.",
  "no", "Goldbach is not an orbit closure on a homogeneous space")
R("Ratner's theorems", DY, 1991, "Ratner",
  "Raghunathan's conjecture was known for horospherical flows only.", None,
  "Polynomial divergence of nearby unipotent orbits forces invariance under extra directions; invariant measures are algebraic.",
  "G", "Unipotent action, whose orbits diverge polynomially.",
  "no", "no unipotent flow encodes primes")
R("Arithmetic quantum unique ergodicity", DY, 2006, "Lindenstrauss (Soundararajan: no escape of mass)",
  "Shnirelman-Zelditch-Colin de Verdiere gives equidistribution along a density-one subsequence; every eigenfunction was out of reach.", None,
  "Hecke recurrence gives positive entropy on every ergodic component; measure rigidity for the diagonal flow with that extra recurrence forces Haar.",
  "G", "A second commuting family of symmetries (Hecke operators).",
  "no", "no second commuting action on the prime indicator")
R("Littlewood conjecture: exceptional set of dimension zero", DY, 2006, "Einsiedler-Katok-Lindenstrauss",
  "Metric theory gives almost every pair; nothing was known about the size of the exceptional set.", None,
  "Measures invariant under the rank-2 diagonal group with positive entropy are algebraic.",
  "G", "A higher-rank commuting action and positive entropy.",
  "no", "no higher-rank action; exceptional set of Goldbach is countable anyway")
R("Stationary measures and orbit closures without unipotents", DY, 2011, "Benoist-Quint; Bourgain-Furman-Lindenstrauss-Mozes",
  "Ratner theory needs unipotents; for Zariski-dense semigroups acting on tori nothing classified orbits.", None,
  "Exponential drift argument for stationary measures; BFLM give a quantitative version from discretised sum-product.",
  "G", "A non-abelian semigroup action with a random-walk spectral gap.",
  "no", "multiplicative semigroup acts; additive shift by N does not commute")
R("Measure rigidity on moduli space (magic wand)", DY, 2013, "Eskin-Mirzakhani; Eskin-Mirzakhani-Mohammadi",
  "Ratner's methods need a homogeneous space; moduli of translation surfaces is not one.", None,
  "Exponential drift with a random-walk substitute for unipotent divergence and control of the Kontsevich-Zorich cocycle.",
  "G", "An SL2(R) action with a hyperbolic cocycle.",
  "no", "no SL2(R) action on a space of integers",
  "https://arxiv.org/abs/1302.3320")

# ---------------- spectral ----------------
R("Anderson localisation by multiscale analysis", SP, 1983, "Frohlich-Spencer; Aizenman-Molchanov 1993",
  "Localisation in dimension above 1 was beyond transfer-matrix methods; resonances at all scales.", None,
  "Induction on length scales: resonant boxes are rare and well separated at each scale, so Green's function decay propagates.",
  "I", "Independent randomness making resonances rare at every scale.",
  "no", "primes have no independent randomness to average")
R("Ten martini problem", SP, 2005, "Avila-Jitomirskaya (Puig 2004 Diophantine case); dry version Avila-You-Zhou 2023",
  "Localisation methods covered Diophantine frequencies and periodic approximation covered Liouville ones; a middle range was covered by neither.", None,
  "Extend both methods until they overlap, using Aubry duality and Kotani theory.",
  "S", "Self-duality of the operator under Fourier transform.",
  "no", "no self-dual operator with Goldbach as spectrum statement")

# ---------------- complexity ----------------
R("PCP theorem", TCS, 1992, "Arora-Lund-Motwani-Sudan-Szegedy; Dinur 2006 (gap amplification)",
  "Verification seemed to need reading the whole proof; hardness of approximation had no general source.", None,
  "Encode proofs as low-degree polynomials, test low degree locally, compose verifiers; Dinur amplifies the gap by graph powering on expanders.",
  "P", "Local testability of low-degree polynomial codes.",
  "no", "prime indicator is not a low-degree codeword")
R("IP = PSPACE (beating relativisation)", TCS, 1990, "Lund-Fortnow-Karloff-Nisan; Shamir",
  "Oracle results showed no relativising technique could settle it.", None,
  "Arithmetisation: extend Boolean formulas to low-degree polynomials over a finite field and check sums by interpolation.",
  "P", "A syntactic object that can be extended to a polynomial, which oracles cannot.",
  "partially", "sieve axioms are the oracle; a non-axiomatic extension is needed")
R("Parity is not in AC0 (exponential bound)", TCS, 1986, "Hastad (after Furst-Saxe-Sipser, Ajtai, Yao)",
  "Earlier arguments gave super-polynomial bounds only.", None,
  "Switching lemma: a random restriction collapses a DNF to a shallow decision tree with high probability, while parity stays parity.",
  "H", "The target function is invariant under restriction and the computing device is not.",
  "partially", "sieve weights behave like shallow circuits; parity is the invisible function")
R("Razborov-Smolensky", TCS, 1987, "Razborov; Smolensky",
  "Adding MOD_p gates defeated random restrictions.", None,
  "Circuits with MOD_p gates are approximated by low-degree polynomials over F_p; MOD_q is not.",
  "P", "A field in which the device is low degree and the target is not.",
  "partially", "suggests finding a field where sieve weights are low degree")
R("NEXP not in ACC", TCS, 2011, "Williams",
  "Relativisation, natural proofs and algebrisation barriers blocked every lower bound beyond AC0[p].", None,
  "A slightly faster-than-brute-force satisfiability algorithm for the circuit class yields a lower bound by diagonalisation.",
  "T", "A structural normal form for the class that an algorithm can exploit.",
  "no", "no algorithmic-to-lower-bound transfer for sieve identities")
R("SL = L", TCS, 2004, "Reingold (zig-zag product: Reingold-Vadhan-Wigderson)",
  "Derandomising undirected connectivity stalled at space log^{4/3} n.", None,
  "Alternate squaring with zig-zag product to turn any graph into a constant-degree expander in logarithmic space.",
  "S", "A spectral gap that can be amplified by a local, composable operation.",
  "no", "no composable operation amplifying a spectral gap for prime sums")
R("MIP* = RE (Connes embedding refuted)", TCS, 2020, "Ji, Natarajan, Vidick, Wright, Yuen",
  "Finite-dimensional approximation of quantum correlations was open since Connes 1976 and Tsirelson.", None,
  "Recursive compression of nonlocal games using self-testing and PCP techniques, reaching the halting problem.",
  "I", "Self-testing: a game that forces its own smaller copy.",
  "no", "Goldbach is Pi_1; no compression structure",
  "https://arxiv.org/abs/2001.04383")
R("Cohen-Lenstra over function fields", "arithmetic topology", 2009, "Ellenberg-Venkatesh-Westerland",
  "Class group statistics beyond Davenport-Heilbronn had no method.", None,
  "Count points on Hurwitz spaces; homological stability of the spaces plus Grothendieck-Lefschetz.",
  "T", "A moduli space whose topology stabilises, and a Frobenius to count its points.",
  "no", "needs a function field; no moduli space over Z")

HERE = os.path.dirname(os.path.abspath(__file__))
rows = ROWS
names = [r["case"] for r in rows]
assert len(names) == len(set(names)), "duplicate case"
with open(os.path.join(HERE, "converters.jsonl"), "w") as f:
    for r in rows:
        d = {k: v for k, v in r.items() if k != "c_note"}
        f.write(json.dumps(d, ensure_ascii=False) + "\n")

def gb(r): return r["does_goldbach_have_it"].split(":")[0]
tab = collections.Counter((r["mechanism_class"], gb(r)) for r in rows)
out = []
out.append("# R44 · converters: resolved barriers 1970–2026 (with the classical inputs the task named)\n")
out.append(f"{len(rows)} cases. Data: `converters.jsonl`; generator: `build_converters.py`. "
           "Rows marked project baseline / UNVERIFIED carry their public status in the `mechanism` field. "
           "Extra field `structureless` marks section (c).\n")
out.append("## (a) mechanism_class × does_goldbach_have_it\n")
out.append("| mechanism_class | yes | partially | no | total |\n|---|---|---|---|---|")
tot = collections.Counter()
for k in CL.values():
    y, p, n = tab[(k, "yes")], tab[(k, "partially")], tab[(k, "no")]
    tot.update(yes=y, partially=p, no=n)
    out.append(f"| {k} | {y} | {p} | {n} | {y+p+n} |")
out.append(f"| **total** | {tot['yes']} | {tot['partially']} | {tot['no']} | {len(rows)} |\n")
out.append("Rows with `yes`: " + "; ".join(r["case"] for r in rows if gb(r) == "yes") + ".\n")
out.append("Rows with `partially`: " + "; ".join(r["case"] for r in rows if gb(r) == "partially") + ".\n")
out.append("## (b) cases with a stall_ratio, sorted\n")
out.append("| stall_ratio | case | year | mechanism_class | Goldbach has it |\n|---|---|---|---|---|")
for r in sorted([r for r in rows if r["stall_ratio"] is not None], key=lambda r: (r["stall_ratio"], r["year"])):
    out.append(f"| {r['stall_ratio']} | {r['case']} | {r['year']} | {r['mechanism_class']} | {gb(r)} |")
st = [r for r in rows if r["stall_ratio"] is not None]
half = [r for r in st if r["stall_ratio"] == 0.5]
out.append(f"\n{len(st)} cases carry a ratio; {len(half)} of them sit at exactly 0.5. "
           "Classes that broke a 0.5 stall: " +
           ", ".join(f"{k} {v}" for k, v in collections.Counter(r['mechanism_class'] for r in half).most_common()) + ".\n")
out.append("## (c) Cases where NO structure of the listed kinds was available and the barrier still fell\n")
out.append("Criterion: the object is an arbitrary set, family, colouring or coefficient sequence, or the bare integers with "
           "tools already decades old; the proof did not import a symmetry, Frobenius, derivation, flow, or algebraic model.\n")
for r in rows:
    if r["c_note"]:
        out.append(f"- **{r['case']}** ({r['who'].split(';')[0]}, {r['year']}; {r['mechanism_class']}). {r['c_note']}")
out.append("")
out.append("Common moves across (c): (1) change which variable or which quantity carries the increment (Chen, Kelley–Meka, Guth–Maynard); "
           "(2) enlarge the family of weights or the search space of the argument itself (GPY, Maynard–Tao, book algorithm); "
           "(3) let two half-strength tools fail on disjoint sets (Holowinsky–Soundararajan, Suk, Avila–Jitomirskaya in spirit); "
           "(4) manufacture bilinearity from typical anatomy (Matomäki–Radziwiłł); "
           "(5) measure the proof's own process: entropy of a sample, of a log, of a restriction (Gilmer, Moser–Tardos, sunflower, Park–Pham). "
           "None of the (c) rows that touch primes names a specific pair: every one of them still obeys the parity barrier.\n")
out.append("## (d) Cases that remain open for the same reason as Goldbach\n")
OPEN = [
 ("Twin primes", "parity: sieve weights cannot separate one from two prime factors in n(n+2); bounded gaps never names the pair"),
 ("Chowla / Elliott without logarithmic averaging", "two-point correlation of Liouville at a single scale; entropy decrement needs the log average"),
 ("Primes of the form n^2+1 (Landau)", "density x^{1/2}, no bilinear structure: one variable, so no Type II sum"),
 ("Sophie Germain primes; prime k-tuples asymptotics", "two linear forms in one variable: infinite Cauchy-Schwarz complexity, outside Green-Tao-Ziegler"),
 ("Elliott-Halberstam (level of distribution above 1/2 for all residues)", "large sieve is sharp at Q^2 = N; gains beyond need a fixed residue or factorable weights, and Goldbach's residue is N"),
 ("Binary problems in the circle method in general (e.g. p = a^2 + b^2 + 1 type sums with two prime variables)", "L^1 norm of the prime exponential sum is N^{1/2}; minor arcs need cancellation between arcs that no pointwise bound gives"),
 ("Character sums shorter than q^{1/4}; least quadratic non-residue", "Burgess stalls where the shift-and-complete step runs out of multiplicative room; same square-root-of-square-root wall"),
 ("Sixth and higher moments of zeta; Lindelof", "off-diagonal terms become shifted convolution sums of length beyond the square root of the conductor"),
 ("Pair correlation of zeta zeros beyond support (-1,1)", "needs prime pair correlations Lambda(n)Lambda(n+h): literally the Hardy-Littlewood binary problem"),
 ("Gaps between primes below x^{1/2} (Legendre, Cramer)", "even RH stops at x^{1/2} log x; shorter needs correlations of zeros, i.e. prime pairs"),
 ("Artin's primitive root conjecture for a named base", "known with two unnamed exceptions; naming the base needs level above 1/2 for Kummer-type moduli"),
 ("Sarnak's Mobius disjointness in general", "parity-type: correlation of Mobius with a deterministic sequence at a single scale"),
 ("Goldbach exceptional set below x^{1/2}", "even under GRH the bound is x^{1/2+eps}; removing the last exceptions is a pointwise statement about minor arcs"),
 ("Selberg sieve lower bound for P2 -> P1 in any sifted sequence without bilinear input", "Selberg/Bombieri parity examples: Liouville-weighted model satisfies every sieve axiom"),
 ("Kakeya in R^4 and above; restriction conjecture", "exact-half type stall at the Wolff/hairbrush exponent with near-counterexamples in algebraic models (included as the same shape of barrier, different cause)"),
 ("Diagonal Ramsey lower bound sqrt(2)^k", "probabilistic method sits at half the exponent; no explicit pseudorandom object (same shape as primes-as-random-model versus proof)"),
 ("Circuit lower bounds beyond ACC (natural proofs barrier)", "the proof technique cannot distinguish the target from a pseudorandom object: the exact analogue of the Liouville fake-prime world"),
]
for a, b in OPEN:
    out.append(f"- **{a}** — {b}.")
out.append("")
out.append("## Readings\n")
out.append("- Of the stalls at exactly 0.5 that fell, each used one of: an exact formula on every arc (Kloosterman), "
           "a spectral family or modularity (Duke, DFI, Nelson, BFI), factorable moduli (Zhang), a derivation with a large kernel (Sawin–Shusterman), "
           "a multiplicative shift plus Weil (Burgess), self-similarity (Wang–Zahl, Wooley), incompatibility of two operations (Bourgain, BGK), or a problem that does not name its witnesses (Maynard–Tao, Suk).\n"
           "- Goldbach holds `yes` only for the classical inputs (large sieve, Bombieri–Vinogradov, Vinogradov, Vaughan identity, Chen, Montgomery–Vaughan): every tool it owns is a tool that produces the half-barrier.\n"
           "- The `partially` rows are the candidate handles: fixed-residue level beyond 1/2 with residue N; Kloosterman-type cancellation across arcs; Håstad/Razborov–Smolensky (sieve as a restricted device, parity as the invisible function, change the field); IP=PSPACE (extend the object beyond what the axioms see); Holowinsky–Soundararajan (two half-methods with disjoint failure sets); sum-product incompatibility.\n")
with open(os.path.join(HERE, "converters.md"), "w") as f:
    f.write("\n".join(out))

print(len(rows), "cases")
for k in CL.values():
    print(k, sum(1 for r in rows if r["mechanism_class"] == k))
print("yes:", [r["case"] for r in rows if gb(r) == "yes"])
print("partially:", [r["case"] for r in rows if gb(r) == "partially"])
print("c:", [r["case"] for r in rows if r["c_note"]])
