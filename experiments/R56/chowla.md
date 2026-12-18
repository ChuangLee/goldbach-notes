# R56 · How the ordinary two-point Chowla proof passes parity

Read 2026-12-17. No numerics. Tier labels: 证过 = stated and proved in the cited source; 推过 = my derivation; 灵感 = my judgement.

## Locator conventions

- `OAI/<file>:<lines>` = TeX source of the manuscript, `github.com/openai/math`, directory `preprints/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/build/`. Line numbers of the files as fetched 2026-12-17. PDF section numbers in brackets (PDF `final.pdf`, 87 pp.): `introduction.tex`=§1, `quantitative/01`…`08` = §2…§9 (Part I), `qualitative/*` = §10–§17 (Part II), `affine-corollaries.tex` = Part III.
- `L:<n>` = arXiv:2611.28392v1 (Lichtman), `LWW:<n>` = arXiv:2610.20242v2 (Lü–Wang–Wu), `WY1:<n>` = arXiv:2610.16394v1, `WY2:<n>` = arXiv:2609.14492, `G:<n>` = arXiv:2608.23500, `EVEN:<n>` = OpenAI "Prime Predecessors with an Even Number of Prime Factors" (17 Sep 2026), `PIL:<n>` = arXiv:2310.19357v3, `HR:<n>` = arXiv:2103.06853v2: line numbers of `pdftotext -layout` output. `TAO:<n>` = arXiv:1509.05422 plain `pdftotext` output.
- Repository address confirmed: `github.com/openai/math`, entry 007 in `CONTENTS.md:166-175`.
- Hughes: two extended searches returned no late-2026 paper by an author of that name on this topic. Two sources not on the list turned out to carry the prime-side content and were read: LWW (cited by Lichtman as [11]) and EVEN (cited by LWW as [18]).

---

## 1. Main theorem

**Theorem 1.1** — `OAI/introduction.tex:20-34`:
> "There is an absolute constant \(c>0\) such that, for every fixed choice of integers \(a_1,a_2\ge1\) and \(b_1,b_2\ge0\) with \(a_1b_2-a_2b_1\ne0\), there is a constant \(C_{a_1,a_2,b_1,b_2}\) for which |Σ_{1≤n≤X} λ(a_1n+b_1)λ(a_2n+b_2)| ≤ C X/(log X)^c (X≥3). The cutoff X may be any real number. No coprimality condition is imposed on the coefficients."

- Function: Liouville λ, quantitative. Shifts: every fixed h≥1 (`a_1=a_2=1,b_1=0,b_2=h`, `introduction.tex:36-37`), every fixed residue class (Prop. 2.1, `OAI/quantitative/01-setup.tex:7-18`), every fixed non-proportional affine pair.
- Saving: (log X)^{-c}, `c = δ/(6WA)`, δ=1/200, A≥1000, W≥10 absolute (`OAI/quantitative/07-spectral.tex:325-328`: "c=\frac{\delta}{6WA}>0. All three constants A,W,c are absolute."). Lichtman's reading: "A limit of optimizing their method suggests c ≈ 10^{-5}" (`L:93`).
- Uniformity in h: none. `introduction.tex:38-40`: "The implied constants need not be effective, and no uniformity for coefficients growing with \(X\) is asserted."
- Range of X: every real X≥3, "with no excluded scales" (`07-spectral.tex:328-329`).
- General multiplicative: **Theorem 1.2** (`introduction.tex:64-72`), qualitative o(N), f_1,f_2: ℕ→𝔻 multiplicative, one of them uniformly non-pretentious (`inf_{|t|≤N} D(f,χ n^{it};N)→∞` for each fixed χ, eq. (1.2), `introduction.tex:57-61`). "We make no quantitative rate claim for this class of functions" (`:78-79`). Möbius and mixed μ/λ: qualitative only (`OAI/qualitative/affine-corollaries.tex:359-363`: "For products containing a Möbius factor, this deduction gives convergence without a quantitative rate.").

## 2. Chain of reductions (Part I, quantitative)

Parameters `OAI/quantitative/01-setup.tex:33-41`: `L=(log X)^{1/A}`, `J=⌊δ log L/(6W)⌋`, `Y_i=L^{1-δ}e^{6Wi}`, `H_0=e^{L^{1-δ}}`, `η=e^{-J}`, `K=e^{4J}`.

| # | Step | Locator | Quote |
|---|---|---|---|
| 0 | Affine pair → shift h in a residue class mod l=a_1a_2 | `08-affine.tex:14-19` eq. (9.1) | "Multiplying the two affine arguments by a_2 and a_1, respectively, and using complete multiplicativity gives λ(a_1n+b_1)λ(a_2n+b_2)=λ(l)λ(ln+c_0)λ(ln+c_0+h)." |
| 1 | Target: Prop. 2.1, `F(X)=X^{-1}Σ_{n≤X}1_{n≡b (l)}λ(n)λ(n+h) ≪ (log X)^{-c}` | `01-setup.tex:7-18` | "The estimate holds for every real X, with no condition on gcd(b,l)." |
| 2 | Two disjoint prime populations: J "centered" supplies P_i (p≡1 mod 5, `Y_{i-1}≤log p<Y_i`, each of reciprocal mass in [W,2W]) and "padding" primes Q (p≢1 mod 5, p≤e^L), padding divisors q weighted u(q)=4^{ω(q)}, vertex weight w(n)=5^{ω_Q(n)} | `01-setup.tex:47-61, 97-105` | "The construction separates primes used for centering from primes used to supply those divisors." (`:26-27`) |
| 3 | Bins of divisors dq in multiplicative windows of width η with adapted cutoffs `T_j=Xe^{jη}`; Lemma 2.2 (mass retained) | `01-setup.tex:114-132` | "½SV_* ≤ S_0 ≤ SV_*." |
| 4 | Centered divisor sums C_j; the fully-divisible term returns F at the same scale | `01-setup.tex:156-178`, eqs. (2.6),(2.7) | "The substitution n=qdm turns it into (u(q)/qd) F(T_j/qd), Xe^{-η}<T_j/qd≤X." |
| 5 | Lemma 4.1 (Centering estimate): Σ_jC_j = S_0F(X) + O(SV_*(η+X^{-1}+η^{-1}2^JL^{-1/20})) | `03-analytic.tex:17-25` | "The resulting shift average saves more than L^{-1}, which pays for the number of bins." (`:29-30`) |
| 5a | Lemma 4.2 (Fourier bounds for rough integers): sup and L^4 norms of `B(θ)=Σ_{z∈Z}e(hzθ)/z` by a truncated inclusion–exclusion sieve | `03-analytic.tex:35-51` | "‖B‖_∞ ≪ L^{-0.99}, ∫|B|^4 ≪ D^{-1}L^{-3.96}." |
| 5b | Theorem 4.3 = Matomäki–Radziwiłł–Tao Thm 1.3 | `03-analytic.tex:127-138` | "sup_α ∫_0^Z |Σ_{x≤n≤x+H}λ(n)e(αn)|dx ≪ HZ(loglog H/log H + (log Z)^{-1/700})" |
| 5c | Lemma 4.4 (Correlation averaged over rough shifts) | `03-analytic.tex:145-156` | "|Y^{-1}Σ_{v≤Y}Σ_{z∈Z} z^{-1} 1_{v≡b_0(l)} λ(v)λ(v+hz)| ≪ L^{-21/20}." |
| 6 | Lemma 3.1 (Finite residue comparison): AC⁰ events of depth ≤20, size ≤exp(L^6) in residue equalities have integer-interval frequency = product-measure probability ± e^{-L^{10}} on intervals of length ≥exp(L^A/2). Proof by Braverman's theorem. Cor. 3.2 (scalar expansions), Cor. 3.3 (truncated weight) | `02-finite-law.tex:24-41, 43-52, 156, 215` | "We use Braverman's bounded-independence theorem … every t-wise uniform distribution on Boolean bits fools circuits of size m to error ε when t ≥ (log(m/ε))^{C(d_0)}." |
| 7 | Lemma 4.5 (Padding anti-concentration): `E* Σ_j ρ_j(n,d)^2 ≪ L^{-1}` | `03-analytic.tex:307-313` | "The constant is independent of d, W, and the location of the bins." |
| 8 | Lemma 4.6 (Deletion cost): removing high-degree sites, padding-heavy sites and rare "witness" sites costs `2^J(K^{-1}+L^{-100}+e^{-2WJ})+exp(-L^{0.9})` | `03-analytic.tex:421-432` | "This estimate holds for the integer averages defining C_j and C_j^∘." |
| 9 | Def. 5.1 (forward prohibited words, witnesses, deleted set 𝓑_j); Lemma 5.2 (count/elimination); Lemma 5.3 (density ≤exp(-½L^{1-δ}), depth-2 circuit) | `04-paths-trace.tex:39-58, 78-96, 127-135` | "on surviving positive paths of length at most s, … every tuple prime has consecutive occurrences and no nonempty subinterval has zero displacement." (`:68-70`) |
| 10 | Matrices A_d on blocks of M=⌈e^{103L}⌉ sites, non-backtracking lift `H_{d,d'}=1_{d≠d'}A_{d'}`; Theorem 5.4 (non-backtracking moment), k=⌊L⌋ | `04-paths-trace.tex:177-218`, eq. (5.2),(5.3) | "E‖H^k‖²_HS ≤ [K(C_2√W)^J]^{2k}." |
| 11 | Lemma 5.5 (Exact centering before absolute values): singleton primes integrate to a mixed difference ΔG of the deletion indicator | `04-paths-trace.tex:351-359` | "If G were independent of one singleton coordinate, centering in that coordinate would make the word expectation zero." (`:318-319`) |
| 12 | Discard exceptional words: Lemma 5.6 (many unlit), Lemma 6.1/6.2 (rank of lit-consistency congruences), Lemmas 6.3–6.5 (witness cover, active labels, elimination of the singleton class) | `04-paths-trace.tex:401-404`; `05-rank-witness.tex:24, 116, 236, 300, 359` | "a nonzero mixed difference forces many positive witnesses, and … these witnesses supply successively usable congruences on distinct prime labels." (`05:36-38`) |
| 13 | Count the rest: Lemma 7.1 (geometry of perfect blocks), Lemma 7.2 (forest coding, ≤exp(CJk) patterns uniformly in padding), Lemma 7.3 (padding sum ≤K^{2k}); completion | `06-forest.tex:42, 94, 266, 303-378` | "m_P ≤ Jk+S_1/2 … the numerical label sum is at most (2W)^{Jk+S_1/2}." (`06:336-345`) |
| 14 | Lemma 8.1 (transfer from non-backtracking spectral radius to the compressed adjacency norm, non-commuting self-adjoint B_i); Lemma 8.2 (weighted Schur rows); Prop. 8.3 | `07-spectral.tex:27-45, 97-105, 151-160` | "‖E(Σ_d A_d)E‖ ≤ K(C_3√W)^J" outside a fraction e^{-2k} of block origins. |
| 15 | Prop. 8.4 (testing against √w·λ, overlapping blocks → prefix sum) | `07-spectral.tex:187-194` | "|C_j^∘| ≪ SK(C_3√W)^J/L + e^{-L}." |
| 16 | Sum bins, divide by `S_0≥SV_*/2≥SW^J/2`, choose W | `07-spectral.tex:279-333`, eq. (8.10) | "|F(X)| ≪ η+η^{-1}2^JL^{-1/20}+2^J(K^{-1}+L^{-100}+e^{-2WJ})+(K/η)(C_3/√W)^J+e^{-L^{0.9}}+X^{-1}." |

Part II (general f, qualitative) runs the same skeleton with a fixed auxiliary scale B, two prime bands (core/center), Prop. 10.1 (Divisor graph estimate, `OAI/qualitative/graph-setup.tex:86-102`) and a contradiction with a persistent bias: "Taking the long limit with B fixed, and then increasing B, contradicts the bias" (`introduction.tex:238-239`).

## 3. Where the extra free variable comes from; what replaces logarithmic averaging

Tao's step and its cost — `TAO:152`: "The logarithmic averaging is unfortunately needed in our method in order to obtain an approximate affine invariance in the n variable; we do not know how to modify our argument to remove this averaging." `TAO:1076`: "The inability to specify the scale H in advance is a key reason why we were unable to remove the logarithmic averaging." `TAO:2360-2367`: "…by establishing some sort of expander graph property for the random graph G_{n,H} … there would be some chance of removing the logarithmic averaging. Unfortunately we were unable to establish such an expansion property."

The manuscript's replacement has three parts.

(i) **Scale-matched dilation instead of scale-averaged dilation.** The dilation `n=dq·m` sends a sum up to T to the correlation at cutoff T/(dq). Tao keeps T fixed and lets T/p range over many scales, which only a 1/n weight identifies. Here divisors are sorted into multiplicative bins `jη≤log(dq)<(j+1)η` and the j-th bin is summed up to its own cutoff `T_j=Xe^{jη}`, so every dilated copy lands on `(Xe^{-η},X]` and `F(T_j/(qd))=F(X)+O(η+X^{-1})` (`01-setup.tex:166-178`). `introduction.tex:15-16`: "Logarithmic weighting combines information from many multiplicative scales; an ordinary estimate must control the terminal scale itself." Lichtman's description, `L:87-88`: "OpenAI [18] found a clever argument to convert the logarithmic version to the original Chowla problem."

(ii) **The price: every one of the O(L/η) bins needs its own graph estimate, with a saving beating the number of bins.** Paid by the padding divisor q: a smooth 4^{ω(q)}-weighted divisor built from all primes ≤e^L outside the supplies spreads log(dq) so that one bin carries ≤K/L of a site's divisor weight (Lemma 4.5, `03-analytic.tex:307-313`). `introduction.tex:204-208`: "Padding controls the concentration of divisor weight in short multiplicative intervals. … the edge normalization gives a factor 1/L in the estimate for each interval, compensating for the factor L in the number of intervals."

(iii) **The free variable is a J-tuple of centered primes, and an expansion theorem is proved for it** (the property Tao could not establish). Object, `introduction.tex:188-191`: "comparison of the correlations at n,n+h and at dn,d(n+h) leads to a graph on the integers with edge displacement hd." Precisely (`04-paths-trace.tex:177-199`): vertices = integers of a block of length M=⌈e^{103L}⌉; for each label `d=p_1⋯p_J`, `p_i∈P_i`, a real symmetric matrix `A_d` with entry on the edge `n — n+hqd`, `(d,q)∈S_j`,

  `A_d(n,n') = L·u(q)·τ_j(n,d)τ_j(n',d)/√(w(n)w(n')) · 1_{q|n} · 1_{n≡bqd (l)} · ∏_{p|d}(1_{p|n} − 1/p)`.

The signed factor `1_{p|n}−1/p` has mean zero under a uniform residue mod p; q is an uncentered (positive) divisor; τ_j deletes high-degree, padding-heavy and witness sites.

Property proved: **square-root cancellation per centered supply in the operator norm of the compressed adjacency operator**, Prop. 8.3 (`07-spectral.tex:151-160`): `‖E(Σ_d A_d)E‖ ≤ K(C_3√W)^J` on all but an e^{-2k} fraction of blocks, against total edge mass ≥W^J. `introduction.tex:202-204`: "The centered supplies provide reciprocal mass at least W^J, while their contribution to the operator bound is only (C√W)^J, with an absolute C." It is obtained from the 2k-th Hilbert–Schmidt moment of the non-backtracking operator H with k=⌊L⌋ (Theorem 5.4) and the Ihara–Bass-type Lemma 8.1 ("No step commutes two distinct B_i", `07-spectral.tex:84`). The √W: "Among 2kJ tuple-prime occurrences there are at most Jk+S_1/2 distinct labels, since every nonsingleton occurs at least twice" (`04-paths-trace.tex:379-381`).

A second new device makes the residue model usable when the moduli exceed X: Lemma 3.1 via Braverman's theorem. `introduction.tex:213-218`: "the prime supplies grow with X, so averaging over their full joint period would not give a useful finite-scale estimate. We instead compare the residue tests used in the proof with independent residues, correcting their encoded bit law to exact bounded independence before applying Braverman's theorem."

Lineage stated by the manuscript (`introduction.tex:148-158`): high traces and recurrence constraints from Helfgott–Radziwiłł §2–7, composite steps and non-backtracking from Pilatte §2–13; "Our two graph arguments adapt these constructions to different weights and orders of limits."

## 4. Inputs

**Multiplicative side.**
- Matomäki–Radziwiłł–Tao short exponential sums, Thm 1.3 of [MRT15], quoted as Theorem 4.3 (`03-analytic.tex:127-138`); for general f, [MRT15] Thms 1.1, 1.3, 1.7 "supplies the short-interval estimates used here" (`introduction.tex:130-132`; Part II Theorem `thm:mrt`, `OAI/qualitative/analytic-transfer.tex:399`).
- PNT for the fixed modulus 5 with classical error (`01-setup.tex:65-72`) to size the supplies; a hand-made truncated inclusion–exclusion sieve for rough integers (`03-analytic.tex:73-113`: "For completeness, a finite inclusion–exclusion argument suffices here.").
- Non-pretentiousness of λ: [MRT15] Lemma C.1 + PNT in progressions, `inf_{|t|≤X}D(λ,χn^{it};X) ≥ ¼√(loglog X) − O_χ(1)` (`affine-corollaries.tex:268-278`).
- No zero-density estimate, no GRH, no Siegel-zero dichotomy, no sieve of Bombieri–Vinogradov type.

**Additive side.**
- A one-line circle-method identity, `(YD)^{-1}Σ_v∫_0^1 B(θ)F_v(θ)G_v(θ)dθ` (`03-analytic.tex:196-201`), split by the size of |B| using its L^4 norm; fourth-moment treatment "follows [Pilatte, Appendix C]" (`:31-32`). No Gowers norms, no nilsequences, no entropy decrement.

**Third side: combinatorics and complexity.** Trace/forest counting (`05`, `06`), spectral transfer (`07`), and Braverman's bounded-independence theorem for AC⁰ with the Alon–Goldreich–Mansour almost-to-exact correction (`introduction.tex:176-184`).

The graph estimate is function-free: `OAI/qualitative/graph-setup.tex:4-5`: "Its test functions are arbitrary bounded sequences; no multiplicativity enters its statement or proof."

## 5. Where λ=±1 and complete multiplicativity are used; Λ; primes

Uses of λ in Part I, complete list:
1. Dilation invariance of the product: `01-setup.tex:172-173`: "Here qd is coprime to l, and complete multiplicativity cancels λ(qd)²=1." This is the only place the sign is used: both endpoints of an edge carry the same factor λ(qd), which squares to 1. (Same sentence in EVEN: "the sign of a shared dilation occurs twice in a lifted correlation and cancels by complete multiplicativity", `EVEN:49-50`.)
2. The partial-centering terms, substitution `n=qd'v` (`03-analytic.tex:236-245`) — same identity — followed by MRT for λ (`:166-187`).
3. `|λ|≤1` in the test vector `f_t=√w·λ·1_{ω_Q≤400 log L}` with `N^{-1}Σ_t‖f_t‖²≤2MS` (`07-spectral.tex:201-209`).
4. Affine deduction (`08-affine.tex:14-19`).

Everything between (2) and (3) — finite law, deletion, trace, forest, spectral transfer — sees only residues. `03-analytic.tex:396`: "The event uses no value of the Liouville function."

Steps failing for Λ (推过):
- Step 4 of §2: `Λ(dqm)=0` for dq>1. There is no identity `Λ(n)Λ(n+hd)1_{d|n} ↔ Λ(m)Λ(m+h)`. The edge set at a prime vertex is empty: a prime n has no divisor dq, so `1_{q|n}∏(1_{p|n}−1/p)` reduces to the all-unlit scalar `±1/d` and n is not joined to anything by a lit edge.
- Step 5b: MRT for Λ at interval length `H=D∈[exp(L^{0.995}),exp(2L)]`, i.e. `H=exp((log X)^{o(1)})`, uniform in α: no analogue.
- Step 15: ℓ² testing. `‖Λ‖_2² ≈ X log X = X·L^A`, while the operator saving is `L^{-δ/(6W)}`.
- Step 0: no affine reduction.

What the texts say about twin primes, Goldbach, Λ:
- OpenAI Chowla manuscript: nothing. The words twin, Goldbach, von Mangoldt, parity problem do not occur in the TeX source (grep over all 18 files); "prime" occurs only as a label/divisor.
- Tao: `TAO:238-242`: "though as they rely in an essential fashion on multiplicativity at small primes, they unfortunately do not appear to have any bearing as yet on twin prime-type sums such as (1.2)."
- Pilatte: `PIL:163-166`: "The complete multiplicativity of λ is only used in Proposition 3.1 and in the proof that Theorem 2.4 implies Theorem 1.1. The only other property of λ we use is that it is 1-bounded."
- Helfgott–Radziwiłł, programme statement, `HR:5373-5378`: "Then one might be able to prove that λ(n+1)/n averages to 0 at almost all scales when n ranges over integers with ≤100 prime factors, say, or possibly even ≤2 prime factors. It is unclear whether that goal is realistic at this stage."
- Lichtman: `L:49-55`: "This can be regarded as a multiplicative analogue of the Hardy–Littlewood prime k-tuple conjecture … including the shifted prime problem for Σ_{p≤X} μ(p+2)." Theorem 1.2 (`L:106-110`): "Σ_{p≤X} μ(p+2) ≪_ε π(X)/(log X)^{1/2−ε}."
- Lü–Wang–Wu: `LWW:10-18` (abstract): "Σ_{p≤x} μ(p+2)=o(π(x)), or equivalently Σ_{n≤x} Λ(n)μ(n+2)=o(x). This is also a well-known model case for the parity problem in sieve theory. In this paper, we prove this conjecture." Remark 3 (`LWW:147-149`): "we here restrict the shift h_1 in (1.3) to the case h_1=2, which is closely related to the twin prime conjecture. One may generalize the shift to all h_1≍x under the Quasi-RH for Dirichlet L-functions."
- OpenAI EVEN: Theorem 1.1 (`EVEN:17-18`): "There are infinitely many primes p such that p−1 is squarefree and Ω(p−1) is even." `EVEN:26-27`: "Prime-factor parity is a classical obstruction in sieve theory: congruence information alone need not distinguish the two Liouville signs."

How one factor Λ is admitted in LWW/Lichtman (证过 in those sources): Vaughan's identity on the prime side (`LWW:206-224`, Prop. 2.1; `L:744`, Prop. 5.2), Type I by Bombieri–Vinogradov for μ, Type II `Σ α_mβ_n μ(mn+2)W(mn+2)` (`LWW:920`, eq. (4.1)). Multiplicativity is spent only on the shifted factor: "Writing mn+2=ah, we have μ(ah)=(−1)^K μ(h) … when (a,h)=1" (`LWW:970-971`, §4.1), a = product of K primes drawn from intervals P_i dividing mn+2. Cauchy–Schwarz then gives a "determinant equation bmn−ars=a−b" (`L:281-284`, eq. (2.8)) and a 2-dimensional near-diagonal operator on primitive lattice vectors (`L:342-344`). `L:309-310`: "Notably, neither source of saving requires cancellation in the coefficients' signs." With Λ on both sides there is no factor from which to draw the primes a.

## 6. Reflected pattern λ(n)λ(N−n)

Text: no statement. The manuscript treats `a_1,a_2≥1` only (`introduction.tex:23`) and disclaims growing coefficients (`:38-40`). Lichtman Remark 11.1 (`L:2202`) reverses the sign of a fixed shift (`μ(mn−1)`), not a reflection in n. The closest statement is LWW Remark 3 (shift `h_1≍x` for `Λ(n)μ(n+h_1)` under quasi-RH; no proof given).

Reasoning (推过). Under `n→N−n` the dilation acts on the target: `Σ_{n<dN, d|n} λ(n)λ(dN−n) = Σ_{m<N} λ(m)λ(N−m) =: G(N)` exactly, for every d. Step by step:

- Step 4 (full divisibility): survives and improves. No bins, no cutoff matching, no η error: every dilate returns G(N) itself. The graph has vertices [1,D·N] and edges `n ~ dN−n` for `d|n`; `p|d ⇒ n'≡−n (p)`, so divisibility by the label is still shared by both endpoints and `A_d` is symmetric. Two steps give translations `n → n+(d'−d)N`.
- Steps 6–14 (finite law, deletion, trace, forest, spectral transfer): residue-only. The offsets `ξ_i` become alternating sums `±x+(Σ±d_i)N`; p∤N plays the role of p∤h. Block localisation (M>R_L, `07-spectral.tex:254-271`) is void because the displacement is the whole range, and it is not needed: the reflected sum is a complete sum with no prefix error.
- Step 5 (centering): **fails.** A term with the supplies in I unlit is, after `n=qd'v`, `Σ_z z^{-1} Σ_{v<zN} λ(v)λ(zN−v)` over rough z∈[D,2D): a Liouville–Goldbach sum averaged over the ≈D·L^{-0.99} targets zN among D·N integers. Fourier form: `∫ S(θ)² B(Nθ) dθ`, `S(θ)=Σ_{v<2DN}λ(v)e(vθ)`. The split by |B| gives `‖B‖_∞·sup|S|·(|E|·DN)^{1/2}`, which against the trivial bound `DN·L^{-0.99}` requires `sup_θ|S(θ)| ≪ (DN)·N^{-1/2}·L^{-C}` with `D=N^{o(1)}`: square-root cancellation in a full exponential sum at every θ including major arcs. GRH gives `(DN)^{3/4+ε}` on minor arcs. The shifted proof is saved here by translation structure in the strict sense: the unlit terms are correlations averaged over ≥exp(L^{0.995}) shifts at a fixed long range of v, which is MRT territory; the reflected analogue is an average over a set of targets of relative density 1/N.

So the dichotomy for the reflected pattern is: dilation and expansion transfer, the analytic transfer (centering) does not. The centering error is the place where "averaged over shifts" enters, and for Goldbach it becomes "averaged over multiples of N", which carries no averaging.

## 7. The saving and its limits

Arithmetic of c (`07-spectral.tex:283-327`): after dividing by the mass `S_0≥SW^J/2`, the spectral term is `(K/η)(C_3/√W)^J`; with `K=e^{4J}`, `η=e^{-J}` and W chosen so that `e^5C_3/√W≤e^{-1}` (eq. (8.11)) every term is ≤e^{-J}, and `e^{-J} ≤ e·L^{-δ/(6W)} = e(log X)^{-δ/(6WA)}`.

Limits (证过 for the constraints, 推过 for the reading):
- `J·W ≲ δ log L`: the supplies occupy `log p∈[L^{1-δ},L]`, total reciprocal mass ≈(δ/4)log L, each supply needs mass ≥W (`01-setup.tex:36-43, 84-95`). Saving per supply is `C/√W` with C absolute, so the exponent is ≍(log W)/W·δ/6 in L.
- `L=(log X)^{1/A}`, A≥1000 and `A>C_1+20` from the Braverman comparison (`02-finite-law.tex:25-33`; `07-spectral.tex:295-297`).
- MRT's `(log Z)^{-1/700}` enters only as `L^{-0.8}` (`03-analytic.tex:183-186`) and is not the bottleneck.
- Pilatte's structural cap for the dilation method, `PIL:160-161`: "The exploitation of multiplicativity using an idea of Tao [22] also separately appears to limit our saving to a small power of log x, because a typical integer has O(log x) divisors."

Lichtman's exponent 1−ε and its cap (`L:163-214`): prime windows `(y,y²]` inside `[exp(L^α),exp(L^β)]`, `0<α<β<1/2`; n "typical" if ≥3k windows contain a prime factor, else "exceptional". Typical side: saving L^{-A} for every A (eq. (2.4), `L:203-205`). Both exceptional: bounded by a sieve with no cancellation, `Σ E(n)E(n+1) ≤ xL^{-2(β−α)+o(1)}` (eq. (2.3), `L:196-199`). "Taking α=ε/8 and β=1/2−ε/8 gives 2(β−α)=1−ε/2" (`L:213`).

Power saving needs (推过): (a) cancellation, not a sieve bound, on pairs where both n and n+1 lack prime factors in the inspectable window — the both-exceptional set; pushed to the end this set is the twin almost-primes of density (log x)^{-2}, and a saving below (log x)^{-2} is a parity statement on them; (b) a window reaching β≥1/2 (the Bombieri–Vinogradov/Type I boundary in Lichtman's §5, `L:236-239`); (c) one-point input of power strength (RH/GRH, available in this project as theorems) in place of Vinogradov–Korobov (`L:300-302`). (c) is in hand; (a) is the wall.

## 8. Follow-ups

| Source | Adds | Locator and quote |
|---|---|---|
| Lichtman 2611.28392 | `Σ_{n≤x}μ(n)μ(n+1) ≪_ε x/(log x)^{1−ε}`; `Σ_{p≤x}μ(p+2) ≪_ε π(x)/(log x)^{1/2−ε}`; remainder `π(x)/(log x)^{1/2−ε}` for smooth shifted primes `P^+(p−1)≤x^{1/u}`. Method: typical/exceptional split, Vaughan on μ(n), Type II by a determinant graph on primitive vectors. Higher points: none. | Thm 1.1–1.3, `L:95-127`. `L:56-57`: "Chowla's conjecture was recently resolved in the case k=2 by OpenAI [18], and remains open for all k≥3." `L:101-103`: "The proof techniques apply equally with the Liouville function λ in place of μ, and with an arbitrary fixed shift n+h." |
| Wang–Yi 2610.16394 | Joint law of `(Ω(a_1n+b_1),Ω(a_2n+b_2))` is the product law, total-variation error `O((logloglog N)^{5/2}/√(loglog N))` (k=2 of Charamaras–Richter); `f(T^{Ω(n)+Ω(n+1)}x)` equidistributes in uniquely ergodic systems. Uses the OpenAI theorem as a black box for large frequencies. | Thm 1.2 `WY1:72-80`, Thm 2.1 `WY1:123-125`, Thm 1.3 `WY1:93-98`. `WY1:102-104`: "For the large frequencies, we will use a uniform pretentious-distance estimate in [12] and the results in [7]." |
| Wang–Yi 2609.14492 | Dynamical versions of the *averaged* results (MRT averaged Chowla, Lichtman's average over primes, Lichtman–Teräväinen HLC on average) and of Tao's logarithmic theorem; cites the OpenAI theorem and LWW as context. No new unaveraged statement. | Abstract `WY2:4-18`; `WY2:50`: "For k=2, (1.2) is recently proved in [32]." |
| Guo 2608.23500 (1 Sep 2026, predates) | Logarithmic two-point bound `(log x)^{1−c}` for all shifts h≤x outside a sparse exceptional set; under GRH uniformly in h with no exceptions. Still logarithmic. | Abstract `G:4-29`; `G:48`: "It remains open even at h=1." |
| Lü–Wang–Wu 2610.20242 | `Σ_{p≤x}μ(p+2)=o(π(x))`; density ½ for each sign among squarefree p+2. | Thm 1 `LWW:134-137`, Thm 2 `LWW:159-170`. |
| OpenAI EVEN (17 Sep 2026), OpenAI "Poisson–Dirichlet law for prime predecessors" (24 Sep 2026) | Infinitely many p with μ(p−1)=1; PD(1) law for the prime factors of p−1. Source of the determinant/dilation-graph Type II machinery used by LWW and Lichtman (`L:308`: "This refines the determinant framework of OpenAI [19] and Lü–Wang–Wu [11]"). | `EVEN:17-18`; `CONTENTS.md:262-291` entry 011. |
| Hughes | Not found. | — |

Sarnak's Möbius disjointness: no opened source proves anything on it. LWW cites Sarnak's Problem 5.2 on λ(p+h) (`LWW:125`, `LWW:151-153`). Sign patterns: see §9. General multiplicative functions: only the manuscript's own Theorem 1.2; LWW Remark 1 (`LWW:139-141`): "very likely applicable to general bounded multiplicative function f, with f satisfying the Bombieri–Vinogradov type."

## 9. In sieve-parity language

The Chowla manuscript contains no statement about a_n versus a_n(1+λ(n)) inside a sieve, no statement on integers with a fixed number of prime factors, and no conversion to primes. Its statement in parity terms is its first paragraph (`introduction.tex:6-8`): "the correlation measures whether the two prime-factor counts have the same parity more often than different parities on the full initial interval."

What is proved, by source:
- Length-2 sign patterns (推过 from Thm 1.1 and the PNT with classical error): for each (ε_1,ε_2)∈{±1}², `#{n≤X: λ(n)=ε_1, λ(n+h)=ε_2} = X/4 + O_h(X(log X)^{-c})`. In particular n and n+h both have an odd number of prime factors for a set of n of density exactly 1/4.
- Joint distribution of the counts themselves (证过, WY1 Thm 1.2/2.1): `Σ_{k,j}|d_N(k,j)| ≪ (log L)^{5/2}/√L`, L=loglog N. A single cell (Ω(n)=k, Ω(n+1)=j) has mass ≲1/L, below the error; the theorem carries no information for fixed k, j.
- One prime, one parity (证过, LWW Thm 2, `LWW:159-170`): `#{p≤x: μ(p+2)=κ} = (½∏_{p>2}(1−1/(p(p−1)))+o(1))π(x)`, κ=±1. (证过, EVEN Thm 1.1): infinitely many p with p−1 squarefree and Ω(p−1) even. These are statements "n prime and n+2 has odd/even number of prime factors", the count unbounded.
- Length-3 patterns, fixed number of prime factors on either side, Λ(n)Λ(n+h): nothing in any opened source.

Reading against this project's adversaries (推过): the two-point theorem and all follow-ups are `passes` in `world:MF` and `world:W2` (`x/rev/adversary.json`). A parity twist `1−tλ(n)λ(n+h)` confined to pairs with both sides mark-free moves the Chowla sum by at most the both-mark-free density `L^{-2θ}`, θ<1/2. Lichtman's proof has exactly this shape: its saving `2(β−α)<1` *is* the both-exceptional density, bounded by a sieve, never by cancellation. The OpenAI saving `(log X)^{-10^{-5}}` is far above it. In all these proofs the sign cancellation is produced on integers carrying a prime divisor in the working window (the divisor is the handle the dilation pulls), and the complement — the mark-free integers, which contain the primes — is paid for by its density.

---

## My reasoning

### (a) The idea for a mathematician outside the area  [my reasoning]

The Liouville function is invariant, up to a sign that cancels in a product of two values, under multiplying n and its shift simultaneously by any integer d: the pair (m, m+h) and the pair (dm, dm+dh) have the same product. So the single number one wants to bound, the correlation at shift h up to X, equals the correlation at shift hd restricted to multiples of d up to dX, for every d one cares to pick. Averaging this identity over a large, cleverly weighted family of d rewrites the unknown as a quadratic form ⟨λ, Aλ⟩, where A is the adjacency operator of a graph on the integers joining n to n+hd whenever d divides n. If "d divides n" behaved like a coin of bias 1/d independent of everything, A would be a small perturbation of a multiple of a fixed matrix; so one subtracts the bias (replacing the indicator of p|n by itself minus 1/p for selected primes p of d) and is left with two tasks. The subtracted part is a correlation averaged over many shifts, which the Matomäki–Radziwiłł–Tao theory of multiplicative functions in short intervals already controls. The centered part is a random-like signed matrix, and its operator norm is shown — by counting closed non-backtracking walks of length about (log X)^{1/1000}, a trace-method computation of the type used for random matrices — to be the square root of its trivial size for each centered prime coordinate. Any bounded vector, λ in particular, then gives a small quadratic form. Earlier versions of this strategy proved only a logarithmically weighted statement because dilation by d moves the cutoff from X to X/d; the new proof sorts the multipliers d into thin size classes, gives each class its own cutoff so that all copies land on the same X, and adds a second, uncentered, smoothly distributed "padding" divisor so that no single size class is too heavy. A theorem from circuit complexity (bounded independence fools constant-depth circuits) is used to justify treating divisibility by primes far larger than any power of log X as independent coin flips on an interval that is much shorter than the product of the moduli. The parity barrier is not attacked: it is bypassed, because the proof never isolates integers with few prime factors — it uses the prime factors of a typical integer as handles, and λ only as a bounded vector that is exactly dilation-invariant.

### (b) Properties of λ consumed, and substitutes for Λ / 1_P  [my reasoning]

| # | Property | Where | Substitute for Λ or 1_P |
|---|---|---|---|
| 1 | Complete multiplicativity with unimodular values, used as `λ(dm)λ(d(m+h))=λ(m)λ(m+h)` | `01-setup.tex:172-173`; `03-analytic.tex:236-245`; `08-affine.tex:14-19` | None. `Λ(dm)=0`. One-sided substitute exists: keep the identity on the *other* factor and expand the prime factor by Vaughan (LWW, Lichtman) — admits `Λ(n)μ(n+2)`, not `Λ(n)Λ(n+2)`. |
| 2 | A typical argument has prime divisors in every prescribed window (vertices have edges; `w(n)=5^{ω_Q(n)}`, labels d|n) | graph definition `04-paths-trace.tex:182-187`; Lichtman's "typical" `L:172-173` | None. A prime is an isolated vertex of every divisor/dilation graph; primes are 100% "exceptional"/mark-free. This is the same fact as #1 seen from the graph. |
| 3 | Fourier uniformity in almost all very short intervals, `H=exp((log X)^{o(1)})`, uniform in α (MRT Thm 1.3) | `03-analytic.tex:127-138, 166-187` | Not available for Λ−(sieve model) at this length. Under RH/GRH: variance of primes in almost all intervals of length ≥(log X)^{2+ε} (Selberg) covers α in major arcs only; uniform-in-α at this length is open. Needed only for the centering error, which for Λ does not arise in this form because #1 already failed. |
| 4 | `|λ|≤1`: ℓ² norm equals ℓ¹ norm, so an operator-norm bound with saving `L^{-c}` suffices | `07-spectral.tex:201-209` | Λ has `‖Λ‖_2²/‖Λ‖_1 = log X`; 1_P has density 1/log X. An expander bound must then beat (log X)^{-1} per factor, (log X)^{-2} for two; the dilation method is capped at a small power of log by divisor counts (`PIL:160-161`). No substitute. |
| 5 | Non-pretentiousness, `D(λ,χn^{it};X)≥¼√(loglog X)` uniformly for |t|≤X | `affine-corollaries.tex:268-278` | Not applicable (Λ is not multiplicative). The analogous statement "Λ minus its W-tricked model is Fourier-uniform" is true on long intervals and is not what is consumed. |
| 6 | Real sign ±1 | only inside #1 (`λ(qd)²=1`) | Part II removes it: complex f with |f|≤1, at the cost of the rate. Irrelevant for Λ. |

The proof consumes nothing about λ that 1_P possesses except boundedness, and boundedness of 1_P is useless at density 1/log.

### (c) Shortest additional statements for twin primes / binary Goldbach  [my reasoning]

Two-point Chowla as proved (`Σ_{n≤X}λ(n)λ(n+h) ≪ X(log X)^{-c}`, also with c=1−ε) is not a member of any shortest list: it holds in `world:MF` and `world:W2`, where twin primes and Goldbach fail at t=1. The lists below say what must be added; the first route does not use two-point Chowla at all.

**Route P (one-sided, through the Hardy–Littlewood–Chowla case k=ℓ=1).** Asymptotic-sieve implication of Bombieri type [recalled, not opened this round: Bombieri 1976; Friedlander–Iwaniec, Opera de Cribro ch. 16].

| | Statement | Status |
|---|---|---|
| P1 | Level of distribution `x^{1−ε}` for primes in the single residue class −2 mod d (twin) or N mod d (Goldbach), d≤x^{1−ε}, well-factorable weights allowed | Open. GRH (theorem here) gives 1/2. Plausible; not a parity statement. |
| P2 | Rough-restricted parity cancellation with one prime: `Σ_{p≤x, P^-(p+2)>x^{δ}} λ(p+2) = o_δ(π(x)/log x)` for each fixed δ>0 (Goldbach: p<N, N−p) | As hard as the original. It is the LWW theorem restricted to the mark-free rows and sharpened from `o(π)` (best: `π·L^{-1/2+ε}`) to below the mark-free density `1/(δ log x)`. In LWW/Lichtman these rows are the exceptional set and are bounded by a sieve. |

P1+P2 ⇒ asymptotic for twin primes; with residue N and `N−p`, for Goldbach. For Goldbach P2 further needs the shift of size N: LWW Remark 3 asserts the unrestricted `Σ_{p<N}μ(N−p)=o(π(N))` under quasi-RH `[依赖预印本: LWW Remark 3, 无证明正文]` — plausible, and it is the `passes` half.

**Route C (two-sided, the only route in which a Chowla-type sum appears).** Exact identity for `R=1_{P^->x^{1/3}}`: on (x^{1/3},x], `1_P(n)=R(n)(1−λ(n))/2`. Hence

  `#twin = ¼(R_{00} − R_{10} − R_{01} + R_{11})`, `R_{ab}=Σ_n R(n)R(n+2)λ(n)^aλ(n+2)^b`.

| | Statement | Status |
|---|---|---|
| C1 | Asymptotic for `R_{00}` (pairs with both entries x^{1/3}-rough) | Open; beyond the fundamental lemma; follows from two-dimensional level of distribution of EH type. Plausible. |
| C2 | `R_{10}, R_{01} = o(x/log²x)` | As hard as the original (given C1 and C3, equivalent to it). |
| C3 | `R_{11} = o(x/log²x)`: two-point Chowla restricted to both-rough pairs, saving below the density of the set | As hard as the original. This is `world:W2` at t=1 stated as a sum. The proved theorem has saving exponent ≤1−ε on the unrestricted sum and treats exactly this subset by absolute values. |

For Goldbach replace n+2 by N−n throughout; C3 then additionally needs the reflected pattern, for which §6 shows the centering step has no averaged input.

**What two-point Chowla technology contributes that is new for this project** (灵感):
1. A proved expander theorem for divisor graphs at a specified scale (Prop. 8.3 / Prop. 10.1), function-free. Any sequence that is dilation-covariant on one side can be tested against it.
2. The scale-matching device (bins with adapted cutoffs + padding anti-concentration) removes logarithmic averaging in any dilation argument; for the reflected pattern it is not even needed, the dilated sums return G(N) exactly (§6).
3. Braverman-type transfer from integer intervals to independent residues for moduli beyond the period — usable for any AC⁰-describable sieve event with primes up to exp((log X)^{1/A}).
4. The failing step for Goldbach is isolated: an estimate for `Σ_{z rough, z~D} z^{-1} Σ_{v<zN} λ(v)λ(zN−v)`, D=exp((log N)^{o(1)}) — "Liouville–Goldbach averaged over rough multiples of N". With it, the function-free graph estimate would give `Σ_{n<N}λ(n)λ(N−n)=o(N)` (still `passes` in W2).
