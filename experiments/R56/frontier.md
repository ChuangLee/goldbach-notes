# R56 · Chen-side frontier of binary Goldbach, December 2026 — methods

Read 2026-12-17. Full text read (arXiv PDF): 2612.04463, 2612.02559, 2606.05224, 2612.04863, 2610.15559, 2610.15784, 2607.27282, 2611.18825. Abstract only: 2610.26756, 2608.14777, 2605.19566, 2605.17825, 2611.38910, 2612.07562, 2606.29559, 2512.23534, 2612.15815. Cited inside the papers and not opened (aiXiv/Zenodo/notes): Chan (1+1.75), Zhu (1+1.70845), Su–ChatGPT (1+1.73808), Wei (1−1.67440). All seven listed sources exist. Machine index: `frontier.jsonl`.

Notation: H_N = C_N·N/(log N)², C_N = C_2·∏_{ℓ|N, ℓ>2}(ℓ−1)/(ℓ−2). In these units the Hardy–Littlewood count of p with N−p prime is 2·H_N.

---

## S1 · arXiv:2612.04463 — Guo, Li, Luo, Shen, Yan, "An explicit threshold for 1+1.70 in Goldbach's problem and a bound for all even integers" (2 Dec 2026)

**1. Statement and scale.** Definition 1.1: "let D_b(N) count the primes p < N for which N − p is prime, or N − p = rq with primes r ≤ q and r ≤ q^b. The Li–Liu exponent is α := 1 + b". The number 1.7 bounds **1 + log r / log q**, r the smaller and q the larger prime factor of the semiprime N−p. It is not a weighted count of prime factors and not an average. Intro: "The value α = 1 requires a prime remainder and α = 2 permits every semiprime." (1+1) in this scale is b = 0, i.e. r = 1.
- Theorem 3.12: for every even N ≥ E_7(14000) (E_1(t)=10^t, E_{j+1}=10^{E_j}; a tower of seven 10s topped by 14000), D_{0.699998}(N) > (3439258/10^12)·H_N.
- Theorem 4.1: "Every even integer N ≥ 4 has D_{2499/2500}(N) > 0", i.e. 1+1.9996 for all N; also D_{2499/2500}(N) > 0.00000775972·H_N for log N ≥ 42.83.
- Intermediate: Theorem 2.5 / 3.7 (b = 0.737365562, coefficient 6.408362·10⁻⁹), Theorem 3.10 (b = .7077, .00036139), Corollary 3.11 (b = .708371). Corollary 5.2: twin side p+2 = rq with r ≤ q^{0.699998}, inherited from Wei's 1−1.67440.

**2. Chain.**
- Exact identity (1): D_b(N) = D_{1,2}(N) − B_b(N), B_b = #{p : N−p = rq, q^b < r ≤ q}. Lower bound for D_{1,2}, upper bound for B_b, subtract. "The two terms have the same arithmetic normalization."
- Lower bound: Chen-type weighted sieve with band weights. §2.1: eight bands on [.090,1), 10·W(n) = 8 + 2·1{n_0=0} − Σc_i n_i + Σc_ij n_i n_j + Σc_ii·C(n_i,2); Lemma 2.1 gives D_{1,2} ≥ Σ_p {W − T − 1_{Ω≥3}[W−T]_+}. Ordinary terms by the linear (Rosser–Iwaniec) sieve functions F, f with Buchstab iteration ("26 ordinary iterations", feedback formulas of Chan App. E); the Ω ≥ 3 positive part by Chen's switching: "The switched upper-sieve constant for a complete product of primes is K := 6.76099103". Result, Proposition 2.2: D_{1,2}(N) > 2.05987786939…·H_N.
- Upper bound for the excluded sector, Proposition 2.3 (3): B_b/H_N < 6.76099103·e^{10⁻⁷}·(log(1/b) + 5.4/log N) + small corrections. The sector mass is the angular integral ∫_{b/(1+b)}^{1/2} dt/(t(1−t)) = log(1/b); "The width of the excluded region therefore enters the proof as a logarithm."
- For 1.70 (§2.3–2.4, §3.4): Zhu's twelve-band weight (base 18, roughness N^{100/1149}), refined to 25 labels, 190 signed coefficients; new step: "The improvement in the positive double-marked rows comes from a second application of Buchstab's identity", S_3(v) = S_3(u) − Σ_{N^u ≤ ℓ < N^v} S_4(log_N ℓ), "an upper sieve for S_3(u) and a lower sieve for the four-mark counts give a lower bound in the original double-marked row" (Table 2, eight rows, 37,884 parent boxes). Final arithmetic (proof of Thm 3.12): (94.34639926988061 − 50.61008897929524 − 1.14535255548448)/18 − 1/25000 = 2.366124…, minus 6.633776680679·log(500000/349999) = 2.366120…, leaving 3.439258·10⁻⁶.
- Distribution input: level beyond 1/2 for the fixed residue N with three independent modulus factors. Proposition 3.1 (= Chan, Prop. 3.2) under (9)–(10) with ϑ = 7/32 (Kim–Sarnak); level exponent v(t) = min{(1+t)/2, 57/64 − 3t/2} for t < 57/224, else 1/2 (§2.1). Proof by the dispersion method and sums of Kloosterman sums S(m z̄, N y; c): "The two spectral expansions are at ∞ and 1 for Γ_0(z)", Drappeau's signed formula, a large sieve for exceptional Maass forms (Lemma 3.3; Pascadi cited). Below 1/2: Siegel–Walfisz-type input (11).
- Explicit threshold: (11) is made effective by GRH for Dirichlet L-functions used as a theorem: "The auxiliary progression input follows from the theorem that L(s, χ) ≠ 0 for every Dirichlet character and every ℜs > 1/2" (§3.1, Lemma 3.2). Lemma 3.4 gives the two parameter columns (N ≥ E_7(500) for six updates, N ≥ E_7(14000) for ≤ 430 updates).
- Theorem 4.1 chain: squarefree Chen estimates of Li–Shen (S2) for log N ≥ 42.83 with quadratic/triangular/unweighted weights on [42.83, 980], [980, 4600], [4600, ∞); 1,904 closed cells; exclusion of q^{2499/2500} < r < q by a large-sieve count (16); "the ratio of the weighted exclusion to the available lower bound is less than 0.998870632"; below 4·10^18 the Oliveira e Silva–Herzog–Pardi verification "supplies r = 1".

**3. Limit.** The paper contains no statement on parity or on why 1+1 is out of reach (the word "parity" does not occur). The optimisation stops at b = 0.699998 because the certified lower coefficient 2.366124 equals K'·log(1/b) with K' = 6.633776680679 at b = 0.6999976; the surplus is 3.4·10⁻⁶ H_N. For the earlier weight it stops at 0.737365562 (2.05987787 vs 6.76099103·log(1/b)). At b → 0 the subtracted term K·log(1/b) diverges.

**4. Hypotheses.** GRH for Dirichlet L-functions used as an external theorem ([18, item 3], "Its proof has a Lean kernel check"); it yields the explicit N_0 and feeds Theorem 4.1. It does not move the exponent: Zhu's 1.70845 and Chan's 1.748 are stated without it, with ineffective thresholds. ABC: not used. With GRH as a theorem the result is exactly as stated.

**7. Beyond a classical sieve.** (i) Prop. 3.1 is a trilinear-moduli dispersion estimate with spectral input (Kuznetsov, exceptional eigenvalues, Kim–Sarnak 7/32) — arithmetic of the moduli, not of N−p. (ii) Chen's switching: the Ω ≥ 3 remainders are re-sieved from the other side (N − n, n a product of marked primes), a bilinear rearrangement. No exceptional character (removed by GRH), no sign of a multiplicative function, no Chowla, no additive energy.

---

## S2 · arXiv:2612.02559v2 — Nero Ziyu Li, Zihao Shen, "The global 1+2 Goldbach conjecture" (1 Dec, v2 14 Dec 2026)

**1. Statement.** Theorem 3.2: "Every even integer N ≥ 4 can be written in one of the forms N = p + q, N = p + qr (q < r), where p, q, r are primes." Theorem 3.1 (quantitative): for every even N ≥ 4 at least N/(4·10^11 log² N) distinct primes p have N−p prime or a product of two distinct primes, with a prime factor exceeding N^{3/10}. Also (2.1): Σ_p (N−p)·W_N(N−p) ≥ N²/(2·10^11 log² N) for the single integer weight W_N of Definition 2.2.

**2. Chain.** Chen's weight and switching throughout: "His weighted sieve and switching argument remain at the heart of our proof." Pointwise inequality Lemma 2.4: Σ_{Ω(m)≤2} w(p) ≥ S − ½(D + E_{y+1}) − ½T (S sifted sum at Z, D counts prime divisors in [Z,Y), E prime squares, T three-prime products handled by the switched sieve). Distribution input: GRH for Dirichlet L-functions as a theorem, replacing Bombieri–Vinogradov so that every error is explicit: "To bound this first moment we use the nonvanishing of Dirichlet L-functions of every positive modulus in ℜs > 1/2". Level used in the tail: log D_U ≥ 0.483·log N, z = ⌈N^{1/11}⌉ — below 1/2; no Kloosterman input. New ingredients: the first moment A(N) = Σ (N−p)/N as common currency for two different sieve data sets; keeping N fixed in the switched congruences and varying only the weight argument X ("After multiplication by the square of that argument the switched sum is convex", Lemma 2.7); Lemma 2.5 extends an ordinary window to the right by paying for extra prime squares.

**5. Finite range and Lean.**
- 4 ≤ N < 2628072000000: binary Goldbach itself (verification through 4·10^18 [14]); the larger prime q ≥ N/2 > N^{3/10} gives Theorem 3.1 (§3). In the Lean proof: "it uses Glazer's verification through 180456514560 [24] and the twelve arithmetic progressions of [22] up to 2628072000000."
- 2628072000000 ≤ N < 4·10^18 (§2.2): ledger of the Change of Basis Project [22], rows 98–1004; "using 151 of the 687 ordinary windows and 132 of the 907 switching bounds"; 190 intervals, "46 require a single switching estimate and 144 use a pair"; cutoffs 19 ≤ Z ≤ 59, y+1 ≤ ZY³; required margin 1/1000 in units N·V_N(Z)/6; tightest interval [7252100559043, 9531332163312] with margin 10009/10^7. Error terms: explicit character expansions with a fixed conductor cap, constants such as (3/5 − 115/386)√N per principal character.
- 4·10^18 ≤ N ≤ 10^25000 (§2.3): sieve estimates of Luo–Song [23], fine cover log N ∈ [42.83, 3685], coarse cover [3684, 57600]; (2.4) A(N) ≥ N/(6·10^10 log N)·∏(1 − 1/(q−1)), (2.5) product ≥ 1/log N.
- N ≥ 10^25000: linear sieve F, f in closed form; combined coefficient 0.9986 − 0.00375 − 0.803578 = 0.191272 > 0.19; Bochner kernel bounded by 4.7.
- Overlap: the sieve reaches down to log N ≥ 42.83 < log(4·10^18) = 42.8328 (Lemma 2.1).
- Lean contents: "We have formalised Theorem 3.2, the quantitative bound and the weighted sieve inequality in Lean. The Lean proof deduces Theorem 3.2 from the positivity of the weighted sum." Tail in Lean uses the 128-subinterval upper sum of [23] instead of the integral. Dependencies: Alpöge's Lean GRH [20], GRHCompact (Lean 4.36) [21], [22] kernel-checked finite-range Chen theorem under GRH, [23] Lean 4 formalization for N ≥ 4·10^18. Repository: github.com/Nero-17/Global-Goldbach-1-plus-2.

**3. Limit.** One sentence only: "Among the 1 + k problems with k a positive integer, only 1 + 1 remains." No parity discussion.

**4. Hypotheses.** GRH (Dirichlet) as theorem; with it the statement is unconditional. Earlier thresholds quoted: exp(exp(32.7)) unconditional (Bordignon–Johnston–Starichkova), exp(exp(14)) and exp(exp(13.375)) under GRH. ABC not used.

**7.** Switching only. No exceptional character (GRH), nothing bilinear beyond switching.

---

## S3 · Fractional Chen-type family, 2026

**S3a · arXiv:2606.05224v2 — Jiamin Li, Jianya Liu, "Theorem (1+1.9) on the Goldbach Conjecture" (v2 8 Aug 2026).** Origin of the scale.
1. "Proposition (1 + a). Fix 1 ≤ a ≤ 2. Every sufficiently large even integer N can be written as N = p + rq, r ≤ q^{a−1}, where r is either 1 or prime, and p, q are primes." "if a = 1, then r = 1 and we essentially recover the binary Goldbach Conjecture". Theorem 1.1: D_{1,1.9}(N) > 0.0004·C(N)N/log² N. Theorem 1.2: twin (1−1.75), coefficient 0.036. Theorem 1.3: WEH(0.999) ⇒ (1+1.4) with 0.062; Theorem 1.4 twin (1−1.4).
2. Linear sieve in Iwaniec's well-factorable form (§2.2, (2.12)); a twelve-term weighted inequality from multiple Buchstab iterations (§4); Chen switching with the Pan–Ding weighted mean value theorem (Lemma 3.1): "the classical Bombieri–Vinogradov theorem cannot handle the error terms arising from the switching principle." Beyond 1/2: Lemma 3.4 (Wu's combination of Fouvry, Fouvry–Grupp, BFI) with level table θ(ν) up to (6−5ν)/10, and Lemma 3.5 uniform in |a| ≤ X: "This is the first result, which is valid uniformly for |a| ≤ X and has the level of distribution > 1/2." Pascadi's 3/5 is excluded: "the stated improvement applies only to the upper bound sieve, not the lower bound sieve."
3. Authors' own limits (§8). §8.2.1: "applying the switching principle yields only upper bounds, never lower bounds." Without switching, (8.2): g := (2/e^γ)∫_τ^{1/2} u⁻²F((1/2−u)/u)du = +∞, "Chen's switching principle plays an indispensable role". §8.2.2: level sensitivity is uneven — G_1 gains 14.87710 → 14.87851 under EH, G_3 halves from 8·log(10/9) to 4·log(10/9). §1.5: "for a < 1.5, the combinatorial structure of Propositions (1 + a) and (1 − a) becomes more intricate. This indicates that once the level of distribution increases, the nature of the problem changes." §8.2.3: "The calculus of variations cannot help us find the most suitable sieve function and parameters." Remark after Thm 1.1: 1.9 → 1.894 with Wu's double sieve; after Thm 1.4: "the exponent 1.4 can be further improved." No parity sentence.
4. Unconditional for 1.9 (ineffective threshold). Conditional scale: weighted Elliott–Halberstam at level 0.999 gives 1.4. GRH is not the relevant hypothesis (§1.5 calls BV "a substitute for the Generalized Riemann Hypothesis").

**S3b · arXiv:2612.04863 — Wang, Zhu, Song, "The (1+1.745928) Bound … via a Quadratic Refinement of Chen's Weight" (3 Dec 2026).**
1. Theorem 1.1: b = 93241/125000; liminf D_{1,2}(N)/H_N > 1.98819; liminf D_b(N)/H_N > 1/400000. Same definition of b as S1.
2. Proposition 2.1: D_{1,2} ≥ L − KJ and D_b ≥ L − KJ − K·log(1/b), with L > 5.20025515 (signed sieve contribution), J < 0.473563690 (mass of Ω ≥ 3 corrections, "computed by an Eulerian-number convolution"), K = 6.78273257 ("A four-mark Buchstab expansion gives a prime-product upper coefficient"). New: "The weight adds C(v_2, 2), where v_2 counts prime factors with exponents log_N ℓ in [31/200, 25/128)." Distribution: Lichtman, Props 5.2 and 6.1 ("allow sieve levels beyond 1/2 in the relevant marked counts"), conditions (3.1) with Kim–Sarnak θ = 7/32, caps below 3/5; BV for below-half terms.
3. Stops where L − KJ = 1.98819 meets K·log(1/b). No parity sentence.
4. Unconditional. "The main theorem is formally verified in Lean 4 relative to well-established mathematical results" — Kuznetsov and Petersson formulas, Kim–Sarnak and Deligne bounds, Assing–Blomer–Li, Mehler–Sonine as stated dependencies.

**S3c · chain cited in S1, not opened.** Chan, aiXiv:2611.00586, α = 1.74816865, ineffective; Su and ChatGPT, research note 26 Nov 2026, α = 1.73808; Wenqi Zhu, Zenodo v2, α = 1.70845 with liminf D_{.70845}/H_N > .0000786 and twin 1−1.67293; L. Wei, Zenodo, twin 1−1.67440.

Sequence of exponents in 2026: 1.9 (Jun) → 1.74817 → 1.745928 → 1.73808 → 1.70845 → 1.699998 (Dec). Every step after 1.9 uses the same identity D_b = D_{1,2} − B_b and the same distribution input (Lichtman-type trilinear level with θ = 7/32).

---

## S4 · arXiv:2610.15559 — Pintz, Althöfer, "The Goldbach exceptional set: an exponent of 7/12 and conditional refinements" (11 Oct 2026)

1. E(X) = #{4 ≤ n ≤ X even, n ≠ p+q}. Theorem 1: under H_{θ0} (all nontrivial zeros of all primitive Dirichlet L-functions have ℜρ ≤ θ0, some fixed θ0 < 1), E(X) ≪ X^{7/12+ε}. Corollary 2: with the uniform zero-free half-plane ℜs > 7/8, E(X) ≪_ε X^{7/12+ε} outright. Theorem 3: under H_θ, 1/2 ≤ θ ≤ 2/3, E(X) ≪ X^{g(θ)+ε}, g(θ) = θ(5−4θ)/(2(2−θ)); g(2/3) = 7/12, g(5/8) = 25/44, g(1/2) = 1/2.
2. Theorem 1: circle method. Major arcs P ≤ X^{4/9−δ} by Pintz's explicit formula (2.2): R_M(n) = S(n)n + O(S(n)X e^{−c_δ H}) + O(X^{1−κ}); under H_{θ0} "the generalized-singularity sum in that formula then contains only the pole of ζ(s) at one." Minor arcs: Maynard–Pandey–Radziwiłł (2.5), Σ_{m≤Y}Λ(m)e(mα) ≪ Y^η(Y/B_Y^{1/2} + Y^{19/24}). Then Bessel + L^∞·L² (3.2): (E(X) − E(X/2))·X² ≪ ∫_m |S|⁴ ≤ sup_m|S|²·∫|S|². Exponents: "2·(4/5) − 1 = 3/5, 2·(19/24) − 1 = 7/12." Theorem 3: no minor arcs in the old sense; Lemma 4: F_X(a/q+β) = μ(q)/(φ(q)z) + O(X^{a(θ)+η}), a(θ) = θ − 1/4 + 3(1−θ)/(2(2−θ)), from the explicit formula for each character and the fixed-modulus density estimate N_q(σ,U) ≪ (qU)^{3(1−σ)/(2−σ)} (4.1); then ‖F_X − V_X‖_∞ and Bessel, g = 2a − 1.
3. Authors' limit statements: "Once the major-arc main term is positive, the displayed minor-arc estimate is the limiting input." "improving the numerical boundary 7/8 slightly does not itself improve the exponent 7/12." On Theorem 3: "This is a sufficient threshold for the method, not a claim that θ < 2/3 is necessary or optimal." §5: Guth–Maynard's 15(1−σ)/(3+5σ) beats Ingham's only for σ > 7/10, outside the range 1/2 ≤ σ ≤ 2/3 used.
4. Hypothesis is a zero-free half-plane, not full GRH. With GRH as a theorem: Theorem 3 at θ = 1/2 gives E(X) ≪ X^{1/2+ε}. Sharper form in Li–Liu arXiv:2610.26756 (abstract): for any fixed Θ < 11/12, E_+(N) ≪ N^{1/2}(log N)^{100} via "a fourth moment bound of the minor arcs for a smoothed prime exponential sum". ABC not used.
7. The MPR estimate (a Type II / bilinear input, not opened beyond its abstract). Exceptional characters appear only to be removed: "This excludes all the generalized exceptional zeros relevant to the formula, not only a possible real Siegel zero."

---

## S5 · arXiv:2610.15784 — Huixi Li, Zhixin Liu, "6 powers of 2 in the Linnik–Goldbach problem" (11 Oct 2026)

1. Theorem 1.1: every sufficiently large even N is a sum of two primes and at most 6 powers of 2; r''_6(N) ≥ N L⁶/1000 (L ≈ log₂ N). Theorem 1.2: under GRH, 5 powers; r''_5(N) ≥ N L⁵/1000. Previous: 7 and 6 (Johnston–Trudgian 2026). Announced: "In a forthcoming paper we will prove every sufficiently large even integer is the sum of two primes and at most 5 powers of 2."
2. Chain. Signed one-prime representation function (9): f(n) = r'_3(n) − aL·r'_2(n) − bL²·r'_1(n), g = max(f, 0), Q(z) = z² − az − b. Reflection n ↦ N−n and Cauchy, Lemma 2.1 (13): r''_6(N) ≥ 4(1−a−b)²NL⁶ − ∫₀¹|S(α)F(G(α))|²dα + o(NL⁶). Major arcs: Pintz–Ruzsa (Lemma 4.1) with O_ε(1) exceptional moduli r_ℓ; under GRH the arcs P = N^{1/2}L₀⁻⁸ of Lemma 4.4. Minor arcs: the upper-bound sieve for prime pairs (31), #{p₁−p₂ = h} ≤ (C₁+o(1))/2 · N·S(h)/(log N)², C₁ = 6.7814 (Johnston–Trudgian Prop. 2). Large values of G(α) = Σe(2^ν α): Proposition 5.2, exceptional sets E_λ(L) at λ = 5/6 (K=6) and 25/32 (K=5) with entropy bound I(λ). New ingredient: "combine signed representation functions with joint moment estimates that retain the complex argument of the sum over powers of 2. … Earlier estimates lose part of this cancellation by taking absolute values".
3. Where it stops: K=6 closes with 4·(121/256) − 2(121/256 + 15/32) = 1/128; K=5 under GRH with ½(81/16 − 85/32 − 12/5) = 1/320. Constants entering: C₀R₀ < 1.279, C₁ = 6.7814, log 2. No parity sentence.
4. GRH as a theorem ⇒ Theorem 1.2 holds outright: K = 5. ABC not used.
7. The phase of G(α) (a signed/complex quantity kept through the second moment); the sieve enters only as the upper bound C₁ for prime pairs.

Neighbours (abstracts): Johnston–Trudgian 2605.17825 (GRH ⇒ 6); Luo–Song et al. 2611.38910 (all even N ≥ 4 with 18 powers, under GRH and a stated second-moment bound); Hao Yu 2612.07562 (GRH as theorem; Linnik with almost equal primes |p_i − N| ≤ N^θ, K(1) ≤ 10, K(0.8) ≤ 17, K(0.6) ≤ 62).

---

## S6 · arXiv:2607.27282v2 — Bhowmik, Grimmelt, "The exceptional set of the Goldbach problem" (29 Jul, v2 13 Aug 2026)

1. Survey (Hardy–Littlewood Thm 3.1; Montgomery–Vaughan Thm 5.1; Pintz Prop. 6.4, S_0 < 1 − ε for ϑ < 0.28 hence |E(X)| < X^{0.72}) plus two new results. Proposition 7.5: for R = X^ϑ, 0 < ϑ < 4/9, Σ_{N≤X}|r_φ(N) − N·S(N) − M(N;R) − Z(N;R)|² ≪ X^{3−ϑ} + X^{13/5}(log X)⁵, where Z(N;R) (7.16) is an explicit sum over all pairs of zeros. Theorem 8.2: fix A > 5/2, δ ∈ (0,1), X = r̃^A; if δ·S(N)N ≤ r_2(N) ≤ (2−δ)·S(N)N for all but X^{3/5} even N ∈ [X/2, X] with r̃ | N, then no L(s, χ̃) mod r̃ has a real zero β > 1 − c/log X.
2. §7: "replacing the sharp characteristic function of the major arcs by a smooth weight allows one to apply the explicit formula to each twisted prime sum directly, yielding a formula in which all zeros enter explicitly." §8: Pintz's exceptional-zero formula (8.3), r_2(N) = S(N)N + S(χ̃,χ̃,N)·B(β̃,β̃)·N^{2β̃−1} + …, with S(χ̃,χ̃,N) = χ̃(−1)S(N) when r̃ | N, and Deuring–Heilbronn.
3. "The exponent 3/5, and with it the restriction ϑ ≥ 2/5, is forced by Vinogradov's minor-arc bound (Proposition 4.1)." (With MPR this 3/5 becomes 7/12, as in S4.)
4. Unconditional. With GRH as a theorem Theorem 8.2 has empty hypothesis-space (no Siegel zeros), and Z(N;R) runs over zeros on the half-line only.
7. An exceptional character as a secondary main term of sign χ̃(−1): the count r_2(N) for r̃ | N is forced towards 0 or 2·S(N)N. This is the one place in the seven sources where a sign changes a Goldbach count.

---

## S7 · arXiv:2611.18825 — Gou, Victor Y. Wang, Max Wenqiang Xu, "Landau's problems through ratios of L-functions" (13 Nov 2026)

**6. Function-field statement.** Theorem 1.5: "Fix an odd prime power q > 10^200. Uniformly over monic N of degree d ≥ 3, we have Σ_{F∈M_{d−1}} Λ(F)Λ(N − F) = q^{d−1}S_q(N) + O_q(q^{23d/24})." S_q(D) = ∏_{P|D}(1−|P|⁻¹)⁻¹·∏_{P∤D}(1 − 1/(|P|−1)²) (1.7). Theorem 1.6: prime pairs, Σ_{F∈M_n}Λ(F)Λ(F+h) = qⁿS_q(h) + O_q(q^{23n/24}).
- Restriction on q: odd, fixed, q > 10^200; prime fields included. "our leading-order asymptotics are only new for q = p, p²" (Sawin–Shusterman covers the rest).
- Degrees: constrained. F runs over monic polynomials of degree exactly d−1 and N−F is then monic of degree d. Λ counts prime powers; their contribution is of lower order.
- Proof (§7): Λ(G) = −Σ_{C|G}μ(C)·deg C. Short divisors j ≤ K = ⌊5n/6⌋ (7.2): "Sawin's estimate [Saw24, Proposition 8.16 at level θ = 5/6]", error q^{(n−j)(1−δ_q)}, δ_q = ½ − log_q(352e). Long divisors (§7.3): divisor switching on Λ(F), F = QZ, BC = D + σQZ, parameterised (7.6) as C = u + QV, Z = σ(Bu−D)/Q + σBV, V = V_0 + w with w ranging over all polynomials of degree < L, L ≥ n/3 − O(1). Needed: cancellation in Σ_w μ(C)μ(Z). Proposition 7.3 (7.19): |Σ_{w∈F_q[T]_{<L}} ∏_i μ(f_i(w))| ≤ 10^{L+2r+e+1}·q^{3L/4+3}.
- The step with no analogue over the integers: Proposition 7.2. On the open set U ⊂ A^L where the f_i are squarefree and prime to D, μ(f_1)μ(f_2) is the trace of Frobenius on "the (nontrivial) rank-one local system over Q̄_2 given by the square root of ∏_i Disc(f_i)". The Möbius function is a quadratic character of a discriminant; the sum is a point count on a variety; the Lefschetz trace formula converts it to cohomology, and H^j(U, L) = 0 for j < κ(L) = ⌊L/2⌋ − 5. The vanishing is obtained by "a discriminant cohomology argument": degenerate the discriminant complement to the complement of the resultant R = ∏Res(f_i, f_i' + a_i v) (7.13), where "certain derivatives are decoupled from certain polynomials"; fibrewise H_c^*(G_m, χ_2) = 0; transfer back by the Das–Howe homological inclusion–exclusion (Prop. 7.1); Betti numbers by Wan–Zhang's complete-intersection bound. Objects with no integer counterpart: the derivative f ↦ f', Disc(f) as a polynomial in the coefficients with μ(f) = ±χ_2(Disc f), Frobenius acting on étale cohomology of the w-space. It is not a monodromy computation and not a Weil bound for a single sum.
- Authors on the fixed-q difficulty: "The main subtlety in (II) is that our q is fixed, whereas the paper [ACD+26] takes q → ∞."

**1–4 over Z.** Theorem 1.1: "Assume GRH for Dirichlet L-functions, and RC_D(ω_D). For every ε > 0 and every even N, we have Σ_{m+n=N}Λ(m)Λ(n) = N·S(N) + O_ε(N^{1−ω_D+ε})." RC_D (Hypothesis 1.1): the 2/2 ratios conjecture for primitive characters mod q with error q^{1−ω_D+ε}(1+T)^B "uniformly for all conductors q > 1, including composite conductors"; "Any fixed ω_D > 0 suffices for Theorem 1.1." Mechanism (§1.4): differentiate ratios in the numerator shifts to get Λ; "summing over primitive conductors gives the exact projection" (1.9) onto h with N | h; "For the Goldbach problem, character orthogonality introduces χ(−1)" and the functional equation gives a second average — "the parity twist"; the entire test w(v) = e^{20(1−v)}·(sin π(v−1)/(π(v−1)))² selects m+n = N exactly. With GRH as a theorem, binary Goldbach for all large even N (with asymptotic and power saving) follows from RC_D(ω_D) alone. Appendix B, Theorem B.2: a reciprocal-ratios hypothesis (B.1) gives Σμ(n)μ(n+h) ≪ X^{1−Δ_C+ε}.

**7.** This paper is entirely outside sieve information: over F_q[T] the input is a two-point Möbius correlation on affine families (sign of a multiplicative function, both variables C and Z free) plus level of distribution 5/6; over Z it is the family average of L-ratios, where the sign χ(−1) separates even from odd characters.

---

## Cross-cut for question 7

| source | non-sieve information used |
|---|---|
| S1, S3b | trilinear moduli + Kloosterman/spectral (exceptional Maass forms, θ = 7/32); Chen switching |
| S2 | Chen switching; pointwise GRH |
| S3a | well-factorable level 4/7 and θ(ν) table; switching with Pan–Ding |
| S4 | MPR prime exponential sum 19/24; zero-free half-plane removes all exceptional characters |
| S5 | complex phase of Σe(2^ν α) kept in a joint second moment |
| S6 | exceptional character as a signed secondary main term χ̃(−1)S(N)N^{2β̃−1} |
| S7 | two-point Möbius on affine families via cohomology; ratios with parity twist χ(−1) |

None of the seven uses the two-point Chowla theorem over Z, additive energy, or ABC.

---

# Reasoning (mine, not the papers')

## (a) Frontier of statements adjacent to binary Goldbach, December 2026

| family | best statement | source |
|---|---|---|
| Chen-type, all N | every even N ≥ 4 is p + P_2 with squarefree P_2; ≥ N/(4·10^11 log² N) such p | S2 Thm 3.1–3.2 |
| Chen-type fractional, large N | N = p + rq, r ≤ q^{0.699998}, for N ≥ E_7(14000) | S1 Thm 3.12 |
| Chen-type fractional, all N | r ≤ q^{0.9996} for every even N ≥ 4 | S1 Thm 4.1 |
| fractional under WEH(0.999) | r ≤ q^{0.4} | S3a Thm 1.3 |
| twin fractional | p + 2 = rq, r ≤ q^{0.67440} | Wei, via S1 Cor 5.2 |
| exceptional set | E(X) ≪ X^{7/12+ε}; with GRH X^{1/2+ε}, N^{1/2}(log N)^{100} | S4 Cor 2, Thm 3; 2610.26756 abs. |
| Siegel zero ↔ Goldbach counts | sparse HL on multiples of r̃ excludes the zero | S6 Thm 8.2 |
| Linnik | K = 6; K = 5 with GRH | S5 |
| Linnik, all N ≥ 4 | K = 18 under GRH plus a stated second-moment bound | 2611.38910 abs. |
| function field | asymptotic with power saving for fixed odd q > 10^200, degrees (d−1, d) | S7 Thm 1.5 |
| integers via L-ratios | full asymptotic from GRH + RC_D(ω_D) | S7 Thm 1.1 |
| short intervals | a Goldbach number in (x, x + 123 log² x] under RH | 2512.23534 abs. |
| almost all N | Goldbach primes P ∩ (N − P) have level of distribution 1/6 for almost all N | 2606.29559 abs. |
| ternary, one small prime | N = p₁+p₂+p₃ with p₃ < U; U = N^{4/49+o(1)}, U = log^{4+ε} N under GRH | 2605.19566 abs. |

## (b) The single quantity that would have to move, and by how much

1. **Fractional Chen. Quantity: the switched upper constant K (now 6.63–6.78; truth 2).** All 2026 results have the form D_b ≥ L − K·log(1/b), so b ≥ exp(−L/K). [推过] Parity floor of this architecture: L is a lower bound for D_{1,2} and must hold in the world where even-Ω remainders are deleted and primes doubled, so L ≤ 4; K is an upper bound for a count of semiprimes and must hold in the world where odd-Ω is deleted and semiprimes doubled, so K ≥ 4. Hence b ≥ e^{−1} and **α ≥ 1 + 1/e = 1.3679** for any proof by subtraction, whatever the level of distribution. Li–Liu's 1.4 under WEH(0.999) sits at this floor. Present values L = 2.366, K = 6.634 are at 59% and 166% of the parity limits. [推过] The statement (1+α) for α > 1 is itself parity-blind: in the world with no prime remainders D_b = 4(ℓ − log(1/b)) > 0. The fractional scale never meets the parity barrier before α = 1 exactly; the barrier it meets at 1.368 belongs to the decomposition D_{1,2} − B_b, not to the statement. A direct weight for D_b (not through D_{1,2}) is not excluded by parity for any b > 0. [灵感] The limit b → 0 with κ(b) → 0 is the route on which the statement stays parity-blind at every finite stage and becomes Goldbach only in the limit; what must then diverge is uniformity in N of the threshold (now E_7(14000) at b = 0.7).
2. **Exceptional set. Quantity: exponent 1/2 → 0, and then X^ε → 0 exceptions.** [推过] The Bessel/L^∞·L² scheme gives E ≪ sup_m|S|²/X, and sup|S| ≥ (∫|S|²)^{1/2} ≈ (X log X)^{1/2}; the method's floor is E ≪ log X even with square-root cancellation everywhere. Pointwise-in-N control is a different kind of statement; no improvement of the exponent delivers it.
3. **Linnik. Quantity: K = 5 → 0.** [推过] Each power of two contributes a factor λ² < 1 to ∫_m|S|²|G|^{2K} outside E_λ; at K = 0 the minor-arc second moment ∫_m|S|² is of the size of the main term squared over N with no factor to spend. The sieve constant C₁ = 6.7814 (truth 2, parity limit 4) sets how many factors are needed: (C₁ − 2)·C₀R₀ in (35) is the excess to be absorbed.
4. **Function field → Z. Quantities: level 5/6 for primes in squarefree progressions and power-saving two-point Möbius on affine families of length N^{1/3} with coefficients up to N^{1/2}.** [推过] With level 1/2 (GRH) the long-divisor range starts at j > n/2 and the free length L = j − k − 1 can be 0; the argument needs level strictly above 1/2 to have a free variable at all, and 5/6 to have L ≥ n/3. Over Z the available two-point Chowla saves a power of log for fixed forms (2612.15815: O(xL^{−1+η})), against the required q^{−L/4}, i.e. a power of N, uniformly in the coefficients.
5. **L-ratios. Quantity: ω_D from 0 to any positive number** in RC_D for all primitive conductors q | N. With GRH a theorem this is the only remaining input in S7 Thm 1.1. [灵感] It is the one item in the table where the missing quantity is a family average and not a statement about a single N; the projection (1.9) turns the average over conductors dividing N into the single coefficient h = N.
6. **Short intervals. Quantity: gap 123 log² x → 2.** 7. **Ternary with a small prime. Quantity: U = log^{4+ε} N → 3.** [推过] Both are the exceptional-set problem localised: they need E to vanish in windows, same floor as item 2.

## (c) Which methods can consume two-point Chowla, GRH, ABC as theorems

- **GRH (Dirichlet).** Already consumed: S2 (1+2 for all N), S1 (explicit N_0 and 1+1.9996 for all N), S5 (K = 5), S4 (X^{1/2+ε}), 2605.19566 (U = log^{4+ε} N), 2512.23534 (123 log² x), 2612.07562. Yield still open with GRH alone: [推过] none on the fractional exponent — GRH gives level 1/2 for each modulus and the exponent is driven by level beyond 1/2 on the fixed residue N (S3a §8.2.2); [推过] S7 Thm 1.1 becomes "RC_D ⇒ Goldbach asymptotic"; [推过] S6 Thm 8.2 becomes vacuous and Pintz's major-arc formula has the pole term only on arcs up to X^{4/9}.
- **Two-point Chowla.** [推过] Direct slot: the twin-side fractional problem (1 − a) with fixed shift. The shifted-prime form in 2612.15815, Σ_{p≤x}(log p)f(p+ν) versus the sifted Cramér model with error O(xL^{−1/2+η}) uniformly in multiplicative |f| ≤ 1, is information on the sign λ(p+2). The sifted remainders p+2 rough at x^κ have mass ≍ x/(κL); the error xL^{−1/2+η} exceeds it by L^{1/2}, and the same abstract states the supremum over f is at least x(log L)/L. So the uniform-in-f theorem stops a factor log L short of separating Ω parity on rough shifted primes. Fed with f restricted to λ on a fixed sieve weight (not a supremum), a saving L^{−1−η} would cut K from the parity limit 4 towards 2 in S1's architecture and break the 1 + 1/e floor on the twin side. [推过] Goldbach side: the forms are n and N − n with N ≍ x, outside "fixed integer affine forms"; the needed extension is uniformity in the constant term up to x. [推过] S7's integer transcription needs Chowla in the two-parameter family (C, Z) = (u + QV, σ(Bu−D)/Q + σBV) with power saving — the theorem covers the shape, not the uniformity or the saving. [灵感] The exceptional-character mechanism of S6 is a model of what a sign input does to r_2(N): it moves the count by a factor (1 ± 1). A Chowla-type input on λ(N − p) restricted to rough N − p would act on D_{1,2} the same way, splitting it into its Ω = 1 and Ω = 2 parts.
- **ABC.** [推过] No slot in any of the seven methods. Nearest: S7 §7.5 works on the locus where f_i(w) are squarefree, and over Z ABC controls counts of squarefree values; the input needed there is sign cancellation of μ on that locus, not its size. S2 and S1 pay for prime squares dividing N − p elementarily (Lemma 2.5, square-divisor error), where ABC adds nothing.
