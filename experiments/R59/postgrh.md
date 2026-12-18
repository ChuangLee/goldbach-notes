# R59 · goldbach-post-grh-research and arXiv:2612.07562

2026-12-18. [A]. Reading only; nothing from the repository was built or run. Sources in `postgrh.jsonl`.

Locators. `REPO` = github.com/catalystberry842-alt/goldbach-post-grh-research, branch `main`, pushed 2026-11-28; `L…` = line of the raw file. `tex` = `paper/goldbach_post_grh_barriers.tex`, `pmd` = `paper/goldbach_post_grh_barriers.md`, `TA` = `reports/track_a_spectral_audit.md`, `TB` = `reports/track_b_analytic_grh_frontier.md`, `C1/C2/C3` = `reports/round2_cand{1_even_odd_deficit,2_vaughan_operator,3_l2_positivity}.md`, `R3` = `reports/round3_gl2_kuznetsov_moonshot.md`, `R4` = `reports/round4_nonclassical_attacks.md`. `LL` = `refs/li-liu-conditional-goldbach.txt`. `YU` = arXiv:2612.07562v1, lines of `pdftotext -layout` output. Quotes are verbatim. Everything under "Reasoning" is mine.

Read in full: README, `pmd`, `tex` L71–160, L205–320, L355–413, L643–771, L828–836; `TA` L96–109, L165–174, L243–322; Lean `Audit.lean`, `ConditionalBridge.lean` L137–420, `BoundedVerification.lean` L649–905. Read by grep and summary tables only: `C1`, `C2`, `C3`, `R3`, `R4`, `TB`, round 5–7 reports. Not opened: `compute/*` (scripts and JSON), figures, PDF.

Counts differ between files of the same repository: GitHub description and `pmd` L10, L99 say 157 theorems / 11 files / 7,894 lines; README L3, L67 and `tex` L94 say 200 theorems / 13 modules / 9,435 lines. `Audit.lean` has 201 lines matching `#print axioms` (one of them inside the header comment).

## 1. Main results claimed; anything unconditional beyond GRH?

No proof of binary Goldbach is claimed. README L3: "The Binary (Strong) Goldbach Conjecture remains **open**". `tex` L90: "Despite this landmark advance, the Binary Goldbach Conjecture remains open."

Theorem-level statements that are about binary Goldbach (numbering of `tex`):

| # | statement | hypotheses | locator |
|---|---|---|---|
| Thm `DK-sharp` | `‖D_N‖_op, ‖K_N‖_op ≪ α_N^{-1} = log N`, `‖D_N‖_HS, ‖K_N‖_HS ≪ (log N)^{3/2}` | none, `N > e^{10}` | tex L209–216 |
| Thm `T-enclosure` | `λ_min(T_N) ≥ −C_1 log N`; Lemma 6.4 sharpened to `O(σ^{-2})`; `−C_1 log N ≤ T_N ≤ 19.42(log N)² + O((log N)^{3/2})` | GRH(N) | tex L234–248 |
| Thm `vaughan-3x3` | Barban–Vehov Vaughan split of `P_N` into 9 blocks; 8 are `≤ O((log N)^{3/2})`, `T_N^{AA} ≡ 0`; the `(log N)²` bound sits in `P_N^{CC}` | AA, BB, AB unconditional; AC, BC under GRH(N) | tex L266–285 |
| Thm `hyp-S-strength` | `⟨T_N v_{φ1}, v_{φ2}⟩` = Hardy–Littlewood error for `m − n = N`; Hypothesis S ⇒ weighted Goldbach, prime differences `kN`, sums `kN`, short-interval Goldbach, pointwise ratios cancellation | GRH(N) | tex L309–315 |
| Refutation `nov22` | the 22 Nov 2026 "GRH-only compressed quadratic form" note compares `N c_φ S(N)` with a normalised bound `≪ (log N)²` | — | tex L323, TA L21 |
| Refutation `hypR` | `‖T_N‖_op ≤ δ_N` violated at 8 moduli | numerical | tex L357–359 |
| Thm `even-odd-master` (Law 1) | `2G(N) = M_0(N) − Δ_±(N)` on the full interval; conductor-log parity identity; Archimedean Hilbert kernel; Gauss-sum equivalence for `N = 2p` | none | tex L429, pmd L51–56 |
| Thms `palin-l2`, `mt-and-vaughan` (Law 3) | `M_A − E_A = R_w − 2‖f_+ − A_+‖²`; 2D Maynard–Tao weights give `ρ_MT ∼ 4/(ϑM_2) − 1`, `M_2 = 1.3859… < 2` | none (ϑ a parameter) | tex L487, L512, L124–129 |
| Thm `circle-wall`, `rigidity-mrt` | `∫_{m(Q)}|S|²K_H ∼ N log(N/max(Q,H))`; `L_{1/3}/N_{1/3} → (log2 − 1)/(1 + log2)`; neutralised parity twist | none | tex L595, L624 |
| Thm `gl2-wall` | exponent budget for balanced dispersion (see §4) | each line states its own | tex L652–668 |
| Thm `nonclassical` | reciprocity self-duality; primes vs balanced semiprimes share `L^4…L^8`, `U^3`; natural boundary of `Z(s,w)` on `Re(s+w) = 1` | (3) uses RH | tex L714–726 |
| Thm `rounds56` | Harman threshold `α*(1/2) = 0.439070`; `(1+1.24)` under EH(0.999), `(1+1.23)` under WEH(0.999); Laws 4, 5 | EH / WEH for the (1+a) lines | tex L738–752 |
| Thm `round7` | Schatten hierarchy; `D_0 + D_row + D_col ≪ N^{2−α}(log N)²` by Brun–Titchmarsh; Goldbach ⇐ `T_{C_4}(N) = o(N²/(log N)^{4A})`; dispersion to `D ≤ N^{(2/3)(1−α)−ε}` | none | tex L755–770 |

Classical consequences of GRH that the repository lists as now unconditional (not its own): Goldston `E(X) ≪ X^{1/2}(log X)³` and Goldbach numbers in `[N, N + C(log N)²]` (tex L83–87).

Unconditional beyond GRH, about Goldbach itself: only the finite verification (even `n ≤ 10^5` in the Lean kernel, `≤ 10^6` with `native_decide`) and identities/inequalities that do not decide Goldbach. The open list is explicit, tex L157: "Binary Goldbach; Hypothesis S (‖T_N‖_op = o(S(N)), strictly stronger than Binary Goldbach …); constant-rescaled Hypothesis R(C); cancellation of the strict C_4 determinant-hypersurface sum".

## 2. Hypothesis R

Source: Li–Liu, not the repository. LL L193–194: "Hypothesis R. For every sufficiently large even N satisfying GRH(N), every zero of X_N(q) has real part 1/2." With `δ_N = (S(N)/N)^{1/2}(log N)^{3/2}` (LL L143, (1.5)) and `X_N(q) = det(Id − 4δ_N^{-2} q(1−q) T_N²)` (LL L495), Li–Liu's Theorem 6.1 gives "R(N) ⟺ ‖T_N‖ ≤ δ_N" (LL L610, L1770). Li–Liu call it an "ultimate conjecture" beyond what they need (LL L190–192) and note for the rescaled strip `α = c/log N`: "Since δ_N is fixed, R(N, c) fails for sufficiently small c." (LL L2922).

Repository's restatement, TA L89–90: "Hypothesis R (all zeros on Re q = 1/2, Eq. 2.30): Hypothesis R(N) ⟺ ‖T_N‖ ≤ δ_N = √(S(N)/N)(log N)^{3/2}."

What is refuted: the literal inequality with constant 1, for the main-text operator (`c = 1`, `β = 1/8`), at eight finite moduli, by numerical diagonalisation of a discretised `T_N`. Not Hypothesis S, not R with a constant, not a proof strategy. TA L21: "**(2) Literal constant-1 formulation of Hypothesis R** (‖T_N‖ ≤ δ_N for all sufficiently large even N): **EMPIRICALLY REFUTED** across every tested modulus of the form N = 2^k (k = 13, 14, 15, 16, 17) and N = 2p (2·11027, 2·20011, 2·30011), where ‖T_N‖/δ_N ∈ [1.046, 1.516] > 1". TA L282 on the asymptotic reading: "literal Hypothesis R (constant 1 in ‖T_N‖ ≤ δ_N) is almost certainly asymptotically false for N = 2^k and N = 2p, even though constant-rescaled Hypothesis R(C) … and Hypothesis S … are strongly supported by the data".

Construction (TA L245): "Using the exact main-text operator T_N = T_{N,1} (α_N = 1/log N, β = 1/8) validated to 6 digits against Appendix B.4, we computed the full spectrum across 16 distinct even moduli". Grid: "T = 32, h = 1/16, 2050 nodes" (TA L270). Data (TA L258–265): `‖T_N‖/δ_N` = 1.0458 (2^13), 1.2187 (2^14), 1.3025 (2^15), 1.5158 (2^16), 1.1519 (2^17), 1.1866 (2·11027), 1.3760 (2·20011), 1.2056 (2·30011); the seven primorial / highly composite moduli and 3·2^13 give 0.76–0.99. Zeros (TA L271): "λ = +0.277189 (|λ|/δ_N = 1.3025) ⟹ real zeros at q ∈ {0.179619, 0.820381}" at `N = 2^15`.

Mechanism (TA L279–281): "S(N)φ(N)/N = ∏_{p>2, p∤N}(1 − (p−1)^{-2})"; primorials have `C_δ = δ_N√φ(N)/(log N)^{3/2} ≈ 0.99`, while "For N = 2^k and N = 2p … C_δ(N) = √C_2 = 0.8125 is at its absolute minimum, while tr(P_N)/(log N)² ≈ 0.85–0.86 is larger". Li–Liu's own test was at the primorial 30030 (ratio 0.826864, reproduced, TA L253).

Scaling that survives (tex L403): "the scaling ‖T_N‖_op ≍ δ_N and ‖T_N‖_HS ≍ (log N)²/√φ(N) is strongly confirmed, supporting constant-rescaled Hypothesis R(C) and Hypothesis S." No decay or growth trend in the ratio from 2^13 to 2^17 (TA L282: "shows **no decay** in C_op or C_hs").

## 3. The analytic improvements to Li–Liu

Baseline (Li–Liu Prop. 6.5, Thm 6.2): `‖P_N‖_HS, ‖D_N‖_HS, ‖K_N‖_HS ≪ (log N)²`, hence `‖T_N‖_op ≪ (log N)²` (tex L207: "with an implicit constant exceeding 1000").

Improved:

- `‖D_N‖_op, ‖K_N‖_op`: `(log N)² → log N`; HS norms `(log N)² → (log N)^{3/2}`; unconditional (tex L209–216). Proof: Sobolev on unit intervals of `log n` plus Chebyshev for `D_N`; Schur test on `Φ_N(2α_N + iu)` for `K_N` (tex L219–231).
- Negative spectrum: `λ_min(T_N) ≥ −‖D_N + K_N‖_op ≥ −C_1 log N` from `P_N ≥ 0`, under GRH(N) (tex L237–240).
- Positive spectrum: exponent unchanged, constant only. `T_N ≤ 19.42(log N)² + O((log N)^{3/2})` (tex L242–246); weight/denominator optimisation gains another factor 7.21 "with no exponent reduction below (log N)²" (tex L283).
- Location of the `(log N)²`: `P_N^{CC}` (Type II × Type II) alone (tex L278).

Direction. The log-saving is on the side that Goldbach does not need. tex L251: "this bounds G(N) only from above; our Lean module ObstructionsAndSymmetries.lean formally proves via an explicit countermodel that P ≥ 0 and |S| ≤ B yield no upper bound on T = P − S." Existence of a representation needs `⟨T_N v_N, v_N⟩ < c_φ S(N)`, an upper bound on the positive side.

Gap to what Goldbach needs (`o(S(N))`, with `S(N) ≪ log log N`):

- operator-norm route, positive side: factor `(log N)²/S(N)` (TA L317: "save a factor ≫ (log N)²/S(N) over Theorem 6.2 (or ≫ log N/S(N) over separate component operator norms)");
- negative side after the improvement: `log N/S(N)`;
- single quadratic form on `v_N`: `log N/S(N)` (TA L318: "saving log N/S(N) in the second moment of prime sums twisted by odd Dirichlet characters modulo N (precisely at the length X = N where character orthogonality ceases to isolate the diagonal!)").

A power of log in every reading; no power of N. The true size is far below all of these: `‖T_N‖_op ≍ δ_N ≈ N^{-1/2}(log N)^{3/2}` numerically (TA L107).

## 4. The GL(2) / dispersion / reciprocity audits

Object. tex L645: "Both Bottleneck 1 (L_{1/3} < 0) and Bottleneck 2 (… the sole O((log N)²) block P_N^{CC}) converge on the exact same arithmetic object: balanced shifted bilinear convolutions at M ∼ K ∼ N^{1/2}", `B(M,K;N) = Σ α_m β_k Λ(N − mk)`.

| audit | tried | conclusion | stated reason |
|---|---|---|---|
| Voronoi contrast | δ-method / Voronoi as for `Σ d(n)d(N−n)` | not applicable | R3 L28: "neither α∗β nor Λ is a GL(2) automorphic Fourier coefficient"; measured compression 0.00232 for `d(n)W` vs 0.82105 for balanced Type II at `N = 10^5, q = 109` ("354×") |
| Dispersion, Poisson only | `B_{II,I}(M,K,D;N)`, Cauchy–Schwarz in m, Poisson mod `d_1d_2` | needs `δ < 1/4` | tex L663: "Trivial Poisson requires δ < μ/2 = 1/4 (losing N^{1/4} in |B|)" |
| Weil | pointwise Weil on the Kloosterman sum | needs `δ < 1/3` | tex L663: "pointwise Weil requires δ < 2μ/3 = 1/3 (losing N^{1/8} in |B|)" |
| Kuznetsov + Kim–Sarnak | `Γ_0(r)`, `r = k_1k_2 ∼ K²`, spectral large sieve | needs `μ > 142/185` | tex L664: "loses by N^{53/128} in |Err| (N^{53/256} ≈ N^{0.2070} in |B|)" |
| Kuznetsov + Ramanujan–Petersson + Selberg + GL(2) GRH | same, all conjectures assumed | still fails at `μ = 1/2` | tex L665: "summing with absolute values over the ≍ r = K² cusp forms leaves |Σ| ≪ √r H^{1/2}N^ε … still requiring μ > 2/3 and losing by an irreducible N^{1/4} in |Err| (N^{1/8} in |B|)"; "H ≤ N^{1/2} ≈ √r is already below the square-root conductor of L(s, u_j), so the GL(2) functional equation only lengthens the dual sum" |
| δ-method on `B_{II,II}` | DFI at `Q = N^{1/2}` | loses `N^{1/2}` | tex L666: "the absence of Voronoi summation on both non-automorphic factors inflates |S_II(a/q)| from N^{1/2} to N^{3/4} on each side" |
| Spectral reciprocity | two-step Bézout / Blomer–Khan | maps the bound to itself | tex L717–723: "exact self-duality of the GL(2)-GRH spectral-count bound for **all** (M, K, D)", `|Err_dual| ≡ M^{1/2}K³ = N^{7/4}`; "leaving δ ∈ [1/3, 1/2] impenetrable" |
| Additive combinatorics | `L^4, L^6, L^8`, `U^3`, decoupling | cannot separate primes from balanced `N^{1/3}`-rough semiprimes | tex L724: "identical non-degenerate Gowers U^3 norms at N=50k (1.5821 vs. 1.5821 …)"; "Their difference f_P − f_{B_2} behaves as pure zero-major-arc Gaussian white noise" |
| Lift of the GRH proof / continuation | `D_N(s)`, `Z(s,w) = Σ Λ(n)Λ(m)(n+m)^{-s}n^{-w}` | natural boundary | tex L725: "Re(s+w) = 1 is now unconditionally a natural boundary of Z(s,w) and G(s) … This natural boundary unconditionally destroys meromorphic continuation, theta-lift modularity, and global Bost slope inequalities." |
| Coupled Kloosterman (round 7) | Type I × Type I dispersion inside `R(m_1,m_2)` | reaches `D ≤ N^{(2/3)(1−α)−ε}` | tex L769: "before hitting inverse-residue additive energy … and the non-smooth balanced Type II×Type II core at D_1 ≍ D_2 ≍ N^{1/2}" |

Numerical observation attached to the dispersion audit: the true sums are small where the bounds are not. tex L677: "actual empirical RMS |Σ| = 1.35 beats ideal √H = 10.05, yet Kuznetsov + Ramanujan + Selberg + GL(2) Grand RH gives K√H = 3,178.0". The loss is "missing **family-level cancellation** across r ∼ K² Maass forms on Γ_0(k_1k_2)" (R3 L30).

Named barrier. The phrases "post-GRH barrier(s)" (title) and "post-Alpöge parity barrier" (tex L736) are used without a formal definition. The operative named object is the "Selberg parity barrier" / "Selberg parity lock", used in this form (R3 L370): "Because pure balanced semiprimes … double by exactly 2.000× under Selberg's parity twist Λ(N−mk) ↦ Λ(N−mk)(1 + λ(mk)), any method evaluating B(N^{1/2}, N^{1/2}; N) to within a factor of 2 **must** break the Selberg parity barrier for shifted primes N − p." The other named walls are quantitative: the "log N/S(N) gap" of `L²` (TA L319), the "N^{7/4} spectral-count wall" (tex L721), the "354× missing Voronoi wall". R4 L375 states the synthesis: "neither automorphic reciprocity (single-level GL(2)), nor Voronoi-free additive combinatorics (L^p / U^2 / U^3 / decoupling), nor global Dirichlet/theta-lift continuation … can penetrate the Selberg parity barrier on balanced semiprimes q_1q_2 + p = N (q_1, q_2 ∼ N^{1/2})."

## 5. The three candidate laws

Each is an exact reformulation plus a Lean bridge "if the inequality holds for all even `N ≥ 100001` then StrongGoldbach". Names from `reports/round2_lean_candidate_laws.md` L14–16.

1. Even–odd spectral parity deficit (`C1`, `EvenOddDeficit.lean`). With `M_even, M_odd` the sums of `|P_χ(f)|²` over even / odd characters mod N: `φ(N)·G(f) = M_even(f) − M_odd(f) = |P_{χ0}(f)|² − Δ_±(f,N)`, `Δ_± = M_odd − M_even^{≠χ0}` (lean report L27–36). Law: `Δ_±(N) < M_0(N)`. Sign: `Δ_±/M_0 ∼ 1 − ρ_*(N)/κ(φ)`, `κ(φ) = I_1(φ)²/J(φ)`; for mean-zero symmetric φ Goldbach becomes `P_+^* > P_-` (pmd L52). Verdict, C1 L23: "under Alpöge's GRH alone, Candidate Law 1 cannot close Binary Goldbach: via the exact finite Gauss-sum isomorphism, Δ_±(2p) < M_0(2p) is unitarily equivalent to beating the classical minor-arc L² barrier by a factor of log N/S(N)".
2. Vaughan operator split (`C2`, `VaughanOperatorSplit.lean`). Split `f = f_short + f_long` at `X ≤ N/2`: `2M_odd(f_short) = φ(N)D(f_short)` exactly ("short–short annihilation", README L25, L78), so only long–long and cross terms carry the Goldbach count; 3×3 Vaughan refinement. Verdict, C2 L14: "Candidate Law 2 does NOT break the O((log N)²) GRH wall on λ_max(T_N)".
3. `L²`-approximation positivity (`C3`, `L2PositivityLaw.lean`). For a proxy A of the prime indicator and a weight with `w(n)w(N−n) ≥ 0`: `M_A(N) − E_A(N) = R_w(N) − 2‖f_+ − A_+‖_2²` (pmd L65); Goldbach ⇐ `M_A > E_A`. All 1D proxies have `ρ(A;N) ≍ log N/S(N)`; 2D Maynard–Tao weights give `ρ_MT ∼ 4/(ϑM_2) − 1`, which is `< 1` iff `ϑM_2 > 2`, and `M_2 = 1.3859`; "even under full Elliott–Halberstam (ϑ = 1), ρ_MT → 1.8861 > 1" (pmd L68).

Later additions (README L54–61): Law 4 divisor defect `4 − d(n) > 0 ⟺ n ∈ {p, p²}` with floor `E_{W_P}[d] = 4` at full EH; Law 5 `μ(n) = μ²(n) Σ_{b=1}^{n} (b(b+1)/n)` for odd n; Law 6 `B(α,β;M_N)^4 ≤ ‖α‖⁴‖β‖⁴ tr((M_NᵀM_N)²)`; Law 7 the dyadic Schatten hierarchy and the `C_4` decomposition.

## 6. What the Lean library proves

No Mathlib, no analysis. Every analytic statement enters as a hypothesis of a bridge theorem over an abstract `OrderedCommRing R` or `StarDomain R`; none is formalised.

- Finite verification. `goldbach_up_to_kernel : ∀ n, 4 ≤ n → n ≤ B_kernel → n % 2 = 0 → IsGoldbach n` with `B_kernel = 100000`, by `rfl` on `verifyGoldbach100k` (`BoundedVerification.lean` L35, L644, L649–650). `goldbach_up_to_native`: the same to `B_native = 1000000` via `native_decide` (L691, L880–887).
- Definitions: `IsPrime`, `IsGoldbach`, `StrongGoldbach`, `WeakGoldbach`, `isPrimeBool_iff` (`Defs.lean` L10–22, L191).
- Reductions: `strong_implies_weak`, mod-6 classification, `strongGoldbach_of_threshold_and_weighted_pos` (`Audit.lean` L16–29).
- Characters, finite algebra: `odd_char_orthogonality`, `even_char_orthogonality`, `odd_char_goldbach_formula` (`φ(N)·G = φ(N)·D − 2·M_odd` for an abstract `CompleteCharacterSystem N R`), concrete instances `N = 8, 12` (`Audit.lean` L32–43).
- Bridges (hypotheses in, StrongGoldbach out): `strongGoldbach_of_li_liu_operator_bridge` with hypotheses `hdecomp : pairSum (w N) N = sub (M N) (E N)`, `hquad : AbsLe (E N) (mul (OpNorm N) (Q N))`, `hpp`, `hdom : lt (add (mul (OpNorm N) (Q N)) (PrimePow N)) (M N)` (`ConditionalBridge.lean` L153–164); `strongGoldbach_of_li_liu_spectral_bridge` adds `hspec : le (OpNorm N) (mul κ (δ N))` (L171–183); `isGoldbach_of_oddChar_moment_bound` with `hdom : 2 * sys.oddCharMoment f + totient N * PrimePow < totient N * diagSum f` (L315–319); `strongGoldbach_of_li_liu_from_100k_kernel` wires the threshold `B_kernel + 1` (L381–392). Comment at L378–380: "Any future proof of the analytic hypotheses for all even N ≥ 100,001 immediately yields a 100% kernel-verified proof of StrongGoldbach".
- Law modules, all finite identities and their bridges: `even_odd_goldbach_identity`, `principal_extraction_identity`, `strongGoldbach_of_evenOdd_deficit_from_100k_kernel`; `exact_quadratic_decomposition`, `reflection_cauchy_schwarz`, `strongGoldbach_of_l2_approximation_from_100k_kernel`; `short_short_annihilation`, `vaughan_reduced_goldbach_formula`, `strongGoldbach_of_vaughan_split_from_100k_kernel` (`Audit.lean` L69–126).
- Obstructions: `exact_palindromic_positivity_identity`, `meanZero_pure_spectral_identity`, `psd_neg_spectrum_lower_bound`, `psd_upper_bound_countermodel`, `no_universal_upper_bound_from_psd_and_S_bound` (`Audit.lean` L129–183).
- Rounds 6–7: `divisorDefect_eq_two_of_isPrime`, `isGoldbach_of_divisorDefect_pos`, `half_interval_jacobi_pellet_sum`, `bilinearForm_fourth_le_l2_schatten4`, `bilinearForm_dyadic_schatten_hierarchy`, `schatten4Trace_eq_deg_plus_c4`, `prime_or_semiprime_of_rough_lt_cube`, `semiprime_of_rough_shift_not_isGoldbach`, `strongGoldbach_of_c4_determinant_from_100k_kernel`, `poisson_zero_mode_vanishes_of_gt_width` (`Audit.lean` L193–237).

Not in Lean: `T_N`, the Hardy space, GRH, Theorems `DK-sharp` / `T-enclosure` / `vaughan-3x3`, the Hypothesis R numerics, every GL(2) statement.

## 7. arXiv:2612.07562 (Hao Yu, 4 Dec 2026)

"Almost equal": `|p_i − N| ≤ N^θ` for `i = 1, 2`, `1/2 < θ ≤ 1`, so the perturbing summands are `≤ N^θ` (YU L14–17, L65–67).

- Thm 1.1 (L87–103). For every `θ ∈ (1/2, 1]` there is an explicit `K(θ) ≥ 5` and effective `N_0(θ)` such that every even `2N ≥ N_0(θ)` has `≫_θ N^θ (log N)^{K(θ)−2}` representations `2N = p_1 + p_2 + 2^{ν_1} + … + 2^{ν_K}` with `|p_i − N| ≤ N^θ`, `2^{ν_j} ≤ N^θ/(4K)`. Table: `K_TM(θ) ≤ 152, 62, 26, 17, 13, 10` at `θ = 0.55, 0.6, 0.7, 0.8, 0.9, 1`.
- Thm 1.2 (L108–142). `p_1 ≡ a_1 (mod q_0)` for odd prime powers `q_0 ≤ N^δ`, `δ ≤ (θ − 1/2)/4`, with `K_1 = ⌈K_0 + C_1 log(2q_0)⌉`; both primes in progressions when `ord_{q_0}(2)` is small.
- Thm 1.3 (L149–185). `2N = p_1 + p_2 + (2p_3)^k`, `k ≥ 2`, `p_3 ≤ ½(¼N^θ)^{1/k}`, all three primes in progressions mod `q_0 ≤ N^δ`, `δ < δ_k(θ)`: `R = S_{k,q_0}(2N)·q_0 U M/φ(q_0)³ + O(… N^{-η})`, `S_{k,q_0}(2N) ≥ 2C_2`.
- Thm 5.1 (L896–923). Thm 1.3 without GRH for `7/12 < θ ≤ 1`, `q_0 = 1`, error `UM/(log N)^A`, ineffective.

What GRH gives (L70–75): "Unconditionally, primes in intervals of length N^θ are only accessible through zero-density estimates, which currently require θ > 17/30 … We therefore assume GRH for Dirichlet L-functions, which is now a theorem [1] (see also [19]); this covers the full range 1/2 < θ ≤ 1, gives effective constants, and allows prime summands in progressions to moduli q_0 ≤ N^δ without exceptional moduli."

K = 5 (L75–77): "In particular, combining [16, Theorem 1.2] with [1] makes K = 5 in (1) unconditional, provided the GRH used there concerns Dirichlet L-functions only." [16] is Li–Liu's Linnik paper (K = 6 unconditional, K = 5 under GRH, L61–63). Repeated at L105: "For unlocalized primes, K = 5 is available via [1, 16]".

On the binary problem itself: nothing beyond the framing "two sparse approximations to the binary Goldbach problem" (L13–14). No statement on K = 0, parity, or the sieve limit. Where GRH is indispensable in the paper (L191–194): "the exceptional-set argument needs pointwise bounds for the short-interval prime sums on all minor arcs, and for θ < 1 standard methods give no power saving for denominators between N^{2θ−1} and N^{θ−ε}; we do not know how to remove GRH there." Method: short-interval circle method, Selberg upper-bound sieve, measure estimate for large values of `Σ_ν e(2^ν α)` (L81–86).

## 8. Statements on parity, sieve, ratios, character matrices, reflected term, cancellation between characters, single sufficient inputs

- Ratios. TA L30: "We identify E_N(s, z̄) = P_N(s, z̄) − D_N(s+z̄) − K_N(s, z̄) as the exact residual of the **Conrey–Snaith / CFZ Ratios Conjecture** for all odd characters modulo N". TA L171 on composite N: "Li & Liu's K_N(s, z) is built directly from the local densities S(kN) of n ≡ ±m (mod N), it automatically matches the **conductor-averaged Conrey–Snaith / CFZ Ratios Conjecture** main + swap terms"; checked for `N = 2^K` by summing the swap factor `d^{-w}` over primitive conductors (TA L172–174). Gou–Wang–Xu and RC_D are not cited.
- Reflected ("swap") term. `K_N` is called the swap kernel. C2 L377: "Type I (P_N^{BB} − D_N^{BB}) does **not** cancel K_N: the swap kernel splits three ways (K_N^{BB} + K_N^{BC} + K_N^{CC} = K_N) with each piece of norm Θ(log N) due to V-rough semiprimes." C1 L23 names the target: "the Conrey–Snaith Ratios Conjecture off-diagonal Euler-Beta swap term for Σ_χ χ(−1) (L'/L)(s,χ)(L'/L)(w,χ̄) at shift 1/log N".
- Operator indexed by characters mod N. TA L169: "P_N is an arithmetic **sample covariance operator** (1/M)Σ_χ f_χ ⊗ f_χ … and Σ_N := D_N + K_N is its deterministic **population covariance model**", `M = φ(N)/2`; population covariance = Montgomery form factor `2π min(ξ,1)e^{-2cξ}` (TA L30). Against i.i.d. Gaussian draws, tex L403: "exact short-prime orthogonality (n < N/2) suppresses arithmetic ‖T_N‖_op by 2.26× relative to i.i.d. Gaussian draws from P_N". Separate matrix: the hyperbola matrix `(M_N)_{m,k} = Λ(N−mk) − Λ_maj(N−mk)` with Marchenko–Pastur top singular value (tex L756–762), indexed by (m,k), not characters.
- Cancellation between characters. C2 L215 (rank-1 conspiracy): "Any estimate that bounds ⟨P_N^{LL}h, h⟩ by putting absolute values inside the zero sum (or by bounding each χ individually and averaging) cannot distinguish the true GUE-decorrelated family from a hypothetical GRH-compliant family in which all χ ∈ X_N^- share identical zero ordinates γ_k = 2πk/log N". C2 L378: "requires **2-point zero decorrelation across χ ∈ X_N^-** beyond Montgomery's u = 1 range". C1 L291: "the Goldbach signal is a **uniform global scale shift across all φ(N) characters**, ruling out any strategy based on isolating a sparse subset of outlier characters." TB L32 (N = 2p): "the even and odd character sums are **each** ∼ ½N log N, while their difference cancels to (2C_2 − 2)N". pmd L54: "100%+ of the negative Goldbach signal resides in off-diagonal zero-pair correlation (γ_1 ≠ γ_2)".
- Parity and sieve. TB L372: "the **Selberg Parity Barrier (1949)** prevents any Type I sieve from distinguishing Λ(n) (supported on Ω(n) = 1, odd) from non-negative measures supported on even-parity almost-primes (Ω(n) = 2)". Neutralised twist, pmd L81: "even exact C_λ(N) ≡ 0 … allows R_prime = 0". Dual certificates, README L53: "explicit adversarial **zero-Goldbach pseudo-prime measures** (R_x(N) ≡ 0) match all arithmetic progressions up to θ_LP ≈ 0.45". Harman: Type II information on `[0.4391, 0.50]` suffices at level 1/2 (tex L135, L741). Liouville–Goldbach, pmd L70: a "Liouville–Goldbach counterexample" saturates Parseval and collapses `M_{x,y} = λ(N − xy)` to rank 1, while "for primes, Λ(dp) = 0 terminates the dynamical chain in 1 step".
- Single additional inputs that would suffice (TB L394–397, each "in addition to GRH"): (i) "Any L^{4+ε} Bound on E(α)"; (ii) "Non-Trivial Minor-Arc Phase Cancellation (|∫_m S(α)² e(−Nα)dα| = o(N))"; (iii) "Multiplicative Parity-Bias Control ((1/φ(N))Σ_{χ≠χ0} χ(−1)|ψ(N,χ)|² = (S(N) − N/φ(N))N + o(N))"; (iv) "Balanced Type II Shifted Convolution Bound (B_II(N; M, K) = Main + o(N/log^A N) for M ≈ K ≈ N^{1/2})". Final form, tex L834: "Proving logarithmic cancellation T_{C_4}(N) = o(N²/(log N)^{4A}) for the strict 2×2 determinant-0 hypersurface sum (N − p_11)(N − p_22) = (N − p_12)(N − p_21) across Harman's narrow bilinear window α ∈ [0.4391, 0.50]." Not sufficient, per the same table: pair correlation (TB L391), full Elliott–Halberstam (L392), optimal global fourth moment (L393).

---

# Reasoning (mine)

## (a) Where the repository places the remaining obstacle

One object under three names. After GRH every route it tries ends at the balanced bilinear sum `Σ_{m,k ∼ N^{1/2}} α_m β_k Λ(N − mk)`: in the Li–Liu operator it is the Type II × Type II block `P_N^{CC}`, the only block still carrying `(log N)²`; in the circle method and in the character dual it is the `log N/S(N)` deficit between an `L²` mass `∼ N log N` and a signal `∼ S(N)N`; in sieve language it is the comparison of primes with balanced semiprimes among `N^{1/3}`-rough `N − p`, where the Selberg twist `1 + λ` doubles the count. The size of the gap is a power of log (`(log N)²/S(N)` in operator norm, `log N/S(N)` on the single vector), never a power of N, and the numerics show the true quantity sitting at `N^{-1/2}`-scale: the loss is entirely in the method of bounding (absolute values over zeros, over characters, over Maass forms), not in the object. GRH for each `L(s,χ)` separately is exhausted; what is missing is a joint statement across the `φ(N)/2` odd characters of one modulus (their words: 2-point zero decorrelation across χ; family-level cancellation). The final formulation is a four-prime sum on a determinant hypersurface whose strict off-diagonal part must be `o(N²/log^{4A}N)`. 推过.

## (b) Do the Hypothesis R counterexamples touch RC_D or the Li–Liu hypothesis as analysed in R57?

Same object, confirmed from an independent direction: R57 §5 identified `P_N` as `∂_u∂_v` of the 2/2 ratio for odd characters mod N, `D_N` as the diagonal main term, `K_N` as the reflected term; TA L30, L171–174 say the same and check the conductor decomposition for `N = 2^K` explicitly. Thm `hyp-S-strength` (S ⇒ prime pairs of difference `kN`) is the `E_q` half of R57 §4 (KG row `X39-ll`).

The counterexample does not hit RC_D(ω_D) for any `ω_D ≤ 1/2`, and does not hit Hypothesis S. It concerns only the constant 1 in `‖T_N‖ ≤ δ_N`; violations are by factors 1.05–1.52 with no trend in N, while `δ_N ≈ N^{-1/2}(log N)^{3/2}`. RC_D allows `q^ε` and an implied constant; S needs `o(S(N))`, and the data have `‖T_N‖ ≈ 0.15` against `S(N) = 1.32` at `N = 2^17`. Read positively, the stress test is numerical support for the strongest admissible exponent: `‖T_N‖_op ≍ δ_N` is the operator-norm form of `ω = 1/2` at conductor N, for 16 moduli up to 510510, with an RMT explanation for the constant (sample covariance of `φ(N)/2` vectors against its population model, suppressed 2.26× by exact orthogonality below `N/2`). 推过.

Three things it adds to R57:

1. The constant in the square-root law depends on the arithmetic of N through `C_δ(N) = (S(N)φ(N)/N)^{1/2}`, worst at `N = 2^k, 2p`. R57 §2 noted that for `N = 2p` only the prime conductor p enters; so the worst case for the constant is exactly the pure Wang–Xu prime-conductor case. Any conjecture with an exact constant must be normalised by `(log N)^{3/2}/√φ(N)`, not by `δ_N`. 推过.
2. R57 (b)1 proposed the one-sided form: upper bound for the odd-character energy to relative accuracy `1/log N`. The repository's theorem and Lean countermodel show which side each tool reaches: positivity of `P_N` plus bounds on `D_N + K_N` gives `λ_min ≥ −C log N`, which bounds `G(N)` from above; the lower bound for `G(N)` needs the upper bound for `P_N` on `v_N`, and that is the side stuck at `tr P_N ≍ (log N)²`. The one-sided target of R57 is the hard side. It remains a one-sided upper bound for a nonnegative prime sum, so its shape still matches the GRH technique. 推过.
3. A ready-made indistinguishable world for the 12-16 programme: the rank-1 zero conspiracy (all odd χ mod N with identical ordinates `2πk/log N`). It satisfies GRH, simplicity and local spacing for every χ, and makes `‖P_N^{LL}‖_op = tr ≍ (log N)²`. Every argument that treats characters one at a time lives in both worlds. It should be compared with `x/rev/adversary.json`: the unmarked-parity world is defined on the integer side, this one on the zero side; whether the conspiracy world is realisable by an arithmetic function, and whether it implies the parity world, is open here. 灵感.

## (c) Routes the repository has closed (need not be retried)

Each with its stated terminal loss.

1. GRH + triangle inequality on `P_N, D_N, K_N` in any norm: `log N/S(N)` short at best (TA L109).
2. Short–long cutoff at `N/2`: removes 68.7% of the trace, exponent unchanged (C2 L377(1)).
3. Vaughan Type I cancelling `K_N`: false, the swap term splits three ways (C2 L377(2)).
4. Weight optimisation, denominator exponent `γ → 1/2⁺`, multi-vector positive cones, PSD mixtures: constants only (C2 L377(3); SDP report L14).
5. Even–odd deficit with any 1D weight: unitarily the minor-arc `L²` barrier (C1 L23). Isolating outlier characters: the signal is a uniform shift over all characters (C1 L291).
6. `L²` proxies with 1D weights: `ρ ≍ log N/S(N)`. 2D Maynard–Tao weights: `ρ ≥ 1.886` at full EH (pmd L65–68). Degree-12 asymmetric SDP: same `M_2` (SDP report L13).
7. Circle method with any nonnegative kernel, smoothing, Farey dissection: `J_w/I_w ≥ 1`, wall at `N log(N/max(Q,H))` (TB L31, L33). Pair correlation: stops at `H ≍ log N`. Optimal fourth moment: `E(X) ≪ (log X)²` at best (TB L391–393).
8. Elliott–Halberstam with a Type I sieve: `(1 + 1.23)` at WEH(0.999); divisor-defect law floors at exactly 4 (README L50, L55).
9. Matomäki–Radziwiłł–Tao at a single shift N: `N^{1/3}`-rough `N − p` never enter the factorisation chain; `C_λ(N) ≡ 0` is compatible with no representation (R3 L26).
10. Dispersion with Poisson / Weil / Kuznetsov + Kim–Sarnak / all GL(2) conjectures at once: `N^{1/4}, N^{1/8}, N^{53/256}, N^{1/8}` short in `|B|` at balance (tex L663–665). Spectral reciprocity: self-dual (tex L717–722). δ-method on Type II × Type II: `N^{1/2}` short (tex L666).
11. Higher-order Fourier analysis through `U^3`, moments through `L^8`, decoupling: primes and balanced semiprimes agree (tex L724).
12. Meromorphic continuation / theta-lift / Bost-slope lift of the GRH proof through `Z(s,w)`: natural boundary on `Re(s+w) = 1` (tex L725).
13. LP/SDP positivity from progression and divisor moments: explicit dual zero-Goldbach measures up to `θ_LP ≈ 0.45` (README L53).
14. Literal Hypothesis R with constant 1: violated at `2^k`, `2p` (§2).

Left open by the repository, in its own ranking: Hypothesis S and R(C); the single-vector one-sided bound; the four inputs of TB L394–397; `T_{C_4}(N) = o(N²/log^{4A}N)` on `α ∈ [0.4391, 0.5]`; the function-field mechanism (Pellet + sheaf families) for which it names the missing objects over Spec Z (README L47).
