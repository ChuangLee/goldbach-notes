# R56 · How the VP ≠ VNP barrier fell (two machine proofs + Raz follow-up)

Read 2026-12-17. Both proofs are used as theorems.

## Locator conventions

Line numbers `L…` refer to `pdftotext -layout` extractions (or to the source file itself for `.lean`/`.md`). Section / theorem numbers are given alongside so the locator survives without the extraction.

| tag | source | extraction / file |
|---|---|---|
| **A** | Anthropic `formal-math/vp-vnp/paper.pdf` (repo commit 6bb031d, 2026-12-02) | `/tmp/claude-0/s/814688213180/scratchpad/r56/txt/anthropic-paper.txt` |
| **A-St** | `formal-math/vp-vnp/Statement.lean` | `/tmp/claude-0/s/814688213180/scratchpad/r56/anthropic/formal-math/vp-vnp/Statement.lean` |
| **O1** | OpenAI `math/preprints/VP-and-VNP-are-different-November-23-2026/paper.pdf` (repo commit d8a83e9, 2026-12-14) | `/tmp/claude-0/s/814688213180/scratchpad/r56/txt/oai-vpvnp.txt` |
| **O2** | OpenAI `…/Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026/paper.pdf` | `/tmp/claude-0/s/814688213180/scratchpad/r56/txt/oai-hier.txt` |
| **O3** | OpenAI `…/Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/paper.pdf` | `/tmp/claude-0/s/814688213180/scratchpad/r56/txt/oai-hcperm.txt` |
| **O4** | OpenAI `…/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf` | `/tmp/claude-0/s/814688213180/scratchpad/r56/txt/oai-euclid.txt` |
| **O5** | OpenAI `…/Arithmetic-tensor-geometry-December-11-2026/paper.pdf` | `/tmp/claude-0/s/814688213180/scratchpad/r56/txt/oai-arith.txt` |
| **O6** | OpenAI `…/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/paper.pdf` | first 3 pages read, line numbers of `pdftotext -l 3 -layout` |
| **O-Lean** | OpenAI `math/lean/ComparatorChallenges/VPVNP.lean`, `math/lean/docs/379.md` | files in the repo |
| **R** | Raz, arXiv:2612.06725v2 (10 Dec 2026) | `/tmp/claude-0/s/814688213180/scratchpad/r56/txt/raz.txt` |
| **T** | third-party tutorial az9713.github.io/openai-anthropic-vp-vnp-tutorial | secondary, read through a fetch model |
| **K** | Gil Kalai blog 2026-11-24 and comment 2026-12-11 | secondary, read through a fetch model |

The OpenAI VP/VNP material is family 379, "Euclidean tensor geometry and its applications to complexity and combinatorics" (`math/overview.tex` L373). `math/history.md` L74: "The hierarchy and circuit lower bound papers subsume the results of *VP and VNP are different*, released November 23."

---

## 1. Main theorems

**Anthropic.** A §1.1 Theorem 1.1 (L65–69): "Over every field of characteristic p and for every m ≥ m0, every circuit for HC_m, and every circuit for PERM_m if p ≠ 2, has more than m^{c(log m)^{1/3}} gates."
Lean, A-St L44–46: `def MainTheorem : Prop := ∃ c : ℝ, 0 < c ∧ ∀ p : ℕ, ∃ m₀ : ℕ, ∀ (F : Type u) [Field F] [CharP F p], ∀ m ≥ m₀, ∀ s : ℕ, (Computes (hc F m) s → Beyond c m s) ∧ (p ≠ 2 → Computes (perm F m) s → Beyond c m s)`.
Model: general arithmetic circuits, list of polynomials, variables and constants counted as gates (A-St L23–27). Border version: A Theorem 1.4 (L88–89), "In particular VNP ⊄ closure(VP) over every field"; A-St L58–60, L93, L96.
Witnesses named in the theorem: Hamiltonian cycle polynomial (all fields), permanent (char ≠ 2). The polynomials the argument actually works on are two others reached by projection: the complete-network polynomial f_{k,ℓ} (A eq. 2.1, L296–306) and the run-sum Φ of a universal automaton (A eq. 2.2, L307–319). A L293–295: "Rather than analyzing the permanent or Hamiltonian cycle polynomial directly, in each case we work with another polynomial, which the permanent … can express."

**OpenAI.**
- O1 Theorem 1.1 (L64–65): "Over every field, border circuits for f_n require exp(Ω((log n)^{5/4})) gates. This is so even measuring approximation in degree n only." Witness f_n(Z) = Σ_x c_x Z_{1,x1}…Z_{n,xn}, "c_x counts accepting paths of an ordinary universal machine, running the program encoded by a self-delimiting prefix of x, with x itself as input" (L58–59). O1 Corollary 1.2 (L74–82) transfers to directed Hamiltonian cycle, permanent (char ≠ 2), border determinantal complexity, and the padded-permanent orbit-closure statement.
- O2 Theorem 1.1 (L51–65): "VF_F ⊊ VBP_F ⊊ VP_F ⊊ VNP_F"; VNP witness is the state sum Z_{G,q} (eq. 1.1, L70–77) on the n×n grid, circuit size n^{Ω((log n)^{1/12})}; binary tree and path give the two lower separations.
- O3 Theorem 1.1 (L33–42): degree-component border size of HC_N ≥ exp(c (log N)²/(log log N)²), "The same bound holds for Per_N if χ ≠ 2."
- Lean, O-Lean `VPVNP.lean` L52–54: `theorem vp_ne_vnp (F : Type u) [Field F] : (Valiant.Project.IsVP : Valiant.Project.Family F (fun n => Fin n × Bool) → Prop) ≠ Valiant.Project.IsVNP`.

## 2. The measure

A **spectral point in Strassen's asymptotic spectrum of tensors**, used through the *metric it induces on the tensor legs*. Category: tensor-power / asymptotic-spectrum functional. New ingredient in both proofs: the set of all such functionals is treated as a geometric object (a class of metric spaces, proved CAT(0)), and the proof quantifies over that class instead of evaluating one functional.

- Definition, A Appendix A, Definition A.1 (L1058–1060): "A spectral point on I is a function φ ≥ 0 on the tensors on I such that φ(1) = 1, such that φ(st) = φ(s)φ(t) for all tensors s and t, and such that φ(s) ≤ Σ_j φ(t_j) whenever s is covered by t_1,…,t_r." (s covered = s = Σ s_j, each s_j a restriction (⊗A_p)t_j, L1026–1030.)
- Induced metric, A Lemma A.2 (L1069–1074): φ(⟨q⟩_{uv}) = q^{d_φ(u,v)} for the q-dimensional "wire" (identity matrix between legs u, v); d_φ is a pseudometric with values in [0,1].
- Price, A Definition A.4 (L1121–1122): "A price on a finite set V is a limit of functions c·d_φ, where c ≥ 0 is a real number and φ is a spectral point on V."
- Existence is non-constructive, A Proposition A.5 (L1138–1142): "Below every upper functional there is a spectral point … by Zorn's lemma there is a minimal one."
- OpenAI form, O4 Theorem 1.1 (L51–62): "There is a compatible assignment H(T; x) to every tensor over k and every placement x … A binary wire between u and v costs ‖u − v‖. More generally, H(Δ_S(q)) = W(S) log₂ q", with H = W(S) log₂ F_S for a spectral point F_S; W = Gaussian mean width of the convex hull (L37–42).
- Geometry of the measure: A §2.2 (L416–421) "Averaging it over fine chains of points gives the inequality of Bruhat and Tits for prices (thm_cn)"; O4 Theorem 4.3 (L1065): "Every complete geodesic spectral space X is CAT(0)."
- Relation to rank: matrix rank across one cut is one spectral point (A L1063; O4 L88–89). O4 §1.1 (L94–103) shows averaging log-ranks over cuts is not a spectral point: on a direct sum of a horizontal and a vertical wire the geometric mean of ranks gives 3 where additivity needs 2√2.

In the second branch of each proof there is no measure: the argument is a diagonalization (item 6).

## 3. Why it is small on VP

One structural property of all circuits: the **balanced-product decomposition** from depth reduction (Hyafil / VSBR), applied gate by gate.

- A Lemma E.4 (L1885–1893): for the part f linear in each of k blocks of a size-L circuit, "f = Σ_{S balanced} Σ_{j=1}^{L} g_{S,j} h_{S,j}". A §2.2 (L398–399): "f = Σ_S f_S over the balanced sets, where the tensor of f_S has rank at most L across S (lem_balanced, as in depth reduction)."
- Rank becomes a wire, A Lemma A.3 (L1085–1091): a tensor of rank r across I1 | I2 "is a restriction of Π_{p∈I1}⟨n_p⟩_{p o1} · ⟨r⟩_{o1 o2} · Π_{p∈I2}⟨n_p⟩_{p o2}" with two new legs (hubs) o1, o2.
- Monotonicity under restriction + multiplicativity + sub-additivity over sums give A (2.3) L392 and A (2.4) L405: "length of f ≤ k + length of the wires to the hubs of S + d_φ(o_S, o'_S) log L."
- The cut may differ from term to term; one functional bounds all of them at once. O1 L113–115: "circuits give us low ranks across varying cuts, which is quite different from a single matrix". O2 Theorem 3.1(3) (L281–283): "H(T_1 + ⋯ + T_L) ≤ max H(T_i) + δ(S) log L"; O2 L292–293: "We can choose the auxiliary sites for this construction separately for each summand. Only the common output sites enter the sum penalty." O3 Lemma 3.3 (L511–512).

Second branch, the property of circuits used: the low-degree part of the output can be evaluated by following a single parse tree. A §2.1 (L331–337): "evaluates the part of degree at most d of the output … in about d (log L)^{O(1)} steps … one run for each parse tree … a run does not compute with the constants of the circuit but only records their names." O1 L145–147: "the same circuit services all the queries: it is possible to batch, charging essentially only degree per query since we compute by counting and may follow just one parse tree."

## 4. Why it is large on the hard polynomial

The witness is chosen so that its coefficient tensor is a **product of wires (a graph tensor)**, on which every spectral point is computed exactly by multiplicativity, and whose graph has every balanced cut crossed by a constant fraction of the wires.

- A §2.2 (L375–386): "log φ(t) = Σ_e d_φ(u_e, v_e) log q_e … Products of wires are the only tensors whose value can be read off from the metric d_φ … for a general tensor, such as that of the permanent, we have no formula for φ(t) … This is why the argument works with polynomials whose tensors are products of wires."
- A §2.3 (L441–443): "every balanced set S of nodes is crossed by |S|(k − |S|) ≥ 2k²/9 of the k(k − 1)/2 wires." A Figure 3 (L469–473): "a path, the network of an iterated matrix product, has balanced sets that a single wire crosses."
- The hub shift, A §2.3 (L448–456): ends of wire ab at ±½e_a in R^k, hub of S displaced by η ~ k^{-1/2} toward the resultant of the crossing wires; saving a fixed fraction of k forces ℓ·saving ≤ ck + 2η log L. O1 §2.1 (L236–250) the same computation on a bounded-degree expander: change of cost "−mu√(γd) + Dmu² + hu".
- Property of the permanent used: **only VNP-completeness** (it expresses every sum over bit vectors of products of local weights by substitution). A L320–325: "It enters once in each case … through an explicit form of Valiant's completeness theorem." No symmetry group, no self-reducibility, no identity specific to the permanent. A Proposition E.1 (L1802–1811); O3 Lemma 3.4 (L696–700).

## 5. Barriers

| barrier | Anthropic | OpenAI |
|---|---|---|
| Rank methods / EGOW | A §1.2 (L146–149): "Rank methods cannot give strong lower bounds for the rank of tensors [EGOW18, GMOW19]. In the flat case we use, instead of ranks, functionals in a variant of Strassen's asymptotic spectrum". | O1 L113–115 (quoted in item 3). O3 §3.1 (L504–506): "A product on one cut can have large matrix rank on another, which limits the information from testing a single flattening (see [20] for barriers to matrix-rank methods)." O4 §1.1 "Why a spectral point is needed" (L87–103). |
| ΣΠΣΠ chasm / shifted partials | Silent. Depth reduction is cited as background only (A L117–119). | O1 L115–118: "the depth-four program … formidable progress via shifted partials and beyond … but with constants critical for unrestricted circuit implications … Here the approach will be different, although varying cuts play an essential role." (L121–122) |
| Algebraic natural proofs (FSV, GKSS) | A §1.2 (L151–157): "The spectral points that we use are not explicit at all, since they are only known to exist by Zorn's lemma (prop_gauge). Algebraically natural proofs … may be unable to prove superpolynomial lower bounds for general circuits, and there is evidence in both directions. In the contracting case no property of polynomials other than low degree is used, and the argument ends in a diagonalization." | One pointer, no analysis. O1 L119–121: "For more perspectives, including the power and possible limitations of proofs by low-complexity equations, see [71, 41, 26, 27, 25]." O1 L103–104: "We give no explicit module of equations". |
| GCT occurrence obstructions (BIP) | A §1.2 (L127–130): "occurrence obstructions … cannot give superpolynomial bounds [IP17, BIP19]. Our proof does not follow this programme, since it uses neither representation theory nor orbit closures". The border theorem yields the Mulmuley–Sohoni statement as a consequence (L131–134). | O1 L103–105: "We give no explicit module of equations or representation-theoretic obstruction; occurrence obstructions are known not to work for standard GCT with large polynomial padding [14]." Orbit-closure exclusion stated in O1 Corollary 1.2 (L79–82). |
| Relativization / algebrization | A L157–158: "We have not analysed how it relates to relativization and algebrization". | Silent. |

Commentary: K (comment of 2026-12-11, Kalai): "What I heard from experts is that it is quite possible that the proof of VP ≠ VNP is a natural proof (or can be modified to be) … it will thus disprove the conjecture that the natural proof barrier is based on for algebraic circuits." T has no discussion of natural proofs or occurrence obstructions.

## 6. Amplification, two windows, counterexample amplification

All three occur.

- **Tensor-power limit inside the measure.** A Proposition A.5 proof (L1143): "Let r(t) = inf_{n≥1} p(t^n)^{1/n}, which by Fekete's lemma is also the limit" — exact multiplicativity is obtained by taking n-th roots of tensor powers.
- **Duality as "fixed advantage × N beats 2^{εN}".** A Theorem A.6 (L1164–1167): if every spectral point has φ(C) ≤ max_β φ(A_β), "then for every ε > 0 and all large N the power C^N is covered by at most 2^{εN} tensors, each of which is a product of N factors from A_1,…,A_r." A L1168–1170: "All identities of Sections G to J arise in this way, and none of them is written down explicitly."
- **OpenAI strict shortening**, O1 Definition 2.1 (L187–197): a finite sum identity with "w + 2D log₂ A < 2Dm"; "at width tm we get an exact sum with poly(t)A^t terms of cost ≤ tw. Taking powers we can and will even pay for rounding up the log." O1 L169–170: "stretch because a single fixed saving will boost the lower bound to stretched exponential." O1 L152–153: "Wire saving in big networks must be made to iterate (compare gap amplification …)".
- **Flat branch**: wire width ℓ → ∞ at fixed k removes the additive selection cost, A L457: "The term ck is negligible for fixed k and large ℓ".
- **Diagonalization** closes the other branch. A §2.4 Step 5 (L542–544): "Applied to itself, P has a value V with V = 1 + V, which is impossible in a nonzero ring (thm_noacc)." O1 proof of Theorem 3.1 (L316–318): "Multiply the replay equation by Ω and cancel using the boundary equations: e_*Ω = 0, a contradiction."
- **Two windows.** Inside the VP/VNP proofs the second window is reduction to a finite field, used to make the circuit's constants finite advice, not as a size-versus-divisibility comparison: A L539–541 "Correctness of an accelerator is a family of identities in its constants over A, so it survives reduction to a finite field E"; O1 Lemma 4.1 (L350–352) "there is a prime p of polynomial bit length for which the same inclusion holds over F_p", O1 L159–163 "We realize the limit as an eigenvector law … Cartier operators in positive characteristic are key to this step, even if we began in characteristic zero." The explicit archimedean-versus-divisibility form appears in the December follow-up O5 Theorem 1.1 (L115–120): "A decomposition Y = Z + G + L with Z ∈ 2^{-b}Z and G ∈ 2^{q}Z entrywise … obeys the estimate (1 − α − β)(P(Y) − P(Z)) ≤ (α + β) diam(S) log D_Y + Δ(S) log 3", α from the Euclidean norm of L, β = b/(b+q); and in O6 (item 10).

## 7. The role of the sign

The sign does not enter the measure. Both proofs state that the only step that fails for the determinant is the projection step.

- A §2.5 (L546–550): "it fails at one point only: the reduction of clause sums to the permanent (the arrows marked P in Figure 1). So our results imply that f_{k,ℓ} in the flat case, and Φ in the contracting case, has no reduction of comparable size to determinants."
- The reduction gadget uses a cancellation that needs ½: A Proposition E.1 (L1810–1811) "the permanent of an M × M matrix … whose entries are 0, ±1, ±½"; A L567–569 "Of the field we use only that 2 ≠ 0, for the matrix entries ±½ … in characteristic two, where the permanent is the determinant, the construction stops there". O3 proof of Lemma 3.4 (L755–759): "the only states that contribute are those using neither deleted edge or both, each with factor one. This cancellation uses the inverse of 2." O3 §1 (L27–29): "In characteristic two all permutation signs equal one, so the permanent coincides with the determinant."
- The same measure does give bounds for the determinant where the determinant can express a suitable network: O2 Theorem 1.1 (L67–68) "The determinant of an n × n matrix of independent variables also has degree-component border formula size at least n^{Ω(log log n)}", because (L91–93) "its polynomial is a signed cofactor of a polynomial-size matrix of affine forms" — the path state sum. R Theorem 4 (L826–827): non-commutative circuits for per_n or det_n both need 2^{Ω(n)}; the sign is absorbed by ε = ±1 in the block matrix (L857–864 "Thus the coefficient is again 1").

[A reasoning] The determinant/permanent difference is located in *which graph tensors each can express by projection*. The determinant expresses path-like networks (iterated matrix product), where a balanced cut is crossed by one wire and the hub shift saves nothing against circuits; the permanent expresses arbitrary constraint networks (complete graph, expander, grid, a universal machine's tableau), where every balanced cut is crossed by a constant fraction of wires. The sign is what makes the unsigned gadget cancellation (needing 1/2) unavailable in the signed sum.

## 8. Same idea? Differences

Same skeleton (T §D1: "Neither paper cites the other's VP paper"): spectral points → prices as distances → crossing identity → CAT(0) → win-win dichotomy (Euclidean prices exist ⇒ direct hub-shift bound; otherwise a fixed wire-saving identity ⇒ compression of computations ⇒ diagonalization against the circuit via parse-tree replay) → transfer to HC / permanent by completeness.

Differences:
1. **Dichotomy.** Anthropic proves it as a theorem (A Theorem 2.2, L289–292: "Over every field k at least one of the two hypotheses … holds … We do not know which of the two hypotheses holds, even over R"), with the contracting hypothesis stated on prices on Mat_μ(F_2) (A Definition 2.1, L219–223). OpenAI's Nov 23 dichotomy is tautological (strict shortening exists or not, O1 L208–209, L256–259). OpenAI's Nov 24 paper then proves the flat side unconditionally: O4 Theorem 1.2 (L140–141) "Over every field there is a spectral flat of every positive finite dimension" — by running the compression/contradiction once, inside O4 (Figure 2, L169–192), instead of inside each lower bound. O3 uses a different dichotomy for stronger bounds: whether the characteristic "admits ports" (a nonlinear Poincaré inequality on bounded-degree graphs, O3 L121–127).
2. **Witness graph.** Complete graph K_k with ℓ-bit wires (A L435–443); bounded-degree expander (O1 L209–216); square grid (O2); an explicit {0,1} tensor yielding tensors of minors via exterior multiplication (O3 L171–176).
3. **Bounds.** A: 2^{c(log m)^{4/3}} flat, 2^{c(log m)²/log log m} contracting (A L428–430). O1: exp(Ω((log n)^{5/4})). O3: exp(c(log N)²/(log log N)²), and 2^{N^{ε_χ}} in characteristics admitting ports (O3 L196–199). O2 grid: n^{Ω((log n)^{1/12})}.
4. **Class of functionals.** Anthropic uses a larger class than Strassen's spectrum (A L1064–1066: "This class is larger than Strassen's asymptotic spectrum, whose points are in addition additive under direct sums"). OpenAI uses ordinary spectral points with direct-sum additivity (O4 L26–30) and derives the mean-width formula for multi-party shared labels, which Anthropic does not need.
5. **Border complexity.** Anthropic: Laurent-series approximating circuits (A Definition 1.3, Appendix N). OpenAI: slice the border point to a curve, read the value by residues, Cartier operators at a chosen prime (O1 §4–5).
6. **Endgame.** Anthropic: Poincaré inequality on unitriangular groups → rerouting laws via duality → every network is a sum of trees → cutting theorem → accelerators at all scales → V = 1 + V. OpenAI: ribbon-like switching hosts, RAM transcripts checked by sorting, replay lemma with matrix weights W_μ, e_*Ω = 0.
7. **Scope.** OpenAI extracts from the same geometry the whole hierarchy VF ⊊ VBP ⊊ VP ⊊ VNP and non-complexity results (item 10). Anthropic stays on the single theorem and its border form.
8. **Formalized part.** A L580–582: every numbered statement except Remark N.6. O-Lean `379.md` L29, L37: exact separations formalized, "The paper's explicit n^{Ω((log n)^{1/12})} lower bound … remains unformalized", likewise the (log N)²/(log log N)² bound.

## 9. Raz, arXiv:2612.06725

Takes: the Euclidean pricing theorem as a black box and the hub/wire construction. R §4 (L352–353): "We state the Euclidean Pricing Theorem of OpenAI [OAI26a, Theorem 1.1], [OAI26b, Theorem 3.1]." R proof of Lemma 5.2 (L629): "We follow the wire construction in the proof of Lemma 3.2 of [OAI26b, pp. 7–8]." Only the flat branch; no diagonalization.

New:
- Structure lemma for non-commutative circuits with **balanced intervals** in place of balanced sets, R Lemma 3.4 (L318–323): "f_P = T_1 + … + T_m, where m ≤ d²/3, and there are distinct balanced intervals J_1,…,J_m ⊆ {2,…,d} such that Σ rank_F M_{J_i}(T_i) ≤ sd²." Polynomially many cuts, so the sum penalty is 2π log₂ d (L799–803) instead of a term linear in d.
- Witness f = Σ_{b∈[n]^k} x_{b1}…x_{bk} x_{b1}…x_{bk} (eq. 6, L535–538), coefficient tensor = k wires, placed at antipodal points of the unit circle (L562–577), price H(T; y) = 2k log₂ n; each summand ≤ (8d/9) log₂ n + (2/3) log₂ R (Lemma 5.2, L620–623).
- R Theorem 3 (L782–784): "every non-commutative circuit over F that computes f has size ≥ n^{Ω(d)}." R Theorem 4 (L826–827): "Over every field F, every non-commutative circuit computing per_n(Z) or det_n(Z) has size ≥ 2^{Ω(n)}." Abstract (L18–22): via [Raz26], the same bounds for circuits over free non-commutative rings computing the induced functions.
- R L109–114 records independent work of Liu and Sra using the same techniques, including a lower bound for the Hrubeš–Wigderson–Yehudayoff sum-of-squares problem.

## 10. Stated transfers

- **Boolean complexity: none.** A §2.5 (L551–558): "A Boolean circuit for HC_m … may compute any polynomial g = HC_m + Σ_i (x_i² − x_i)h_i, and our theorem says nothing about such g. The proof breaks at the two steps that look inside the circuit". A L562–563: "Nor can a large Boolean circuit take the place of the program that the contracting case refutes, since we know no way to run it faster than gate by gate." O1 L100–101: "Nor is this a separation for decision problems in the Boolean model." K: "In the Boolean circuits the barrier are cryptographic and it is harder to think that they could be violated."
- **Number theory: yes, by OpenAI.** O5 abstract (L5–18): "We study how accurately an algebraic tensor can reproduce shared indices at one embedding of a number field when it admits simple approximations at other places … We apply the bound to limit the accuracy of simultaneous approximations at archimedean places and at places above a fixed prime." O5 §1 (L23–28): "In Diophantine approximation one often takes a field trace to turn local estimates into a bound on an integer … The bound is stable under both a small error and an error divisible by a power of two." O6 abstract (L5–12): "We extend the product formula to a comparison of tensor measurements that are additive under tensor product … The weighted sum of the expected gaps in these bounds is at most λ times the logarithmic height of the tensor." O6 intro (L23–27): "the matrix diag(1, p) has rank two over Q and rank one on reduction modulo p … What can play the role of the determinant when there are more than two indices".
- **Other sum-of-products problems, OpenAI family 379** (`math/overview.tex` L373): "The square matrix multiplication exponent is 9/4 over every field. The logarithmic exponent of finite abelian Fourier transforms is 1/2. Integer multiplication on tapes takes n(1+log n)^{1/2+o(1)} time on one fixed machine … an exponential bound for sunflower-free families with a fixed number of petals." O5 L84–86: "a tripod with three unit arms meeting at a common point, enters the lower bound of 9/4 for the matrix multiplication exponent."
- **Non-commutative circuits, free rings, sum-of-squares**: R (item 9).
- **Anthropic**: determinantal complexity / Mulmuley–Sohoni statement (A L131–134); A L159–160 "Lower bounds for the permanent have consequences for the derandomization of polynomial identity testing, but we have not worked out what our bound gives there."

---

## [A reasoning] (a) The idea for a mathematician outside complexity theory

Think of a multilinear form in k groups of variables as a tensor with k legs. A small circuit writes that tensor as a sum of few pieces, each of which factors, up to low rank, across *some* split of the legs into two comparable halves — a different split for each piece. No single matrix rank sees this, because a sum of pieces that are each simple across their own split can have full rank across every split. Strassen's theory supplies functionals on tensors that are multiplicative under tensor product, monotone under local linear maps, and sub-additive under sums. Each such functional prices a "wire" (identity matrix between two legs) by a number, and those numbers form a metric on the legs. The proofs show these metrics always have nonpositive curvature, and then split into two cases. If the metric can be made Euclidean, put the legs of a network whose every balanced cut severs many wires at antipodal points of orthogonal axes; a low-rank piece can be routed through two hubs, and moving the hubs slightly toward the cut wires shortens total wire length by a fixed fraction unless the rank is huge. The network itself costs exactly its total wire length, so the circuit must be large. If the metric cannot be made Euclidean, the defect is, by duality, a concrete algebraic identity that rewires any tensor network more cheaply than laying its wires; iterated, it compresses every nondeterministic counting computation, and a small circuit for a VNP-complete polynomial would then let a program compute its own count plus one. Either way the circuit is large. The permanent enters only because every such network or count is a substitution instance of it.

## [A reasoning] (b) Believed obstacles and what happened to each

| obstacle | fate | why |
|---|---|---|
| Rank / flattening methods cannot exceed trivial bounds on tensors (EGOW, GMOW) | **circumvented** | The measure is not a rank of a fixed linear map. One functional bounds simultaneously all pieces, each low-rank across its own cut; the price of summing is only log(#pieces) × width. The witness is chosen so the functional is exactly known on it. |
| ΣΠΣΠ chasm: depth-4 bounds must beat n^{Ω(√d)} with sharp constants | **irrelevant** | No depth reduction to bounded depth is used; only the balanced-gate cut that depth reduction starts from, applied to unrestricted circuits. |
| Algebraic natural proofs (FSV, GKSS): no lower bound via efficiently computable vanishing equations if succinct hitting sets exist | **circumvented** in the argument as written; **possibly refuted** as a conjecture | The functional exists by Zorn's lemma / compactness and is never evaluated; the second branch is a diagonalization using only low degree. Whether the proof can be made natural — which would refute the hardness assumption behind the barrier — is reported open in K. |
| GCT occurrence obstructions do not exist (BIP) | **irrelevant** | No representation theory, no orbit closures; the orbit-closure non-membership comes out as a corollary of the border bound. |
| Diagonalization cannot beat non-uniform advice | **circumvented** | The geometric defect compresses computations enough that the circuit's constants, moved in front of the sum and reduced to a finite field, become advice shorter than the running time at a larger scale. |
| The proof must distinguish permanent from determinant inside the measure | **irrelevant** | The measure never looks at either. The distinction is carried entirely by Valiant completeness (what each can express by projection). |
| Border complexity needs separate algebraic-geometric input | **circumvented** | Price sublevels are Zariski closed (O2 Theorem 3.1(4)); in the diagonal branch, Laurent series (A) or curve/residue/Cartier (O). |

## [A reasoning] (c) What let the method escape a barrier believed to block "all natural methods"

1. **The measure is quantified, not computed.** The proof uses "there exists a functional with these exactness properties", obtained by tensor-power regularization and a maximality argument. A barrier that speaks about properties decidable from the coefficient vector has no grip on an object that is only asserted to exist and is evaluated on exactly one tensor family (wire products), where multiplicativity alone fixes its value.
2. **Win-win through duality.** The usefulness of the measure is not proved. Its failure is converted, by Strassen duality, into an explicit resource — a rerouting identity — and that resource is an *algorithm*. Hardness then follows from a hierarchy-type diagonalization. A barrier against "natural" measures and a barrier against diagonalization are each avoided by being in the other regime when it applies. The dichotomy is on a hypothesis about the *field and the space of functionals*, not about the polynomial.
3. **Simultaneity instead of pairwise tests.** Circuits are easy against every single flattening test taken separately; the obstruction is that one placement in one metric space must serve all balanced cuts at once. The earlier methods could distinguish the hard tensor from each low-rank-across-one-cut piece, but had no instrument making all those decisions on one object. The spectral metric is that instrument.
4. **The hard instance is moved to where the measure is exact.** The proof does not estimate the measure on the permanent. It chooses a polynomial whose tensor is a product of wires and lets completeness carry the bound back. The difficulty of the natural witness is traded for universality of the witness.
5. **Amplification removes constant-factor cleverness.** Tensor powers with n-th roots make the functional exactly multiplicative; a fixed fractional wire saving, repeated t times against poly(t)·A^t terms, becomes a stretched-exponential gap.
