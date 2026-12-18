# R55 audit2 · three claims checked against primary sources

Audit date 2026-12-17. Sources opened directly: arXiv abstract pages and PDFs (text extracted with pdftotext), Crossref record, GitHub raw files. Quotes are verbatim from those texts; math symbols transcribed in plain text. No numeric experiments.

---

## Claim 1 · arXiv:2611.32977, (N,+,P) undecidable unconditionally

**Verdict: CONFIRMED WITH CORRECTION.**

Correction: multiplication is NOT shown definable in (N,+,P). The paper says so explicitly. The undecidable fragment is exists^5 forall^* exists^* (not existential). The definability result is for (N,+,pr) with pr(n) = nth prime.

Source: https://arxiv.org/abs/2611.32977 (v1, 24 Nov 2026, cs.LO), Joris Nieuwveld, "On Presburger Arithmetic Expanded with Prime Numbers", 7 pages, PDF https://arxiv.org/pdf/2611.32977

Main theorems (p. 2, §1):

> Theorem 1.2. The theory FO(N; +, P) is undecidable.
>
> Despite establishing undecidability, we do not obtain a definition of multiplication.
>
> Theorem 1.3. Multiplication is definable in the structure <N; +, pr>.

with "pr(n) is the nth prime ... So pr(1) = 2. To make pr total, we set pr(0) = 0".

Fragment (p. 4, Remark 2.3):

> Hence already the ∃^6 ∀^* ∃^* -fragment of FO(N; +, P) is undecidable ... In fact c′ can be eliminated ... This gives the ∃^5 ∀^* ∃^* -fragment. The number of inner quantifiers in our construction is unbounded

For (N,+,pr) (p. 5, Remark 3.2): "the ∃^* ∀^* ∃^* -fragment of FO(N; +, pr) is undecidable, using the undecidability of Hilbert's tenth problem".

Existential fragment (p. 7, §5): "we expect that the existential fragment of FO(N; +, P) is decidable again assuming Dickson's conjecture." Also p. 7: "The proof of Theorem 1.2 does not show that multiplication is definable in <N; +, P> ... we expect that the techniques from this note cannot settle definability of multiplication in <N; +, P>".

Method, as claimed:
- Counter machines: Theorem 2.1 = [10, Theorem 2] of Karimov–Nieuwveld–Ouaknine, arXiv:2609.20415 (17 Sep 2026): "Every structure that simulates counter machines has an undecidable first-order theory." Proposition 2.2: "If Lemma 1.5 holds, then <N; +, P> simulates counter machines."
- Hildebrand–Maier (Proc. AMS 104 (1988) 1–9): used in discrete form, Theorem 4.1, "This is precisely inequality (17) in Hildebrand and Maier's paper." Note this is the 1988 paper on limit points of normalised consecutive prime gaps, not the Maier-matrix "irregularities in short intervals" paper (Hildebrand–Maier 1989); the phrase "irregularity of primes in short intervals" in the claim is a mislabel.
- Key lemma (p. 3), Lemma 1.5 (Two-run lemma): "For every k ≥ 1 and every permutation σ of {1, . . . , k} there are two runs p0 < p1 < · · · < pk and q0 < q1 < · · · < qk ... Put ei = pi − qi and ∆ = max |ei − e0|. Then (a) e_σ(1) < e_σ(2) < · · · < e_σ(k), and (b) every gap of the second run exceeds 2∆".
- No unproved hypothesis is used. Abstract: "We prove unconditionally".
- Side remark p. 7: order is definable in <Z; +, P> via Tao's five-primes theorem, so FO(Z;+,P) is undecidable too.
- Goldbach relevance stated on p. 1–2: "Goldbach's conjecture is easily expressed in FO(N; +, P)".

Classical background:

- Bateman–Jockusch–Woods, J. Symbolic Logic 58 (1993) 672–687, DOI 10.2307/2275227. Abstract (Crossref record https://api.crossref.org/works/10.2307/2275227): "It is shown, assuming the linear case of Schinzel's Hypothesis, that the first-order theory of the structure <ω; +, P>, where P is the set of primes, is undecidable and, in fact, that multiplication of natural numbers is first-order definable in this structure. In the other direction, it is shown, from the same hypothesis, that the monadic second-order theory of <ω; S, P> is decidable, where S is the successor function." CONFIRMED. Hypothesis is the linear case of Schinzel = Dickson. Nieuwveld p. 1 restates it with < in place of S: "FO(N; <, P) is decidable assuming Dickson's conjecture (and even more strongly, that the monadic second-order theory of this expansion would be decidable)".
- Kaplan–Shelah, arXiv:1601.07099 (v2, 14 Feb 2016; JSL 82 (2017) 1041–1050). p. 2: "Theorem 1.2. Assuming (D), the theory T_{+,Pr} is decidable, unstable and supersimple of U-rank 1." Abstract: "the theory Th(Z,+,1,0,Pr) where Pr is a predicate for the prime numbers and their negations is decidable, unstable and supersimple." CONFIRMED.

Unverified: BJW full text not opened (abstract only). arXiv:2609.20415 Theorem 2 read only as quoted by Nieuwveld. Hildebrand–Maier inequality (17) not opened. The Nieuwveld paper is a v1 preprint, 3 weeks old, no referee report located; AI declaration (p. 7): "Claude Opus 5.5 was used to prepare this note ... it returned a first draft of the proof presented in Section 4."

---

## Claim 2 · Erdős–Szemerédi sum-product over R

**Verdict: both internal notes CONFIRMED; they do not conflict. The "REFUTED" note needs the scope qualifier "over R only; Z and bounded-degree number fields open".**

Refutation. https://arxiv.org/abs/2605.28781 (27 May 2026, 25 pages), Thomas F. Bloom, Will Sawin, Carl Schildkraut, Dmitrii Zhelezov, "The sum-product conjecture is false for real numbers". PDF p. 2:

> Theorem 1.1. There exists an absolute constant c > 0 such that there are arbitrarily large finite A ⊂ R with max(|A + A|, |AA|) ≤ |A|^{2−c}.

Conjecture as stated there (p. 1, eq. (1.1)): max(|A + A|, |AA|) ≥ |A|^{2−o(1)}.

Construction (p. 2, Theorem 1.2): "There are infinitely many d, with accompanying totally real number fields K of degree d over Q, such that, for any X ≥ 1, there exists A ⊂ O_K with X^d ≤ |A| ≤ (CX)^d, |A + A| ≤ C^d |A|, and |AA| ≤ 2^{−d} |A|^2." Corollary 1.3: for any ε in (0,1), |A + A| ≤ |A|^{1+ε} and |AA| ≤ |A|^{2−cε}.

Scope (p. 1–2): "The degree of these fields tends to infinity as the sets grow (like ≍ log n for a counterexample of size n), and so (1.1) may still be true in number fields of bounded degree (and, in particular, the original setting of Z)." Explicit constant (p. 2): "c ≥ 0.00000087". The paper also disproves the k-fold conjecture (Theorem 1.4, max(|kA|,|A^(k)|) ≤ |A|^{C log k / log log k}) and gives analogues for p-adics, finite fields, function fields.

Best lower bound. Same PDF p. 1: "max(|A + A|, |AA|) ≥ |A|^{4/3+c−o(1)} for A ⊂ R ... with the current record of c = 10/4407 due to Cushman [8]." Cushman: https://arxiv.org/abs/2512.13849 (v1 15 Dec 2025, v2 29 Jan 2026), abstract: "for A ⊂ R finite, max{|A+A|, |AA|} ≫_ε |A|^{4/3 + 10/4407 − ε}". No later improvement found; a DeepMind formal-conjectures issue dated 2 Dec 2026 (https://github.com/google-deepmind/formal-conjectures/issues/9049) records "lower bound 4/3 + 10/4407 ≈ 1.335602 (Cushman [Cu25], 2025); upper bound 1.99999913 (Bloom–Sawin–Schildkraut–Zhelezov [BSSZ2026], explicit published value)".

Current state of the real exponent: 4/3 + 10/4407 ≤ exponent ≤ 2 − 8.7e-7.

Follow-ups opened (abstract pages only):
- arXiv:2607.20525 (Huang, 9 Jul 2026): GPT-5.5 Pro agent "autonomously generated correct proofs that the sum-product conjecture is false over R in 7 of 8 independent trials"; calls BSSZ "a human disproof".
- arXiv:2610.26737 (Lemley–Chew, v2 26 Oct 2026): "the additive-box times unit-box construction of Bloom, Sawin, Schildkraut, and Zhelezov cannot produce sum-product counterexamples in any fixed totally real number field". Supports the scope qualifier.
- arXiv:2610.36930 (Zhang–Zeng–Wang): comments field says "we therefore request withdrawal"; do not cite.

Unverified: BSSZ journal publication or formal (Lean) check not located; status is an arXiv preprint by four specialists, relied on by the follow-ups above and by the DeepMind/Tao-constants tracker. The proof body (§3–5) was not read. The "1.9993" sharper upper bound in the GitHub issue is flagged there as "An unverified forum note".

---

## Claim 3 · VP ≠ VNP announced 2026 with Lean proof; Raz arXiv:2612.06725 builds on it

**Verdict: CONFIRMED WITH CORRECTION.**

Corrections: (a) two laboratories, two separate proofs: Anthropic 23 Nov 2026, OpenAI 23 Nov (first manuscript) and 24 Nov (superseding papers). (b) Raz builds on the OpenAI papers [OAI26a, OAI26b] only, not on Anthropic's proof, and his own results are about non-commutative circuits. (c) "Machine-checked" covers the Lean statements; no human check of the proofs or of statement fidelity is recorded.

### Anthropic
Repo https://github.com/anthropics/formal-math , folder `vp-vnp/`; single commit "vp-vnp: VP != VNP, paper and Lean proof", 2026-11-23T20:04:44Z (GitHub API). Files: paper.pdf, Statement.lean, Solution.lean, Challenge.lean, comparator.json. License Apache 2.0. Lean 4 v4.33.1.

paper.pdf p. 2, "VP ≠ VNP over every field", author "Claude, Anthropic":

> Theorem 1.1 (main theorem; thm_allfields). There is an absolute constant c > 0 such that for every p, zero or prime, there is m0 with the following property. Over every field of characteristic p and for every m ≥ m0, every circuit for HC_m, and every circuit for PERM_m if p ≠ 2, has more than m^{c (log m)^{1/3}} gates.
>
> Corollary 1.2 (cor_allclasses). Over every field, VP is a proper subset of VNP.
>
> Theorem 1.4 (approximate computation; thm_approx). Theorem 1.1 holds for circuits that approximate HC_m, respectively PERM_m. In particular VNP ⊄ closure(VP) over every field.

Lean statement (Statement.lean): `def Separation : Prop := ∀ (F : Type u) [Field F], VP F ⊂ VNP F`; `def SeparationClosure : Prop := ∀ (F : Type u) [Field F], ¬ VNP F ⊆ VPBar F`. Model: general arithmetic circuits, gates = variable, constant, sum or product of two earlier gates; variables and constants count as gates.

README (vp-vnp/README.md): "The result was discovered by an internal research Claude model. This folder holds the paper and its Lean 4 formalization. Both were written by AI models, and no human mathematician has checked the proof." And: "Lean checks the proofs, but no machine checks that this file says what is claimed." Axioms: "no axiom other than propext, Classical.choice and Quot.sound"; CI re-checks "with a second, independently written kernel, nanoda". Abstract: "it does not settle that conjecture [P ≠ NP]".

### OpenAI
Repo https://github.com/openai/math , `history.md`:
- "## November 23, 2026 ... *VP and VNP are different*. This result was obtained on November 6, 2026."
- "## November 24, 2026 ... The hierarchy and circuit lower bound papers subsume the results of *VP and VNP are different*, released November 23."

`preprints/VP-and-VNP-are-different-November-23-2026/paper.pdf`, abstract: "We prove that VP differs from VNP over every field. The lower bound holds for border circuits and is superpolynomial, of the form exp(Ω((log n)^{5/4})). In particular it applies to the permanent outside characteristic two." Theorem 1.1: "Over every field, border circuits for f_n require exp(Ω((log n)^{5/4})) gates."

`preprints/Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026/paper.pdf`: "Theorem 1.1 (Three separations). Over every field F, VF_F ⊊ VBP_F ⊊ VP_F ⊊ VNP_F." Witness: state sum on the n × n grid, circuit size n^{Ω((log n)^{1/12})}.

Lean scope (`lean/docs/379.md`): "Lean proves the three separations ... The paper's explicit n^{Ω((log n)^{1/12})} lower bound for the n×n grid remains unformalized." For HC/permanent: Lean proves more than N^C gates for every C; "The paper's stronger exp(c(log N)^2/(log log N)^2) lower bound ... remains unformalized." Lean file: `lean/OAI/Computability/VPVNP/ClassSeparation.lean`. License Apache 2.0.

### Raz
https://arxiv.org/abs/2612.06725 (v1 4 Dec 2026, v2 10 Dec 2026), Ran Raz, "Exponential Lower Bounds for Non-Commutative Circuits". Abstract: "We use techniques from OpenAI's recent breakthroughs in arithmetic circuit complexity [OAI26a, OAI26b] to prove exponential lower bounds for non-commutative arithmetic circuits, over every field, and for arithmetic circuits over free non-commutative rings." PDF p. 1: "On November 23, 2026, and November 24, 2026, Anthropic and OpenAI presented major breakthroughs in arithmetic circuit complexity [Cla26, OAI26a, OAI26b, OAI26c, OAI26d]. In particular, they proved explicit super-polynomial lower bounds for general arithmetic circuits and separated Valiant's complexity classes VP and VNP". Theorem 4 (p. 18): "Over every field F, every non-commutative circuit computing per_n(Z) or det_n(Z) has size ≥ 2^{Ω(n)}." Tool taken: Euclidean Pricing Theorem [OAI26a, Theorem 1.1], [OAI26b, Theorem 3.1]. "AI Usage: All proofs in this paper are by the author." Independent prior uses of the same OpenAI techniques cited there: Liu (26 Nov 2026), Sra (25 Nov 2026), "Hexagon preprint" numbers 2611.00994v2 and 2611.01066v1 (not arXiv).

### Independent verification status
- Formal artifacts are public for both (Apache 2.0 repos, buildable).
- Anthropic: by its own README no human has checked the proof; statement fidelity rests on reading Statement.lean (about 100 lines, Mathlib-only definitions of Computes/VP/VNP; read in this audit and it matches the paper's Theorem 1.1 and Corollary 1.2).
- OpenAI: Raz, Liu, Sra reuse the Euclidean pricing theorem in human-written proofs; this is working use by a specialist of one component, not a referee report on the separation.
- No peer-reviewed publication or named independent review group for VP ≠ VNP located. A secondary news item attaches the Impagliazzo–Paturi–Williams working group to this result; OpenAI's history.md attaches that group to the 26 Oct "Exponential Time Hypothesis is False" release, not to VP ≠ VNP.

Unverified: neither Lean project was built here (no Lean on this machine). Neither proof body was read. OpenAI's Lean statement file was not opened; scope taken from lean/docs/379.md. Raz's [OAI26a/b] are cited as "OpenAI Math Release preprint, November 24, 2026 Manuscript", matching the repo paths.
