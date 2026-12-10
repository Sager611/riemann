# Audit of Theorem P7 (agent a research track), computer part included

Auditor: simplex8, 2026-12-02. Brief: review, ~00:45 UTC.

**Scope.** Five items:
1. reduction;
2. per-box bound;
3. interval arithmetic;
4. independence of the reruns;
5. the exact falsifier.

**Read in full** (Borsuk/agents/p7cert/):
- P7_note.md, p7cert.c (sha256 6b7293105d973440…), p7drive.py, verify_p7.py, aws_drv.sh, aws_verify.sh;
- leaf files drv_0.3914.jsonl and aws/drv_0.38{8,6,5}.jsonl, with their .out files;
- remote verify outputs;
- falsifier.py, falsifier_points.json.

**Own code.** Borsuk/agents/simplex8/:
- audit_p7_*.py, p7audit_*.py;
- p7audit/icert.c (independent certifier) with its note p7audit/icert_note.md.

**Verdicts.**
- OK: statement and proof (or code) agree.
- REWORD: sound, but the stated wording claims more than is shown.
- GAP: a step fails.

## Summary
**No GAP in the theorem or its reduction.** At r₀ ∈ {0.3914, 0.388, 0.386, 0.385}, Theorem P7 is **certified by two
independent implementations**:
- p7cert's p7cert.c, with the audit's 3-line fix (the fixed build re-certifies all 4,573 cert leaves);
- the audit's own icert.c, together with own exact checks of the whole leaf cover.

Details:
- The reduction lemmas re-derive. The per-box bound is sound.
- p7cert.c has two rounding slips and one unchecked exactness assumption: a minor implementation GAP.
  - Slip 1 is ≤ 1.3·10⁻⁷ of the smallest margin.
  - A 3-line fix is provided, and the fixed build re-certifies every leaf.
- p7cert's "independently re-verified" means only a replay of the same code, hence REWORD. The independent verification
  is now supplied by this audit.
- The falsifier is exact. It shows P7(r₀) is false for every 3/8 < r₀ ≤ 0.3807.
- **P7(0.384) is not certified yet.** p7cert's 0.384 run was still running at 01:50 UTC, with frontier 13.7k nodes.
- **So r ∈ (0.384, 0.385) is uncovered** until P7(0.384) is completed and verified (see §6).

| # | item | verdict |
|---|---|---|
| 1 | reduction from all K to the box [0, DMAX]¹⁰: Lemma C (contacts), Lemma E (edges), Lemma R (pruning), S₄ fundamental domain, completeness of the leaf cover | OK |
| 2 | per-box bound: Lemma D dual bound, diameter duality, Lemma L, Q/L/V candidates, combine (tangent plane, Taylor, Lipschitz), direction cover | OK |
| 3 | interval arithmetic in p7cert.c | GAP (minor, implementation; closed): 2 slips (round-to-nearest used as a bound) and 1 unchecked exactness assumption (EK·T exact unless subnormal). 3-line fix in p7audit/p7cert_fixed.c; fixed build re-certifies all 4,573 cert leaves, with decisions identical to the record |
| 4 | are the reruns independent? | REWORD: no, they are replays. Now independently re-certified by icert.c: every cert leaf of 0.3914, 0.388, 0.386 and 0.385 (4,573/4,573, 0 splits) |
| 5 | exact falsifier at r = 3807/10000 | OK (own exact checker). REWORD: it proves failure only for 3/8 < r₀ ≤ 0.3807; "fails below r* = 0.3830014" is numerical |
| 6 | level status | 0.3914, 0.388, 0.386, 0.385 complete; 0.384 unfinished, so (0.384, 0.385) is open for n = 4 |

---

## 1. Reduction (OK)

**Lemma C (contacts).**
- For compact K, the centre o of the smallest enclosing ball lies in conv(K ∩ ∂B).
- Carathéodory gives at most 5 contacts with o in their hull.
- If o were in the hull of at most 4 contacts, those contacts would have smallest enclosing radius √r (o is in their
  hull and they lie on the sphere). Jung's theorem in their ≤ 3-dimensional hull would then give r ≤ 3/8.
- So for r > 3/8, any 5 contacts with o in their hull are affinely independent and have λ > 0.

**Lemma E (edges).**
- r = Σλ_aλ_bq_ab ≤ g(λ) = (1 − Σλ²)/2 − dλ_aλ_b. On the simplex, g has Hessian eigenvalues −1 and −1 ± d with d < 1, so
  it is strictly concave.
- At its maximiser, λ_a = λ_b = 1/(5 + 3d) and the others are (1 + d)/(5 + 3d), giving (2 + d)/(5 + 3d).
- Hence s_ab ≤ d_max(r₀) = (2 − 5r₀)/(3r₀ − 1).
- DMAX ≥ d_max is checked exactly. For example, 0.4838714599609375 ≥ 0.4838709677… at 0.385, and 0.4430379867553711 ≥
  0.4430379746… at 0.386.
- s ≥ 0 because q ≤ 1.

**Lemma R (pruning).**
- r = max_{μ∈Δ}Σμ_aμ_bq_ab (variance identity; attained at μ = λ).
- This is monotone in q for μ ≥ 0, so over a box it is at most its value at q′ = 1 − s_lo.
- On μ = e₅ + Vy, the form is ½(2bᵀy − yᵀNy) with N = −VᵀQ′V. If N ≻ 0, its maximum over all y is bᵀN⁻¹b/2.
- This does not need q′ to be a Euclidean distance matrix: only N ≻ 0 is used.
- Pruning (exact rationals) requires N ≻ 0 and bᵀN⁻¹b/2 < r₀, strictly.

**S₄ fundamental domain.** F = {s₄ ≥ s₅…s₉, s₀ ≥ s₁, s₂ ≥ s₃}, 0-based pair indices, label 0 = cell.
- To bring a configuration into F, relabel the pairs:
  - send the largest inner pair to {1, 2};
  - apply (1 2) if needed;
  - apply (3 4) if needed.
  Neither transposition moves s₄ or the inner multiset.
- K′₀ and admissibility are invariant under relabelling, and S₅ moves any cell to label 0.
- 'fund' leaves violate a defining inequality strictly on the whole box, so they miss F.

**Cover.**
- p7cert's verify reconstructs the midpoint tree.
- My check (audit_p7_indep.py) uses a different algorithm, with exact integers ×2⁷⁰:
  - leaves lie inside the root [0, DMAX]¹⁰;
  - their interiors are pairwise disjoint;
  - their total volume equals the root volume.
  A finite union of closed boxes is closed. So an uncovered point of the root would have a relative neighbourhood in
  the root, of positive measure, that is uncovered. Hence the leaves cover the root.
- 'r' leaves are checked by Sylvester minors plus Cramer (p7cert uses LDLᵀ).

**Theorem hypotheses to state explicitly** (REWORD-level, not gaps):
- K compact (for bounded K, use the closure);
- r = squared radius of the smallest enclosing ball, r ≥ r₀ > 3/8;
- "the contacts" = any 5 contacts as in Lemma C;
- ties go to the smallest index (any rule works, since K ∩ C_i ⊆ K′_i).

**Driver note.** p7drive pairs certifier output with boxes via zip. A crashed chunk would drop boxes silently, so the
cover check is load-bearing. It passes at all four levels, with both p7cert's verify and mine.

## 2. Per-box bound (OK)
This section is a checklist. The full formulas are in P7_note §3–5 and p7cert.c. p7cert's reviewer found NO GAPS in them
(00:03 UTC), and I re-derived each item. The theorem no longer rests on this section alone: icert.c (§4) re-certifies every
leaf with its own formulation, which was reviewed separately (math NO GAPS, code CORRECT).

Re-derived:
- a_j = ⟨x − o, p₁ − p_j⟩ and |x − y| = ‖a_x − a_y‖_{E⁻¹}.
- Lemma D: max_γ L = wᵀEw/(4Θ) + ⟨w, ε⟩/2 + Θ for any ν, θ ≥ 0 and Θ > 0. Heuristic multipliers cannot break
  soundness.
- Lemma L: ‖a‖_{E⁻¹} = |x − o| ≤ √(1 − r).
- Q candidate: ν_j⁰ ≥ Σ_i|T_ji|σ is checked.
- L candidate.
- V candidate: G = Θκ + ⟨Rd, ε/2 − Eg⟩ + |Rd|²_E/(4Θ), with Θ_min > 0 checked; empty S gives μ = −d ≥ 0.
- combine: convexity of the norm; Taylor bound with n_min^{3/2} below; Σ|C|σ²; Lipschitz term.
- Direction cover: ‖LᵀT − I‖_F < ½; 64 facet patches; children tile; accept iff bound < −10⁻¹²; NaN → reject.

## 3. Interval arithmetic in p7cert.c (GAP, minor and closed: 2 slips + 1 unchecked exactness assumption)
**Correct.**
- Each operation is round-to-nearest followed by one nextafter step outward.
- Exact inputs: free parameters, T, box centres, and products by 2 or by ε-derivatives ÷ 2.
- Products ∂E/∂s·T (lines 120, 190) are wrapped as exact. That holds only if no product is a subnormal. Nothing in the
  code checks this, which is the **unchecked assumption**. Audit fix 3 rejects any box with a nonzero |T_ij| < 2⁻¹⁰⁰⁰.
- Box endpoints are repr() of dyadic doubles and round-trip exactly.
- Half-widths are rounded up.
- FMA contraction only affects heuristic code. My clang -ffp-contract=off build reproduces all 61 decisions at 0.3914.
  Patch counts agree on 60/61 boxes and worst values on 12/61, which is heuristic floating-point noise. The flags of
  the recorded local build are not recorded; clang's default contracts to FMA on arm64.
- Builds: gcc -O2 on x86-64 (remote) and clang (local). Neither uses fast-math.

**Slip 1** (line 206, lip block). mk(Td·EK·Td) wraps a round-to-nearest product of two non-exact doubles as if exact.

**Slip 2** (line 150, V candidate). Θ_min = Th0.lo − dTh is computed round-to-nearest and then used as a lower bound.

**Effect** (p7audit_rnbound.py).
- Error ≤ Rx·σ·δnd/(2√nd), with δnd ≤ 9·Σh·16·max|T|²·2⁻⁵³ and max|T| ≤ 1.49.
- Error divided by the smallest accepted margin:

| level | error / margin | note |
|---|---|---|
| 0.3914 | 3.2·10⁻⁸ | |
| 0.388 | 1.2·10⁻⁷ | |
| 0.386 | 1.3·10⁻⁷ | |
| 0.385 | 1.3·10⁻⁷ | |
| 0.384 | 4.4·10⁻⁶ | partial leaves; rerun on the final ones |

- Slip 2 is a relative change of at most 2⁻⁵³ in Θ_min (so in the term divided by it). I did not bound it against the
  margins; the fixed build settles it instead.

**Fix and replay.** p7audit_patch.py writes p7audit/p7cert_fixed.c with fixes 1–3 (outward product, outward Θ_min, T
guard). Replays of every cert leaf with the fixed build are in the table below.

| r₀ | certified | decisions vs record | all fields (decision, patches, worst) vs record | worst bound | platform |
|---|---|---|---|---|---|
| 0.3914 | 61/61 | identical | 12/61 identical (heuristic floating-point noise; recorded build flags unknown) | −4.6·10⁻⁷ |  arm64, clang -ffp-contract=off |
| 0.388 | 444/444 | identical | identical | −5.1·10⁻⁸ | remote x86-64, gcc 11.5 |
| 0.386 | 1,347/1,347 | identical | identical | −5.7·10⁻⁸ | remote |
| 0.385 | 2,721/2,721 | identical | identical | −4.4·10⁻⁸ | remote |

The fixes did not change any decision. On remote they did not change a single patch count or bound. The certification by
icert does not depend on p7cert.c.

**Provenance.** The recorded 0.3914 verify (23:55 UTC) predates the 00:14 UTC source change (Rx from the double below r₀;
effect ≤ 10⁻¹⁶). My replays and icert use the current inputs.

## 4. Independence (REWORD; independent verification supplied)
**What p7cert's verify does.**
- Steps 1–4 are exact checks, written by the same agent.
- Step 5 re-runs the same certifier, also on remote (same source, gcc). That shows reproducibility, not correctness.

**Independent verification by this audit.**

**(a) Exact parts.** audit_p7_indep.py: own code, different algorithms. All levels PASSED:

| r₀ | leaves | DMAX | cover (volume + disjoint) | fund | r (Sylvester + Cramer) |
|---|---|---|---|---|---|
| 0.3914 | 314 | OK | OK | 17 OK | 236 OK |
| 0.388 | 1,979 | OK | OK | 160 OK | 1,375 OK |
| 0.386 | 5,565 | OK | OK | 366 OK | 3,852 OK |
| 0.385 | 10,892 | OK | OK | 629 OK | 7,542 OK |

**(b) Cert leaves: icert.c.** Own code, own formulation (p7audit/icert_note.md):
- γ-coordinates;
- the bound max L = L(g) + rᵀEr/(4Θ) for any g;
- own vertex candidate, with interval residual;
- new positive-part candidate h ≤ Rx·Σd_j⁺;
- line below the chord of √ instead of a Taylor bound;
- Jacobi T = E^{−1/2};
- own outward-rounded intervals.

Reviews:
- math: v1 GAPS (3), fixed; v2 NO GAPS;
- code: v1 BUGS (3), fixed; v2 CORRECT.

Each p7cert cert leaf is certified as is, with budget 3·10⁶ patches, minsig 2⁻¹¹ and up to 3 box splits (never used).
icert v2 results:

| r₀ | cert leaves | icert-certified | splits | patches (icert / p7cert) | worst bound | platform |
|---|---|---|---|---|---|---|
| 0.3914 | 61 | 61 | 0 | 1.37·10⁶ / 1.04·10⁶ | −1.5·10⁻⁶ |  arm64, clang |
| 0.388 | 444 | 444 | 0 | 7.89·10⁶ / 5.95·10⁶ | −5.1·10⁻⁷ | remote x86-64, gcc 11.5 |
| 0.386 | 1,347 | 1,347 | 0 | 1.66·10⁷ / 1.35·10⁷ | −2.5·10⁻⁷ | remote |
| 0.385 | 2,721 | 2,721 | 0 | 2.97·10⁷ / 2.47·10⁷ | −5.1·10⁻⁸ | remote |

v1 (before the review fixes) gave the same results and the same patch counts at 0.3914, 0.388 and 0.386; its 0.385 run
was stopped. All numbers above are v2.

**Smoke test** (p7audit_smoke.py; tiny boxes; icert and p7cert agree):
- rejected: the extremal family at r = 0.38278 and 0.38296 (cell diameter > 1, numerically), and the exact falsifier
  (= 1, exact);
- certified: at r = 0.38305 and 0.38345;
- consistent with the numerical r* = 0.3830014. Rejection by a certifier is not a proof that the diameter is ≥ 1.

**(c) Numerical sanity, own geometry and solvers.**
- audit_p7_probe.py: p7cert patch bounds tested at sampled points (p7probe dumps accepted patches). No violation:
  - 0.3914: 852 points in 281 patches, max Φ − b = −0.11;
  - 0.385: 720 points in 209 patches, max Φ − b = −0.079.
  - Φ evaluator self-test: diam K′ = √(3 − √5) at regular contacts to 5·10⁻¹¹.
- audit_p7_sample.py: direct cell diameters (multistart SLSQP) at sampled admissible configurations of cert leaves.
  - 0.3914: 40 configurations, max diameter 0.9045.
  - 0.385: 57 configurations, max diameter 0.9595.
  - None ≥ 1; Φ ≤ the leaf's worst bound always.

**Wording.** Replace "CERTIFIED (remote, independently re-verified)" with "certified: p7cert.c with the audit's 3-line fix
(p7audit/p7cert_fixed.c; the unfixed p7cert.c gives the same decisions), plus an independent re-certification of every
leaf by simplex8 (icert.c + audit_p7_indep.py)".

## 5. Falsifier at r = 3807/10000 (OK; REWORD)
My exact checker (audit_p7_falsifier.py, Fractions) checks:
- 5 contacts on |p|² = 3807/10000;
- affinely independent, with 0 = Σλ_ap_a and λ > 0 (min 0.1445, own solve, equal to the JSON);
- 21 squared distances ≤ 1, with |x − y|² = 1 exactly and no other unit pair;
- |x|²/r = 0.7605 and |y|²/r = 0.6938, strictly inside, so B(0, √r) is the smallest enclosing ball and the contacts are
  exactly the five p's;
- x and y lie in the closed cell of p₁ (slacks 6.0·10⁻⁴ and 1.37·10⁻²).

**Proved:** P7(r₀) is false for every 3/8 < r₀ ≤ 0.3807. x and y have positive slack, so they lie in cell 1 under any
tie rule. With §4, the threshold inf{r₀ : P7(r₀)} lies in [0.3807, 0.385].

**Numerical only:** "cells fail for all 3/8 < r < r* = 0.3830014", which rests on the family computation. The smoke test
is consistent with it: rejected at 0.38296, certified at 0.38305 (tiny boxes).

The falsifier refutes the full-range nearest-contact partition claim (P7 for r₀ ≤ 0.3807), not Borsuk's conjecture: the
7-point set is trivially 5-colourable.

## 6. Status of the levels (03:06 UTC)

| r₀ | leaves fund / r / cert | p7cert verify (replay, unfixed) | fixed p7cert replay | own exact checks | icert v2 | status |
|---|---|---|---|---|---|---|
| 0.3914 | 17 / 236 / 61 | passed (local, pre-fix source) | 61/61 | passed | 61/61 | certified, 2 implementations |
| 0.388 | 160 / 1,375 / 444 | passed (remote) | 444/444 | passed | 444/444 | certified, 2 implementations |
| 0.386 | 366 / 3,852 / 1,347 | passed (remote) | 1,347/1,347 | passed | 1,347/1,347 | certified, 2 implementations |
| 0.385 | 629 / 7,542 / 2,721 | passed (remote, 01:07 UTC) | 2,721/2,721 | passed | 2,721/2,721 | certified, 2 implementations |
| 0.384 | running: 135,213 nodes, 13,194 cert at 01:50 UTC | — | — | — | — | not certified |

At all four levels, both the independent certification (own exact checks plus icert) and the fixed p7cert replay are
complete.

**Consequence for n = 4.** The crux/cex4 split uses the band [0.3, 0.384] and regime R5 = (3/8, 0.384]. P7 now covers
r ≥ 0.385. The strip 0.384 < r < 0.385 is covered by neither. Closing it needs either:
- a successful and fully verified P7(0.384) certificate: exact leaf checks (audit_p7_indep.py) plus independent
  re-certification (aws_icert.sh on its leaves); or
- a proved extension of the lower band to 0.385.
Finishing the run alone is not enough.

## 7. Drop-in wording
- **TREE / R070.** "P7(r₀) for r₀ ∈ {0.3914, 0.388, 0.386, 0.385}: certified by two independent implementations:
  p7cert_fixed.c (p7cert.c + the audit's 3-line rounding fix) and simplex8's icert.c + exact cover checks
  (audit_p7.md). P7(0.384): not certified (run unfinished)."
- **NOGO.** "P7(r₀) fails for 3/8 < r₀ ≤ 0.3807, by an exact 7-point falsifier at r = 0.3807. Family computations
  numerically suggest failure throughout 3/8 < r < 0.3830014."
- **p7cert.c.** Apply the 3-line fix (p7audit/p7cert_fixed.c) before the 0.384 verify.
- **Remaining trust base.**
  - Shared by both certifiers: the reduction lemmas (reviewed twice); IEEE binary64 with correctly rounded
    + − × ÷ √ and nextafter; compilers and the C library; JSON leaf parsing.
  - Per implementation: its per-box mathematics and its code.
  - Exact parts: the exact leaf-checking code (verify_p7.py; audit_p7_indep.py) and its rational-arithmetic runtime
    (Python Fractions).
  - Two independent implementations reduce the risk of a shared error; they do not remove these dependencies.
  - An exact certificate checked by a proof kernel (P7_note §6) could replace trust in these numerical implementations
    with trust in the formalization and the kernel.

## 8. Reproduce (from the repo root; numpy/scipy via uv)
```
B=Borsuk/agents/simplex8; L=Borsuk/agents/p7cert/aws   # 0.3914: Borsuk/agents/p7cert/drv_0.3914.jsonl
cc -O2 -ffp-contract=off -o $B/p7audit/icert $B/p7audit/icert.c -lm
$B/p7audit/icert < $B/p7audit/smoke_icert.in                                  # smoke test (p7audit_smoke.py writes the input)
python3 $B/p7audit_icert.py R0 $L/drv_R0.jsonl OUT.jsonl 1 0                   # icert on every cert leaf (remote: [local file])
uv run --no-project --with numpy python $B/audit_p7_indep.py R0 $L/drv_R0.jsonl   # exact cover / fund / r checks
python3 $B/audit_p7_falsifier.py                                               # exact falsifier check
python3 $B/p7audit_patch.py && cc -O2 -ffp-contract=off -o $B/p7audit/p7cert_fixed $B/p7audit/p7cert_fixed.c -lm
python3 $B/p7audit_replay.py R0 $L/drv_R0.jsonl $B/p7audit/p7cert_fixed OUT.jsonl  # fixed p7cert replay (remote: [local file])
python3 $B/p7audit_collect.py                                                  # summary of all runs
```
Leaf files are p7cert's drv_0.3914.jsonl and aws/drv_0.38{8,6,5}.jsonl. The audit ran on byte-identical copies, checked
against the remote originals (sha256 prefixes):
- 0.3914: 596b5b18626ce8da
- 0.388: 745d1c132463649f
- 0.386: 4b5b771264b689fc
- 0.385: ba37d54cffb81eb5

Sources:
- icert.c sha256 245147686485622b…
- p7cert_fixed.c a9a78bc2be130833…

remote builds use gcc 11.5 -O2 -ffp-contract=off. Outputs are in aws/icert2/ and aws/p7fix/.

## 9. Review record
| what | reviewer verdict (fresh review) | UTC |
|---|---|---|
| icert method note v1 | GAPS: exact K, subnormal exactness, mask convention | ~02:00 |
| icert.c v1 | BUGS: exact K, subdivision below ulp, NaN | ~02:00 |
| icert method note v2 | NO GAPS | ~02:15 |
| icert.c v2 | CORRECT | ~02:10 |
| this report, draft | GAPS: p7cert subnormal assumption, slip 2 unquantified, smoke/NOGO wording, trust base. All addressed: fix 3 + fixed replay, rewording | ~02:19 |
| this report, final | GAPS (3 wording REWORDs: trust-base sentence, name p7cert_fixed.c, falsifier scope), fixed; re-review NO GAPS | ~03:08 |
