DONE
2026-12-02 03:09 UTC (date -u).  TASK DONE (orchestrator): independent audit of p7cert's computer-assisted Theorem P7 → audit_p7.md.

## P7 audit (audit_p7.md): verdicts
**No GAP in Theorem P7 or its reduction.**

**Certified by two independent implementations** at r₀ ∈ {0.3914, 0.388, 0.386, 0.385}:
- p7cert_fixed.c: p7cert.c plus the audit's 3-line rounding fix. It re-certifies all 4,573 cert leaves with decisions
  identical to the record; on AWS every patch count and bound is identical too.
- simplex8's icert.c v2 (own code and formulation) certifies all 4,573 cert leaves as given, 0 splits:
  - 0.3914: 61/61 (local);
  - 0.388: 444/444, 0.386: 1347/1347, 0.385: 2721/2721 (AWS).
- Plus own exact checks of every leaf (audit_p7_indep.py), PASSED at all 4 levels: DMAX, cover by volume + disjointness
  + containment, 314 / 1979 / 5565 / 10892 leaves, 'fund' leaves, and 'r' leaves (Sylvester + Cramer).
- icert reviews: math v1 GAPS (3), fixed, v2 NO GAPS; code v1 BUGS (3), fixed, v2 CORRECT.
- Audit report reviews: draft GAPS, fixed; final GAPS (wording), fixed; re-review NO GAPS (~03:08 UTC).

**Items:**
1. Reduction (Lemmas C, E, R, S₄ domain, cover): OK.
2. Per-box bound: OK.
3. p7cert.c arithmetic: GAP, minor and implementation-level, closed.
   - Two rounding slips: line 206 (lip product, ≤ 1.3·10⁻⁷ of the margin) and line 150 (Θ_min).
   - One unchecked exactness assumption: ∂E/∂s·T products, subnormal case.
   - Fixed in p7audit/p7cert_fixed.c and replayed (see above).
4. Independence: REWORD. p7cert's "independently re-verified" means a replay of the same code. Independence is now
   supplied by the audit (icert.c + audit_p7_indep.py).
5. Falsifier: OK, exact (audit_p7_falsifier.py).
   - PROVED: P7(r₀) fails for 3/8 < r₀ ≤ 0.3807, so the threshold inf{r₀ : P7(r₀)} lies in [0.3807, 0.385].
   - "Fails below r* = 0.3830014" is numerical.
6. **P7(0.384): NOT certified.** p7cert's run was unfinished at 01:50 UTC (135k nodes, frontier 13.7k).
   **The n = 4 strip 0.384 < r < 0.385 is open.** Closing it needs a verified P7(0.384) (exact leaf checks + icert via
   p7audit/aws_icert.sh on its leaves) or a proved extension of the lower band to 0.385.

**Drop-in wording** (audit_p7.md §7):
- TREE/R070: "P7(r₀), r₀ ∈ {0.3914, 0.388, 0.386, 0.385}: certified by two independent implementations (p7cert_fixed.c;
  simplex8 icert.c + exact cover checks). P7(0.384): not certified."
- NOGO: "P7(r₀) fails for 3/8 < r₀ ≤ 0.3807 (exact 7-point falsifier); numerically for 3/8 < r < 0.3830014."
- p7cert: apply the 3-line fix before the 0.384 verify.

**Numerical sanity, no violations:**
- p7cert patch bounds at 852 + 720 sampled points;
- direct cell diameters at 97 sampled admissible configurations, max 0.9595 at 0.385;
- Φ evaluator reproduces √(3 − √5) to 5·10⁻¹¹.

**Files** (all in Borsuk/agents/simplex8/):
- audit_p7.md;
- p7audit/icert.c and icert_note.md;
- p7audit_icert.py, audit_p7_indep.py, audit_p7_falsifier.py, audit_p7_probe.py, audit_p7_sample.py;
- p7audit_patch.py (writes p7cert_fixed.c), p7audit_replay.py, p7audit_rnbound.py, p7audit_smoke.py, p7audit_collect.py;
- p7audit/aws_icert.sh and aws_p7fix.sh;
- AWS outputs in aws/icert2/ and aws/p7fix/. Leaves: p7cert's files (hashes in audit_p7.md §8).
- audit.md §6 now points to audit_p7.md.

**Next:** none. When P7(0.384) finishes, run audit_p7_indep.py on its leaves, then aws_icert.sh with R=0.384 (≈ 1 h on
AWS).

## Audit (audit.md) — verdicts
**No GAP** in any audited proof.  REWORDs:

**n8 Lemma T, T1, T2 — OK** (all steps re-derived).
- **NOGO l.32 — REWORD (critical).**  "topological lower bounds of compact sets in R^d are <= d + 1" is false as
  worded.  OpenAI Thm 1.1 is a topological bound b >= 11 = d + 2 in R^9.  Lemma T caps only index bounds (strict excess);
  it allows the equality case ind M = d, which is exactly where OpenAI gets its extra part.
- **TREE Q7 / R070 — REWORD.**  "a disproof needs an equality-case or counting argument" is not proved: no
  classification of methods exists.  Lemma T does not touch SAT/DRAT finite certificates, gadgets, or non-index
  invariants.
- **n8 T3 — REWORD.**  "10 parts in R^8 need ind M = 8 exactly" holds only for one-step index + equality arguments.
- **Auditor extension.**  Lemma T also caps the ε-thickened relation, so lim_{ε→0} ind M_ε(X) + 1 <= d + 1.

**graph Theorem A_α — OK.**  "χ <= pos(J − D)" (ledger) needs 2 interlacing lines added to the note.

**graph Lemma V — OK.**
- **NEW Lemma V+ — PROVED** (fresh reviewer 2026-12-02: NO GAPS).  For every finite X in R^d with diameter 1 and
  squared circumradius r, Lovász ϑ(Ḡ) and every Hoffman ratio with edge weights of any sign are <= 1/(1 − 2r) <= d + 1.
- Sharp: regular simplex, pentagon.  Numerical check: thetacheck.py, 23 configurations.
- So ϑ/eigenvalue certificates can never prove a Borsuk counterexample.  This corrects my first audit draft, which the
  audit reviewer caught.
- Novelty scout: exact statement NOT FOUND (closest framework arXiv:0801.1059).

**sph Theorems B, B″, V — OK** (all lemmas re-derived; B″ reaches 114.0948°).  NOGO l.31 must say FINITE.  Tri120 is
still pending, but B, B″ and V do not use it.

**cex4 B1–B6 — OK.**
- B1 and B5 depend on unchecked [lit] constants.
- The name clashes (Lemma V/T/S/F) need agent prefixes.
- The B4 wording should say "no fractional / independence-ratio certificate", not "no counting".

**Self-audit.**  R070's "1.0176 for n = 9" should read "> 1: an explicit pair at 1.0176; the maximum is numerical".

**Extra (light audit of p7cert).**
- P7 reduction lemmas C, E, R, D, L re-derived: OK.
- The 61 certified leaves are re-run by the same p7cert.c, so they rest on a single implementation; the Lean checker
  would make them independent.
- Lemma REG identities re-verified with my own sympy script (audit_reg_check.py): OK.  This independently confirms
  Theorem A(4).

Exact replacement NOGO/TREE wording for every item is in audit.md.

## Summary
The regular simplex is exactly critical in R^8, and it is a barrier in every dimension 3..8: a set of diameter D
that contains n+1 points pairwise at distance D always splits into n+1 parts.

## Claims
- **Theorem A(n), n = 3..7 — PROVED.** Inside Omega_n = ⋂_j B(v_j,1) (unit regular simplex), every closed Voronoi cell
  of a vertex has diameter < 1.
  Proof: reduction to a 4-variable inequality (transport bound + integer box bound), then an exact rational branch and bound.
  Reviewer 2026-12-01 23:13 UTC: no substantive gaps.  Code reviewer: CORRECT.
- **Theorem A(8) — PROVED.**
  - Every closed cell has diameter exactly 1.
  - Its unit pairs are exactly (x_S, x_T) with |S| = |T| = 5 and S ∩ T = {cell}, where λ_S = 1/3 on S and -1/6 off S.
  - Proof: the same reduction; the branch and bound runs outside the box |d|_inf <= 1/32, and an exact LP certificate
    covers that box (Φ <= -3|d|_inf).  Same reviews.
- **Theorem B (barrier), 3 <= n <= 8 — PROVED.**
  - Statement: every bounded K ⊂ R^n with diam K = 1 that contains a unit regular simplex splits into n+1 parts of
    diameter < 1.  Equivalently, Borsuk holds for every set attaining equality in Jung's theorem.
  - n <= 7: the parts are K ∩ (cells).
  - n = 8:
    - Tie-break: x_S goes to cell f(S) = min{j ∈ S : j+1 mod 9 ∉ S}, a cyclic run-end, which separates every conflicting pair.
    - Sharpness Lemma B: exact multipliers 3/10 and 1/10, normals of rank 8.
    - Closed parts with K-dependent radii.
  - Reviewer: no substantive gaps.  Novelty scout: NOT FOUND (closest: arXiv:2308.03889, finite sets in R^3).
- **Corollary C — PROVED.**  Every diameter-1 X ⊂ ⋂_j B(v_j,1) of some unit regular n-simplex splits into n+1 parts (n <= 8).
  So every diameter-1 subset of the brief's integer pools (code/an_pool.py) is 9-colourable, and those pools are dead.
  Jung's theorem is not needed, because ⋂_j B(v_j,1) ⊂ B(c, R_n).  Reviewer: no gaps.
- **Corollary D — PROVED.**  Suppose X contains a regular simplex V of edge D with m vertices.
  - If some completion to a regular n-simplex has all added vertices within D of X, then X is fine.
  - m = n: X on one closed side of aff V is fine.  Hence counterexamples straddle the hyperplane of every K_n they contain.
  - m = n-1: X is fine if its projection lies in a wedge of angle arccos(1/n).
  - Reviewer: no gaps.
- **R^9, goal 3 — numerical / structural, no proof.**  No counterexample mechanism found; details in notes/r9.md.
  - The cell diameter is > 1: an explicit 6+5 pair at 1.0176 (exact two-level points); that this is the maximum is numerical.
  - The bad set is a connected 6–5 network with codimension-1 partner sets.
  - The coarse Hall model (one colour per critical neighbourhood) is SAT-colourable up to neighbourhood radius 0.03 and not
    at 0.05.
  - Linear tilted partitions fail already in R^8 (diameter 1.007–1.020).
- **Beyond K_{n+1}, goal 4 — numerical frontier.**  Details in notes/beyond.md.
  - In the K_8 straddling case, Voronoi cells can contain unit pairs.
  - The split rule's cross pairs reach 1.093 (n = 4) and 1.118 (n = 8).
  - Near-Jung contact simplices in R^8 (1% perturbation) give cells of diameter 1.03–1.06.
  - In R^4 the axis example V ∪ {(c, ±1/2)} is not inscribable in a unit Reuleaux simplex (0.066), but the robust
    version (balls of radius 1+η, η_4 ≈ 0.06 numerically) would cover it.

## Files (Borsuk/agents/simplex8/)
- `audit.md` — the audit: a verdict table, the re-derivations, and exact replacement NOGO/TREE wording.
  Scripts: `thetacheck.py` (Lemma V+ numerics), `audit_reg_check.py` (Lemma REG identities).
- `proof.md` — statements and full proofs (Theorems A and B, Lemma B, tie-break, Corollaries C and D).
- `notes/reduction.md` — derivation of the reduction.
- `notes/r9.md` — R^9 (goal 3).
- `notes/beyond.md` — goal 4.
- `run_certs.sh` — reproduces every certificate, fail-closed, < 1 min, exit 0.  It runs:
  - `cert_phi.py` — exact branch and bound.  Boxes: n = 3..7: 357 / 781 / 1,741 / 3,877 / 9,491; n = 8: 36,833.
    Sanity: it fails for n = 9, as it must.
  - `cert_local8.py` — exact local certificate at p* for n = 8.
  - `cert_sharp8.py` — Lemma B multipliers.
- Numerics: cellmax2.py, tilt.py, bad9.py, path9.py, path9b.py, twolevel.py, hall9.py, k8hard.py, kn_split.py,
  nearjung.py, eta.py, inscribe.py, inscribe_search.py.

## Suggested TREE lines
- n = 4–8, new row, dead by proof (do NOT call it Q7: that id is the index ceiling): "Regular simplex: sets whose diameter graph contains K_{n+1} (regular simplex of edge D, i.e. Jung
  equality) — every such set splits into n+1 parts (Theorem B, agents/simplex8/proof.md).  R^8 cells are exactly
  critical, resolved by the cyclic run-end tie-break."
- n = 4, new node: "D17: diameter graphs containing K_4.  The one-sided case is proved (Corollary D); the straddling case is
  open.  Route: an η-robust Theorem A(4) plus η-inscribability (worst example found 0.066 < 0.12).  A proof would make
  counterexamples in R^4 K_4-free."

## Suggested NOGO lines (Proved)
- "K_{n+1} / Jung-extremal sets (n = 3..8): every set of diameter D containing n+1 points pairwise at distance D splits
  into n+1 parts.  Hence a counterexample in R^n, n <= 8, has diameter-graph clique number <= n.  Theorem B, with exact
  certificates in agents/simplex8 (cert_phi, cert_local8, cert_sharp8) and reviewers on 2026-12-01."
- "Completion criterion: diameter-D subsets of ⋂_j B(v_j, D) for a regular simplex of edge D split into n+1 parts
  (n <= 8).  The integer pools Σm = d, |m - d e_i|^2 <= 2d^2 are therefore dead (Corollary C)."
- "K_n one-sided: a set containing a regular (n-1)-simplex of edge D and lying on one closed side of its hyperplane splits
  into n+1 parts (n <= 8) (Corollary D)."
- Budget-exhausted / parked: "R^9 simplex mechanism: no obstruction found (coarse Hall model colourable to radius 0.03);
  trigger: a list-colouring obstruction on the 6–5 network."
