DONE
2026-12-04 15:33 UTC (date -u)

## Summary (jung8: near-Jung row → redirect 12:12 → K₈-straddling node, ℝ⁸)
Near Jung there is no disproof region (R8, proved). K₈-containing counterexamples must be deep on both sides of the
clique hyperplane (Theorems H/H′, proved + certified). Exact rigid two-sided pools are 9-colourable (certified). The
two-sided deep K₈ case stays open (parked; trigger below).

## Claims and status
1. **R8 — PROVED** (fresh reviewer 12:23: MINOR, no gap in R8; fixes applied). `R8.md`.
   ∃ δ₀ > 0: bounded K ⊂ ℝ⁸, diam 1, containing 9 points within δ₀ of a unit regular simplex ⇒ 9 parts (compactness +
   Theorem B + Hausdorff transfer). R8′: squared circumradius ≥ 4/9 − ε₀ ⇒ 9 parts (Jung stability Lemmas J, G).
   Corollary U: Theorem B has a uniform margin η₈ > 0; any δ₀ < η₈/4 works (explicit δ₀ ⟸ explicit η₈; dropped, 12:12).
2. **Explicit near-Jung bands n = 4..7 — certified** (`R8.md` side remark, `cert_phi_m.py n 1 2`): Theorem A(n) cells have
   |x−y|² < 1 − 1/(4N); δ₀(4..7) > 0.0095 / 0.0076 / 0.0063 / 0.0054; radius form r ≥ n/(2N) − ε, ε ≈ 3·10⁻⁵ … 4·10⁻⁶.
3. **Theorem H — PROVED + certified** (math review MINOR, fixes applied; code review CORRECT). `H.md`, `cert_H3.py`
   (exact rational B&B, 100,807 boxes, 0 failures). X ⊃ unit regular 7-simplex V, diam 1, all points at height ≥ −σ₀
   over aff V, σ₀ = 87/800 ≈ 0.109 ⇒ 9 parts. Method limit 1/8 (Theorem A(8) pair at heights 1/4, −1/8).
4. **Theorem H′ — PROVED** (review MINOR, fixes applied): enough that the points farther than 1 from the apex a+ have height
   ≥ −σ₀. Corollary: a K₈-containing counterexample has, for EACH apex a±, a point farther than 1 from it at depth > σ₀·diam
   beyond aff V. (Corollary D of simplex8: only "points on both sides".)
5. **Corollary H* — PROVED** (review NO GAPS): any X, diam 1, unit regular 8-simplex Δ, vertex a: X ⊂ ⋂_{Δ∖a} B̄(·,1) and the
   points beyond B̄(a,1) within σ₀ of the facet opposite a ⇒ 9 parts (Corollary C with one-vertex slack).
6. **K₈ falsification — certified negatives** (`sat/`, exact ℚ(√6,√21), whole unit graph 9-colourable with V precoloured,
   so no subset is a counterexample): P2LF = V + all two-level points of Δ± (1,010 points, 5,738 unit pairs); P3 = P2LF +
   two-level points of 8 symmetric rotated simplices D_k ⊃ V∖{v_k} with vertices at heights ±1/2 (4,052 points, 20,544
   unit pairs). Prediction P5 held.
7. **Barriers (fixed rules only, not to Borsuk)** (`straddle.md`, `sat/excess.py`): fold/two-cap rule exact excess pair
   |x−y|² = 5/6 + √6/12 ≈ 1.0375; deep region diameter² ≥ 58/25 − 12√6/25; single-apex Voronoi family > 1 for t < 3/4
   (numerical); region-level colour test fails for deep points (numerical).
8. **Numerical** (`num/`): no unit triangle inside one prism cell among compatible points (0.9688); H* arc completions
   cover 22/30 random minimal two-sided deep sets, 8/30 with 4 extra points; two-vertex slack and 2-vertex-replacement
   completions add nothing (0/11).

## Reproduce
`bash Borsuk/agents/jung8/run_checks.sh` (fail-closed, ~17 min, last run 15:20 UTC: ALL CHECKS PASSED).

## Suggested TREE / NOGO / LEDGER lines
- LEDGER n = 8 top row: "near-Jung: no disproof region — R8 (proved, jung8/R8.md): ∃δ₀ > 0 (r ≥ 4/9 − ε₀) ⇒ split; explicit
  δ₀ ⟸ explicit uniform margin η₈ of Theorem B (Corollary U)."
- LEDGER n = 4..7 top rows: "explicit near-Jung bands δ₀(n) > 0.0095/0.0076/0.0063/0.0054 (certified, jung8/R8.md)" (rows58).
- TREE n = 8, K₈ node: "Theorem H/H′ (proved + certified): K₈-counterexamples need, for each apex a±, a point beyond that
  apex's unit sphere at depth > 87/800 on the far side; Corollary H* = one-vertex-slack Corollary C (any X). Residual:
  two-sided deep K₈ sets — parked."
- NOGO (proved): "Near-Jung n = 8: sets with 9 points within δ₀ of a unit regular simplex split (R8, δ₀ non-explicit)."
- NOGO (proved): "Shallow K₈-straddling n = 8: points beyond one apex's sphere within 0.10875 of aff V ⇒ split (Theorem H′)."
- NOGO (certified, searched none found): "Rigid two-level pools of Δ± and 8 symmetric rotated simplices (P2LF 1,010, P3 4,052
  exact points): all subsets 9-colourable."
- NOGO (barrier to fixed rules only): "Fold/two-cap and single-apex fixed partitions for K₈-straddling sets fail
  (excess 5/6 + √6/12)."
- Parked trigger: a two-sided rule (or a multi-vertex-slack Lemma H that covers the uncovered sets of num/hstar.py), or an
  exact rigid pool whose whole unit graph is not 9-colourable (then CEGAR: sat/cegar9.py).

## Files (Borsuk/agents/jung8/)
STATUS.md, BRIEF.md, R8.md, H.md, straddle.md, run_checks.sh, cert_phi_m.py, cert_H3.py (cert_H.py, cert_H2.py superseded),
sat/ (q6.py, qk.py, pool.py, poolF.py, pool3.py, fullcol.py, prune.py, cegar9.py, excess.py, closure.py, slim.py, *.json),
num/ (deep, band, prism, apext, cap, halfprism, bandext, scanH, scanH2, incell, dd, deepcol, hstar, hstar2, hstar3 .py).
