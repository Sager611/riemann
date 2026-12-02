WORKING
2026-12-02 15:32 UTC (date -u)
Node: P2 — infinite singular closures (orchestrator, after review 2026-12-02_1218). File: SINGULAR.md (reviews review_singular_1–5.md).

VERDICT: infinite singular closures are not an independent obligation for n = 4. Any proof of a row — finite sets with a uniform position
margin (compactness principle), finite saturated sets with a uniform NORMAL margin (Theorem NFR), or a per-body margin-free splitting
(Theorem NM) — covers bodies with arbitrary singular closures. SR/FS matter only for margin-free finite results, which cannot transfer by
colour count (Remark E1, 3 vs 5). Suggested TREE P2 status: "reduced to the uniform margin of each row (normal4 SINGULAR.md NM/NFR)".

PROVED (fresh reviewers, all NO GAPS after repairs):
- NM: ε(K) := best angular separation of a closed 5-tuple fitting the cells of K. ε(K) > 0 ⟺ K splits; ε lower semicontinuous; on a compact
  row: all bodies split ⟺ inf ε > 0. ε(K) ≥ α − 2ρ_max(K), α = arccos(2/3) = 48.19°.
- NFR: uniform normal margin on η-saturated finite crux sets (pessimistic cells L_X) ⟹ the row (equivalent on extendible sets).
- QN (δ-cell fitting ⟺ position margin, two scales), UM-NC, SR-E (FS for infinite V̄ with a finite diametral core), Lemma FP (full cells:
  Σσ ≤ π²), Lemma NB (uniform fat-cell content via the normal bundle), K6 bound (ε-conflict graphs have ω ≤ 5 for ε < 19.47°), E1 facts.
- FPN: one FIXED colouring of Ω₃ whose monochromatic pairs (≤ 1 apart) have ε-separated pair-lenses ⟹ Open3 at r = 1/3; finite-subset
  property (de Bruijn–Erdős); not blocked by the certified band barrier; on the circumsphere it is the thin band [2R sin(60° − ε/2), 1].

NUMERICAL (normal margins, SLSQP angles; position margins of the same sets in brackets):
- Adapted colourings have ≈ 45–58° of normal room on every hard set: tstar_r333 50.8° [T ≥ 0.9028 certified], C15* 53.6°, lemmaX435 ≥ 60°,
  crux3's Open4 sets 50.8–58.0° (lift_neardeg_0903 52.9° [T ≥ 0.90297 certified]), E1 nets 55.8°.
- Adversary (P-NM2, ≥ 30°): HOLDS barely — sparse 6-point K6 sets 30.8°; saturating them gives 48.9–54.1°. Saturated adversary (P-NM3,
  ≥ 40°): holding (44.50° final s42; s44 46.5° running). Dense limit (tstar15 completions η 0.25 → 0.09): 45.25 → 47.58°, rising toward α.
- FPN (P-FPN): no verified obstruction at 1°, 2°, 4° (superset 'UNSAT's at 2°/4° refuted by verified angles; 1° chains at 5,043 points).
For the orchestrator: the normal formulation has ≈ 45° of room where position margins have ≤ 0.097. A rule achieving a uniform normal margin
on saturated sets would settle Open3 via NFR; candidates are rotation rules (parked U-rule; open3b's CF0 read in normal space — CF0 colours
circumsphere points by the simplex cell of ŷ). Reopening U / handing NFR to open3b is the orchestrator's call (directive 12:18).
NEW (2026-12-02 15:38 UTC) FPN* (refined, SINGULAR.md §8): in a body, ε-close cells force |y − z| ≥ 1 − 2 sin(ε/2) (Lemma L1), so only ALIGNED pairs
inside the band [1 − 2 sin(ε/2), 1] matter: FPN*(ε) is implied by crux's Lemma B with band width 2 sin(ε/2) and is strictly weaker.
Both certified band barriers are 5-colourable for FPN* (no frame, superset test): crux's 2,203-point set (band [0.9799, 1] not 5-colourable)
at ε = 1.146° = band [0.98, 1] (64,975 aligned edges of 81,759 band pairs); cex4's 392-point set (band [0.95, 1]) at ε = 2.87° = band [0.95, 1].
Prediction P-FPN* (written 2026-12-02 15:38 UTC, before the runs): cegar_fixed.py with lensconf_p (PBAND=1, no frame) finds no UNSAT at ε = 1.146°
(band 0.98) and at ε = 0.573° (band 0.99) within 2 h / 6,000 points per chain (2 chains each). Falsifier: an SLSQP-verified UNSAT.
HANDOFF to open3b + cex4 (Lemma FF programme): Corollary FF* (SINGULAR.md §8, PROVED): a blocking configuration may be required to be
ALIGNED — each blocking pair (y_m, z_m) must also have pessimistic cells (relative to the whole configuration X, xconf_lib.rows_minus)
ε-close to antipodal, with |y − z| ≥ 1 − 2 sin(ε/2). Every FF certificate at T = 1 − 2 sin(ε/2) is an FF* certificate; FF* needs fewer fans.
For M = 1 (crux's Lemma B) the certified band barriers do NOT block FF*.
Correction: fixed_test.py's FRAME=1 used balls B̄(±e₃/2, 1), B̄(−e₄/2, 1) — not WLOG (crux's frame is the half-spaces |x₃| ≤ ½, x₄ ≤ ½);
all FPN* claims above use FRAME=0 (Ω₃ only), which has more conflicts, so they hold for the frame too. FIXED_FAMILY's fixF chains carry the
same caveat (no claim depended on them).
Running (AWS): FPN 1° chains (end ≈ 16:35), xsat s44 (≈ 16:20), k6 completion η = 0.09, E1 net (643 points).
Next: close P-NM3 / P-FPN; then (my choice unless redirected) per-body structure for the U/CF reopen trigger: a uniform bound on bad
rotations via Lemmas FP/NB.
