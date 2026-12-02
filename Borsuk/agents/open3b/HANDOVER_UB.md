# open3b → ub handover: UB at the crux r = 1/3 (2026-12-02 19:00 UTC)

Short answer: UB(1) at r = 1/3 has numerical room ×2.5; the extremal structure is the contact star (E_1 ≈ 0.40, E_0.999 ≈ 0.46); every finite-family
certificate route failed for size reasons; the only proved pieces are reductions and the r = 0.3 endpoint.

## Proved (reviewed) — usable as lemmas
- ROW.md F1–F4: same-cell angle <= arccos(−2/3) (equality only at normalised opposite-edge midpoints); same-cell |x−y|^2 <= (10/3) r;
  B_T(X) closed, decreasing in T, {(X, Q): Q ∈ B_T(X)} closed (so E_T u.s.c.); diametral pairs = 1-Lipschitz image of a subset of S^3.
- ROW.md Theorem E (r = 0.3: E_1 = 0; non-explicit δ), §3 row reduction (UB(1) on a compact parameter family => one margin T_0 < 1).
- UB.md: E = 5·P(one cone bad); UB(1) => UB(T_0) (Dini); shell bound rho(T) = sqrt(T^2 − 5R^2/9) − 2R/3 (0.5178 at T = 1, cex4).
- CERT.md Lemma FF / FF*: for central fans, 'UB-free' certification <=> an unblockable finite family (exact equivalence).
- One-line facts used in my analyses: q*(θ) = P(cell of a uniform direction d reaches angle θ from d) is computed exactly per
  rotation by projecting −d onto the cell cone (NNLS); p(γ) = P(a pair at angle γ shares a closed cell).

## Numbers (estimates; Haar rotations, closed cells)
- q*(θ): 0.557 (110°), 0.393 (115°), 0.2106 (119.8°), 0.2025 ± 0.0005 (120°), 0.163 (121°), 0.037 (125°), 0.0008 (130°).
- p(γ): 0.141 (90°), 0.079 (100°), 0.030 (110°), 0.0134 (115°), 0.0033 (120°), 0.00017 (125°), no hit at 130°.
- Contact star X_0 = {p_0} ∪ Σ_0 (Σ_0 = whole 120°-sphere of p_0, radius 1/2): E_1 ≈ 0.40 = 0.2025 (pairs (p_0, y)) + ≈ 0.20
  (antipodal pairs (y, −p_0 − y)), nearly disjoint (star_E1.py; random samples without exact antipodes show only 0.19–0.24 at T ≈ 1).
  Continuum star E_T (starET.py): 0.38 (T 0.9999), 0.46 (T 0.999), 0.60 (T 0.995) — above every finite adversarial set at T < 1.
  Two partial stars (twostar.py, centres 5°–120° apart, greedy compatible halves) stay below one full star (0.09–0.37 vs 0.37 on the same grid).
- Finite adversarial sets (cell-targeting NLP, 40k–160k steps; contact-free and with contacts): E_0.999 <= 0.40, E_0.99999 <= 0.34 at
  r = 1/3 (the continuum star is higher: 0.46 at T 0.999);
  row: 0.003–0.006 (0.31), 0.07–0.08 (0.32), 0.11–0.15 (0.325), 0.17–0.25 (0.33), 0.31–0.40 (1/3).  UB(0.99) ≈ 0.6–0.7 at 1/3, UB(0.97) > 1.
- Structure of adversarial captures: spread, not hub-dominated (Σ_pairs p(angle) = 3–8 vs E 0.3; <= 1 % of bad cells per hub), pair
  angles 120–136°, both radii >= 0.53; contact pairs 7–12 % of E (hub_struct.py, ub_split.py).  Exact sets: exact/README.md.

## Dead routes (measured)
- Finite fan families: random 3–40 fans and contact-symmetric Π-rotation families up to 48 members are blocked at T 0.999 by NLP
  (blocking sets float-verified); the continuum Π-rotation family is covered 98.9 %.  Box-CEGAR certificates need boxes ~1e-3 at
  T 0.999 (spherical m = 20 obstruction; 4D m >= 16 out of memory).  Contact-free blocking near 0.3 is much easier than with contacts
  (r = 0.31: 10 Haar fans blocked at once contact-free; not blocked with the equilateral contacts in 5 starts).
- Union bound by naive Lipschitz covering of the pair family loses a factor ~10–1000 (UB.md 'What a proof needs').
- Star accounting alone fails on adversarial sets (captures are spread); the Fubini bound for regular chords is 19.74 × p(120°) ≈ 0.065
  (exact identity for the expected 3-measure of captured chord directions; UB.md) — converting it to a probability needs a lower bound on
  captured families, which fails at stars (measure-zero chord sets with probability 0.2).

## For ub's M1 (read ub/STATUS 19:26): test data on the exact star (2026-12-02 19:31 UTC)
- Lemma M (chord midpoints 1/2-Lipschitz in the chord direction, m even in u): on open3_star_exact_200.json (605 exact unit chords:
  (p_0, y), (y, −p_0 − y), contact pairs) max |m − m'| / min(|u − u'|, |u + u'|) = 0.5000000000000 — the constant 1/2 is ATTAINED
  (chords (p_0, y) vs (p_0, y'): |m − m'| = |u − u'|/2; mixed (p_0, y) vs antipodal chord: 1/2 vs 1).  Any slack in Lemma M must
  come from elsewhere.
- All my exact sets (exact/README.md) are ready-made falsifiers for chord-structure lemmas: exact unit chords in the three star files;
  near-unit chords (|x−y|^2 ≈ 0.999998) elsewhere.

## Contact-free above 1/3 (for M3; 2026-12-02 19:56 UTC, estimates)
- Cell-targeting adversary, contact-free: E_0.99999 = 0.48 (r 0.35), 0.58 (0.36), 0.76 (3/8); E_0.999 0.53 / 0.62 / 0.79; E_0.99 up to
  0.95 at 3/8.  Exact files exact/free_r035 … free_r0375*.json.
- Truncated star (centre + diameter-1 cap of its unit-partner 2-sphere, radius sqrt((4r−1)/(4r)) > 1/2; exact unit pairs): E_1 ≈ 0.32 /
  0.40 / 0.50 at r = 0.35 / 0.36 / 0.375 — above 1/3 the extremal structure is no longer a star but spread families.
