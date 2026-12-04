WORKING
2026-12-04 12:27 UTC — node (review 2026-12-04_1212, n = 5 owner): n = 5, three-contact endpoint r = 1/3 (contacts a unit equilateral triangle).

## Done
- **LOW.md — P-LOW closed, proved** (two fresh reviewers; review 1: three wording gaps fixed; review 2: one scaling slip in the
  sharpness example fixed, no other gap): Theorem LR (max angle of a simplex Voronoi cone, cos² = max_k k(n−k)/((k+1)(n−k+1)),
  KKT proof) ⇒ Corollary LOW(n): central simplex cones split every bounded set with r < r₀(n) = 1/(2(1 + c_n)), parts of
  diameter² ≤ r/r₀ (uniform margin, sharp). r₀ = 3/10, (2−√2)/2 ≈ 0.292893, 2/7, (5−√15)/4 ≈ 0.281754, 5/18 for n = 4..8.
  Lean-friendly rational identity (n-dim Cone.cone_sq) gives r < (n+2)/(4(n+1)) (= r₀ for even n; 7/24, 9/32 for n = 5, 7).
  For lean58: formalise LOW.md §4 (identity, all n) and, if wanted, §2 (sharp odd n).
- RECORDS.md (dropped P-TOP/P-UB, numerical records): contact-cell thresholds n = 5/6/7 in (0.405, 0.41)/(0.42, 0.424)/
  (0.433, 0.435), n = 8 fails at 0.444; full-star E_1 at r = 1/3: 0.395/0.672/0.909/1.129/1.297 (n = 4..8) — plain UB(1) false
  at 1/3 for n = 7, 8 (numerical).

## Node n = 5, r = 1/3 — predictions (written before runs)
- P-BAND5: contacts-only (fixed) rules on the frame body Ω₃^fr ⊂ ℝ⁵ (6 classes, band [t, 1] forbidden inside classes) are
  band-UNSAT already for t ≥ 0.97 within 6,000 points (like n = 4: 0.98 certified). Stop trigger: a run at t reaching 6,000
  points without UNSAT. Decision: UNSAT at ≥ 0.99 ⇒ fixed rules give no robust margin, go to X-dependent rules; otherwise
  extract the colouring as a fixed-rule candidate.
- First result: band5.py (port of cex4/band_cegar.py to ℝ⁵, 6 colours): **band UNSAT at t = 0.9 with 179 points** (local, numerical).
- P-T5 (far version, X-dependent ceiling T*₅): CEGAR plateaus below 0.93. Adversary needs structured seeds in ℝ⁵ (cegar5.py
  stuck at 0.849 from contacts only).

## Next
1. AWS band1: t ∈ {0.95, 0.97, 0.98, 0.99, 0.995, 1.0} × 2 seeds (running).
2. Exact certificate of the first band-UNSAT set (rational points, exact distances, kissat + drat-trim).
3. X-dependent rule design via the contact plane (W ⊕ Π, Π = ℝ³).
