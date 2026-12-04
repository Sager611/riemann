WORKING
2026-12-04 17:56 UTC — resumed (orchestrator, review 2026-12-04_1613): finishing pending exact n = 5 endpoint barriers only. far090 independent
re-check CERTIFIED (far_check5.py, python -O); running: band_cert5.py at 0.93 (332 pts, F2), then band_check5.py. AWS jobs stopped.

## Results (N5END.md; proofs N5END_proofs.md — fresh reviewers: round 1 GAPS fixed, round 2 GAPS fixed, round 3 NO GAPS)
- **CERTIFIED, all rules: T*₅ ≥ 0.8999994.** Admissible 858-point exact set (contacts in ℚ(√3), rationals; diameter 1, smallest
  ball B(0, 1/√3)): every 6-colouring has a monochromatic pair ≥ √(809999/10⁶) (cert/far090.json; kissat + drat-trim VERIFIED).
  n = 4 analogue 0.902793 (cex4). Same CEGAR at n = 4: 0.8969, n = 6: ≥ 0.895 (numerical).
- **CERTIFIED, fixed rules: margin > 0.919995.** No partition of Ω₃^{F2} ⊂ ℝ⁵ (hence of Ω₃) into 6 classes avoids the band
  [√(84639/10⁵), 1] (287 exact points, cert/bandF2_092.json); also [0.899994, 1] on frames F (179 points, independent re-check
  VERIFIED) and F2 (188 points).
- **PROVED (N5END_proofs.md, NO GAPS):** P2 no point of Ω₃ is ≥ √(2/3) from all three contacts, T*₅ ≥ √(2/3); P3 Lemma Q is
  dimension-free; P4 S² is not a union of 6 non-obtuse sets ⇒ the n = 4 quarter machinery (Theorem R, S120, D3E) has no
  6-colour analogue; P5 contact-star barrier: every rule at the n-dim three-contact endpoint has margin ≥ m_n = 0.8660,
  0.8707, 0.8763, 0.8820, 0.8873 (n = 4..8), m_n → 1 (Schmidt's spherical isodiametric inequality); P6 frames WLOG and the
  exact scope of band barriers (fixed partitions only).
- **NUMERICAL:** ceiling persists below 1/3 (β₆ = 0.9006 / 0.9000 / 0.8955 / 0.8809 at r = 0.33 / 0.325 / 0.32 / 0.31);
  rule candidates: Haar fan E_0.99 = 0.72–0.87, aligned fan E_0.99 = 0.33, P(good at 0.95) = 0.044 on CEGAR sets; completion-
  simplex Voronoi rule margin ≈ 1. No rule with a provable margin.
- Earlier: **LOW.md (proved, two reviewers)** — r₀(n) for lean58; RECORDS.md (dropped P-TOP/P-UB).

## Decision
n = 5's three-contact endpoint is as constrained as n = 4's (certified ceilings 0.8999994 vs 0.902793; fixed rules > 0.92);
the obstruction persists below 1/3; n = 4's structural route cannot transfer; the star forces margins growing with n. The extra
colour opens no route: n = 5's row 3 is the same crux as n = 4's Open3 and needs the same missing tool (a global capacity
inequality for a fan union bound, or a new set-dependent rule).
