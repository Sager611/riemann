WORKING
2026-12-02 20:14 UTC (date -u)

Node: n = 4, rigorous union bound (UB) for central simplex fans, contact-free (BRIEF.md).

RESULT M1 (PROVED; fresh reviewer 2026-12-02 ≈19:50 UTC: PASS WITH FIXES, all fixes applied; reviewer's independent
integer-arithmetic re-check E_1 ≤ 0.995662, E_T ≤ 0.685676). File M1.md, certificate m1_bound.py + iv.py.
- Theorem M1: r = 3/10 + δ, δ ≤ 1/500: every compact X ⊂ B̄(0,√r), diam X ≤ 1, has E_1(X) ≤ 0.9957 < 1
  (0.0024 with the spherical isodiametric inequality; reference being checked).
- Theorem M1-T (explicit uniform margin): r ≤ 0.301 ⇒ E_T(X) ≤ 0.686 with T = √0.999 = 0.99949987…, so every such X splits
  into 5 parts of diameter < T by one central simplex fan (apex = ball centre). Contact-free: Open3/Open4/Open5 rows hold
  on r ≤ 0.301 with margin 1 − T ≈ 5·10⁻⁴. Replaces the non-explicit δ, T₀ of Theorem E (open3b ROW.md §2).
- Method (new tool): Lemma M (midpoints of diametral chords 1/2-Lipschitz in the chord vector), Lemma C (slack identity
  4|m|² − ℓ²/5 = |p°|² + s·t + (4/5)q̄² for chords of one cell), Lemma K (condition Haar on the image d* of the rigid chord
  direction: all chords near d* have midpoints in one ball, so the union over the whole chord family collapses to one cap
  on a 2-sphere; the bound is independent of the size of X's chord family).
NUMERICAL (falsification): mc_lemmaC.py — SLSQP chords of C_0 reach the certified suprema of Lemma C (0.100126/0.050013 at
δ = 0.002), so Lemma C is essentially sharp. lenz_E.py — Lenz arcs (two orthogonal arcs, complete bipartite diameter graph,
r(β) = 1/2 − cos²(β/2)/4) give E_1 ≈ 0.016 at r = 1/3, 0.17 at r = 3/8: weak adversaries.
Limits: the M1 route charges E ≲ 375–464·δ (first order) vs adversarial E ≈ 0.006 at δ = 0.01; it needs a capture
region thin in all but two directions, so it cannot reach r = 1/3 (M2) or 3/8 (M3).

PREDICTION P-M1 (19:26 UTC): δ₁ ∈ [0.0015, 0.003] — HOLDS (0.002 / 0.0024).
STOP TRIGGER for M2 attempts: no proved inequality beyond near-rigidity by 2026-12-03 12:00 UTC (measured) → finish
M1 write-up, DONE.

Files: M1.md, m1_bound.py, iv.py, mc_lemmaC.py, lenz_E.py, out_table.txt, out_headline.txt.
Next: (1) isodiametric reference (scout running); (2) sharpen Lemma K / push δ₁ (global structure of near-rigid chords);
(3) M2: look for a capacity inequality at r = 1/3 (contact star E ≈ 0.405 is the target to respect).
