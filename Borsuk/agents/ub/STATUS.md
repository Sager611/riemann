WORKING
2026-12-02 19:26 UTC (date -u)

Node: n = 4, rigorous union bound (UB) for central simplex fans, contact-free (BRIEF.md).

Current claim (proof written, NOT yet reviewed): M1 with explicit δ. For r = 3/10 + δ, δ ≤ δ₁ ≈ 0.0020 (self-contained,
Jung) or ≈ 0.0025 (with the isodiametric inequality on S²), every compact X ⊂ B̄(0, √r) with diam X ≤ 1 has
E_1(X) ≤ 15·g(ρ/s₀) < 1, g(x) = (1 − √(1 − x²))/2, s₀ = √(1/20). Explicit T-margin version (E_T < 1) in progress.
Method (new tool, M1.md): (i) Lemma M: midpoints of diametral chords are 1/2-Lipschitz in the chord direction;
(ii) Lemma C: exact slack identity for unit chords in a cell, 4|m|² − ℓ²/5 = |p°|² + s·t + (4/5)q̄²;
(iii) condition the Haar rotation on the image d* of the rigid chord direction: all chords of X near d* have
midpoints in one small ball, so the union over the (≤ 3-dim) chord family collapses to one cap on a 2-sphere.

PREDICTION P-M1 (19:26 UTC, before scripts): rigorous δ₁ ∈ [0.0015, 0.003]; Monte Carlo chords in the cell at δ₁
stay inside the Lemma-C neighbourhood (falsifier: one sampled capturable chord outside it).
STOP TRIGGER for M2 attempts: no proved inequality beyond near-rigidity by 2026-12-03 12:00 UTC (measured) → finish
M1 (+ T-margin), reviewer, DONE.

Files: M1.md (proof).
Next: m1_bound.py (interval-arithmetic constants), mc_lemmaC.py (falsification), reviewer.
