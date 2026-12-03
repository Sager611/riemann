# cap2 — PLAN (predictions and stop triggers written before each run)

Brief: Borsuk/agents/cap2/BRIEF.md. One decision: a global capacity inequality giving E₁ < 1 (or P3) for all compact
diameter-1 sets up to some r₁ well above 0.302 — or a precise counterexample / new barrier.

## Barrier hypothesis my approach changes (stated before proving)
The LOCAL barrier (ub, MACHINERY §3/§7): it assumes only Lemma M (midpoints 1/2-Lipschitz in the chord direction) plus single-chord
constraints. My approach uses Lemma G (four-distance compatibility), whose first-order content for CAPTURABLE chords is a thin-layer
law (Lemma TL below): capturable chord directions lie in a layer normal to the midpoint vector. The Hopf field violates it.

## Experiments (decision each one changes)
E-H  Hopf chord field, exact LP capture test per rotation, Monte Carlo over Haar (hopf_lp.py).
     Decision: the r where Lemma-M-only arguments stop (r_H). If r_H is barely above 0.302, every extension of M1 must use more than
     Lemma M. Prediction (12:30 UTC): E₁(Hopf) ≈ linear in δ = r − 3/10 with slope 100–300; r_H ∈ [0.303, 0.31].
     RESULT (12:35 UTC, 400 rotations): E₁ = 0.070 / 0.153 / 0.278 / 0.430 / 0.713 / 1.345 / 4.38 / 5.00 at
     r = 0.3005 / 0.301 / 0.302 / 0.303 / 0.305 / 0.31 / 0.32 / 1/3. Slope ≈ 140 per unit δ; r_H ≈ 0.307. PREDICTION HELD.
E-B  Translated ball (constant width, admissible; all unit chords through one midpoint c e4) (tball.py). Decision: is the
     admissible sup near r = 0.31–0.32 comparable to Hopf (then gradient structure buys nothing) or far below (room for a proof)?
     RESULT: E₁ ≤ 0.025 (0.31), 0.097 (0.32), 0.216 (1/3, = Σ-sphere). Known exact Open4 adversaries (crux3 ub_exact, E1exact):
     0.015 (0.3125), 0.050 (0.32), 0.37 (0.34), 0.28 (1/3); X₀ 0.405 (1/3). Room vs Hopf: ×50 at 0.31, ×40 at 0.32.
Next: E-H firm-up (2,000 rotations near r_H); Lemma TL proof + sanity checks; then the positive attempt (below) with a
measured stop trigger.

## Positive attempt (stop trigger)
Target: UB(1) on F(r) (X ⊂ B̄(0,√r), apex 0) for r ≤ r₁ with r₁ > r_H = 0.307 (crossing the local barrier = the decision
threshold named in advance). Stop trigger: if the certified bound at r = 0.308 is ≥ 1 after the TL ingredient and an exact
(not Lemma-C-enclosed) capture analysis, record the measured loss factor and stop the attempt.

## Outcome (14:10 UTC)
- E-H, E-B: done (above). Certificates: ordered Hopf E₁ ≥ 1.1065 at 0.31, blocking at 0.315 (HOPF.md); reviewer found M1 uses
  Lemma M in both orientations → Hopf field on a cap (reversal-closed) E₁ ≥ 1.0592 at 1/3 (BARRIER2.md); sampled crossing 0.3167.
- Positive attempt, pilot (formula evaluation, 14:15 UTC): the simplest rigorous-shaped δ²-route, E₁ ≤ 15·N_ε·p_patch with
  N_ε ≲ A/ε² + A·(9δ)/ε³ (A ≈ 50: layer area from the TL exclusion shell, itself NOT yet proved — reviewer: TL gives no second
  sheet), p_patch ≤ (W + 2ε)²(h + 2ε)³/vol(M₅) (W = 4.08√δ along-edge half-range, h ≈ 10δ off-face from M1's μ̄ ≈ 4δ/p_min,
  vol M₅ ≈ 12.4), ε = h: at r = 0.308 (δ = 0.008) N_ε ≈ 1.5·10⁴, p_patch ≈ 3·10⁻⁴, so E₁ ≲ 70 — ×70 above 1 and ≈ ×4,000 above the
  observed sup (≈ 0.016) at the threshold r_H. Stop trigger met (measured on this route): a proof needs a sharp kinematic (not
  covering) bound plus an unproved global area lemma; not pursued further.
- Q2 falsification: all exact project sets with unit pairs ≤ 340δ² (star ≈ 364.5δ²); Σ-sphere 230–252δ² down to δ = 0.0025;
  two compatible partial Σ's < one full Σ. Q2 not falsified.
