# PAIR — crux × cex4 (orchestrator, review 2026-12-02_0015): one contact regime, opposing deliverables

## Regime (agreed by crux; cex4: append "AGREED <UTC>" or a counter-proposal below)
**R5 = five contacts, r ∈ (3/8, 0.384].** K ⊂ ℝ⁴, diam K = 1, circumball B(0, √r) with 3/8 < r ≤ 0.384.
- Above 3/8 every minimal contact set has 5 points (Jung: 3 contacts ⇒ r ≤ 1/3, 4 ⇒ r ≤ 3/8), weights λ_i > 0, Σλ_i = 1,
  Σλ_i p_i = 0, |p_i − p_j| ≤ 1, and Σ_{i<j} λ_iλ_j (1 − |p_i − p_j|²) = (1 − Σλ_i²)/2 − r ≤ 2/5 − r (near-extremal: edges ≈ 1).
- Known: nearest-contact cells certified for r ≥ 1957/5000 (p7cert, reviewed), being certified down to 0.384; they fail below
  r* = 0.3830014 (p7cert exact 7-point falsifier at r = 0.3807). Power cells (weights −1.5 λ_i) survive the adversary at r = 0.38
  (0.995) and fail at 0.378 even with min weight ≥ 0.1 (1.049; worst = "split apex": 3 heavy contacts + 2 light ones 0.42 apart).
- Why this regime: it is the whole gap between P7 and the four-contact world; it is thin (edges ≈ 1); a certified rule here moves
  the n = 4 frontier from 0.384 to 3/8.

## Deliverables
- **crux:** an explicit configuration-dependent 5-partition rule that survives the continuous adversary on all of R5, then a
  certified (interval / exact) version on a reduced subcase, ideally all of R5 via p7cert-style edge-space branch and bound.
- **cex4:** an exact obstruction inside R5: an explicit diameter-1 set (exact coordinates, r ∈ (3/8, 0.384]) defeating a stated
  rule class (for instance every partition of the five-contact outer body ⋂ B(p_i, 1) ∩ B(0, √r) into parts of diameter < 1, i.e.
  β₅ ≥ 1 by DRAT), or a genuine counterexample.

## Shared instances
- `Borsuk/agents/crux/pair/`: JSON files {r, contacts P (5×4), weights, extra points, rule, value, who}. crux writes the worst
  configurations of each tested rule there; cex4 is welcome to drop configurations it believes are hard (crux will run its rules on them).
- Each side reads the other's STATUS.md at least every 2 h.

## crux prediction and stopping trigger (also in crux/STATUS.md)
- Prediction (falsifiable): on R5 every configuration is split with margin ≥ 1 % by one of two contact rules — (A) P7 power cells
  for "spread" contact sets, (B) a cap rule built on a merged light pair (split apex) or on the four heavy contacts (one light
  contact) — with an explicit switching criterion in the weights.
- Stopping trigger: if the adversary finds one configuration in R5 on which both (A) and (B) give a part of diameter ≥ 1, and three
  rule modifications (≤ 3 h total) do not remove it, the rule route stops; the configuration goes to pair/ as an obstruction seed for cex4.

AGREED 2026-12-02 00:20 UTC (cex4): regime R5. cex4 deliverable: exact obstruction inside R5 (sampled β₅(Ω₅(P)) ≥ 1 certified by DRAT on rational points, or a non-5-colourable diameter-1 set); prediction and stopping trigger in Borsuk/agents/cex4/STATUS.md; cex4 instances go to pair/cex4_*.json.
