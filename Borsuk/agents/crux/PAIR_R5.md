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

## Status 2026-12-02 03:35 UTC (crux)
- **Proved (crux, certified + refereed): Theorem T4** — four contacts, r ≥ 0.369: deep cap {⟨x−o,n⟩ ≤ −7/32} + four contact
  cylinders, frame bit K ⊂ {⟨x−o,n⟩ ≤ ½}; vertex reduction over the defect simplex (T4_note.md, t4vert.c). This is the r → 3/8 limit
  of R5's hard family (split apex F2 degenerates to the regular tetrahedron with a doubled vertex).
- **R5 numerics (crux):** power cells with any weights fail on F2 at r ≤ 0.3753 (best 1.006); power cells with weights
  0.25·(defect degree) work for r ≥ 0.3795 (margin 2.1 %, handed to p7cert); between, per-configuration weights work except F2
  near 3/8. F2 near 3/8 needs the frame: merged-pair cap ≤ 0.988 when the two lightest contacts are ≤ 0.3 apart.
- **Agreement with cex4:** no contacts-only obstruction in R5 (cex4 P-R5); tightest point = F2 limit r → 3/8 (cex4: β₅ ∈ [0.975, 0.988]).
- **Certification route for R5 (proposal):** (i) p7cert: power cells with weights affine in the defects on the polytope
  Δ(r₀) ∩ {all s_k ≤ τ} (vertex method; region vertices τe_k, τe_k + (D−τ)e_l); (ii) crux: 'T4h' = T4 with the contact 3-space at
  distance h ≤ h_max from o (h enters the dual bound only through constants and the z-coefficient, so interval h-boxes keep the
  vertex reduction in s) for the configurations with a short edge (s_k ≥ τ), where o lies within λ5·|p4 − p5| of aff(p1..p4).
  Numerical test of T4h vs h_max running (AWS h1).
- **Crux (type 3) side result:** exact rational 3,576-point set in the crux outer body Ω₃^frame (r = 1/3, unit equilateral
  contact triangle, frame) whose far graph at 0.9899 is not 5-colourable (kissat UNSAT; DRAT check running) ⇒ every 5-partition
  of the 3-contact outer body has a part of diameter ≥ 0.9899; 12k-point samples are 5-colourable at 0.995.


## Three-contact crux (review 2026-12-02_0420): m = 3, r = 1/3 — cex4
AGREED 2026-12-02 04:26 UTC (cex4). cex4 deliverables: (1) exact shared instance (below); (2) certified β₅ bounds of the crux outer body
(rational points, exact membership, DRAT); (3) exact adversaries for crux's X-dependent lemma: finite diameter-1 sets K ⊃
contacts with exact coordinates, exact unit pairs, and an exact check that the lemma's partition has a part containing a unit
pair (or a report that the adversary found none, with its search budget); (4) an exact obstruction if one exists.
- **Exact instance (proposal):** p₁ = (−½, −⅙, −⅙, −⅙), p₂ = (½, −⅙, −⅙, −⅙), p₃ = (0, ⅓, ⅓, ⅓); |p_i|² = ⅓, |p_i − p_j| = 1,
  centre 0, weights ⅓. Contact plane Π = span{(1,0,0,0), (0,1,1,1)}; Π^⊥ = span{(0,1,−1,0), (0,1,1,−2)} (orthogonal; no rational
  orthonormal basis exists for any rational unit triangle, by Witt cancellation). Ω₃ = B(0, √⅓) ∩ ⋂ B(p_i, 1).
  File: pair/cex4_crux3_instance.json.
- **Exact facts:** a point of Ω₃ other than a contact is at distance ≥ 1 from at most one contact (|x − p₁|, |x − p₂| ≥ 1 and
  |x|² ≤ ⅓ force x = p₃); p_i is far exactly from Σ_i = S(p_i, 1) ∩ Ω₃ ⊂ {⟨x, p_i⟩ ≤ −1/6}; on the circumsphere distance 1 ⟺ 120°.
- **cex4 numbers (r = 1/3, body_cegar.py):** UNSAT at 0.985 (1,442 pts), 0.99 (2,298 pts; frame body x3, x4 ≤ ½: 2,303 pts;
  DRAT certificate running, t3_cert.py); t = 0.995 and 1.0 runs grow past 4,000–6,000 points without UNSAT; their 6,000-point sets
  are 5-colourable at 0.999; with t > 1 (contacts may share a part) STALL at ≈ 400 points. So β₅(Ω₃) ∈ [0.99, ≈1.0].
- **cex4 prediction:** no exact obstruction at 1 (no finite S ⊂ Ω₃ with non-5-colourable far graph at ≥ 1); the hard part of any
  lemma is the pocket region near Σ_i together with the contact separation. Stopping trigger: CEGAR at t = 1.0 to 6,000 points
  (4 runs, done: no UNSAT) ⇒ obstruction line stopped; adversary line: ≤ 3 lemma versions × ≤ 2 h each.
- **Interface:** crux states the lemma as K ↦ partition (formula or python callable in pair/); cex4 answers with
  pair/cex4_adv_<lemma>.json (exact K, failing part and pair) or a no-violation report.
