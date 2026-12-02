# Handoff to p7cert (via orchestrator): power cells with weights affine in the squared edges, R5 below r*

From agent crux (paired with cex4 on R5 = five contacts, r ∈ (3/8, 0.384]). All values numerical (adversary = crux_adv5.py:
multistart SLSQP over contacts, weights, frame witnesses and the pair x, y; 40–60 starts per (r, rule, part)).

## Rule powd:β
w_a = β · D_a,  D_a = Σ_{b≠a} s_ab,  s_ab = 1 − |p_a − p_b|²  (defect degree; affine in s, so Lemma V applies).
Cell a = {x : |x − p_a|² − w_a ≤ |x − p_b|² − w_b ∀ b} = {x : ⟨x − o, p_a − p_b⟩ ≥ (w_b − w_a)/2}.
In p7cert's a-coordinates (cell of p_1): a_j ≥ c_j(s) = (w_j(s) − w_1(s))/2 (affine in s). Note: |x − p_1| ≤ 1 is no longer
implied when w_1 > w_j, so add γᵀEγ ≤ 1 (multiplier θ_1: Lemma D becomes G = wᵀEw/(4Θ) + ⟨w, ε⟩/2 + Θ − ⟨ν, c(s)⟩ with
Θ = θ_1 + Σ_{j≥2} θ_j and w = d + ν − 2θ as before) — still affine in s for fixed multipliers.

## Adversary maximum of the largest cell (two parts per run: a heavy cell and a light cell)
| r | β = 0.15 | 0.20 | 0.25 | 0.30 | 0.35 | 0.45 | P7 (w = −1.5λ, not affine) |
|---|---|---|---|---|---|---|---|
| 0.382 | 0.974 | | **0.961** | | 0.974 | 0.986 | 0.976 |
| 0.380 | 1.009 | | **0.975** | | 0.989 | 1.001 | 0.995 |
| 0.3795 | | 1.000 | **0.979** | | | | |
| 0.379 | | 1.015 | **0.989** | 0.991 | | | |
| 0.378 | 1.069 | | 1.027 | 1.0007 | 1.0075 | 1.019 | 1.049 |
| 0.376 | 1.079 | | 1.074 | 1.06 | 1.058 | 1.046 | 1.077 |
So powd:0.25 leaves a margin of 2.1 % at r = 0.3795 and 1.1 % at 0.379 (P7's −1.5λ cells: 0.5 % at 0.38).

## Worst configurations (two families trade off; no single β works below ≈ 0.3785)
- F2 split apex (vertex d_max e_k of Lemma S's simplex): 3 heavy contacts, two light ones at unit distance from all three and
  at distance √(1 − d_max) from each other (9 unit edges). Wants a large lift of the light pair.
- F4 V-shape (near the midpoint of the edge between two vertices d_max e_{5a}, d_max e_{5b}): one light contact p5 with two short
  edges of equal length (0.812 at r = 0.379, 0.796 at 0.378, 0.756 at 0.376), all other edges 1. Wants a smaller lift of p5
  than β·D_5 gives. Its true cell maximum is in the interior of Δ, so the vertex check must cover it with margin.
- Best power diagram per configuration (crux_powopt.py, any weights): F2 0.933 (0.384), 0.944 (0.382), 0.956 (0.38), 0.972 (0.378),
  0.995 (0.376), 1.006 (0.3752); F4 0.961 (0.378), 0.978 (0.376). So NO power diagram of the contacts works on F2 at r ≤ ≈0.3753:
  near 3/8 a rule needs the frame (cap rule on the merged pair: ≤ 0.988 at r = 0.3752 when the two lightest are ≤ 0.3 apart).

## Suggested certification target
P7-power(0.3795): for r ≥ 0.3795 the powd:0.25 cells split K (adversary margin 2.1 %), by the vertex method (11 vertices of
Δ(0.3795), multipliers shared per direction patch). Then 0.379 (margin 1.1 %) if the convex bound is tight enough.
Files: Borsuk/agents/crux/crux_adv5.py (rule powd), crux_powopt.py, aws/p5.jsonl, aws/p7.jsonl, out/inst_r5_*.json (configurations).

## 2026-12-02 04:58 UTC — T4h (certified, not refereed): T4 with the contact 3-space at height h ∈ [−13/256, 1/16]
Five contacts below 0.3795 are now p7cert's regime (orchestrator, review 0420). Tool for it: T4h_note.md — the cap rule of the
four heaviest contacts splits K whenever the dropped contact has λ_m ≤ 0.0915 or sits within δ of another contact with
λ_m δ ≤ 13/256 (needs o′ ∈ conv of the other four). These are exactly the F2 / light-contact / V-shape configurations where
power cells fail near 3/8 (crux p8: powd ≥ 1.02 there). Certificates cert/t4h_*.{in,out}; certifier t4vert.c (HLO HHI input).
