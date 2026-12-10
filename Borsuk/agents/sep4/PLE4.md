# PLE4 — frozen slab + polar-cap list extension (four contacts; agent a research track)

Transfer of open3b's PLE (frozen exterior + list-extended patch) to Open4; every PLE4 colouring is a SEP4-1 colouring (SEP4.md).
Labels: **proved** (argument here; reviewer verdict in [local file]), **numerical** (SLSQP multi-start / float pools; local optima only).

## Rule PLE4(T, β, w)
Configuration: contacts p_0..p_3 spanning the 3-space V, 0 = Σ λ_a p_a, |p_a|² = r; N = unit normal of V, t(x) = ⟨x, N⟩.
Slab S = {x ∈ Ω₄ : |t(x)| ≤ β}; caps P⁺ = {x ∈ Ω₄ : t(x) > β}, P⁻ = {t(x) < −β}.  Cells c(x) = argmax_a (⟨x, p_a⟩ + w_a) (fixed tie
rule; w = 0: nearest contact).  For admissible X:
- every slab point z ∈ X ∩ S is FROZEN with colour c(z) ∈ {0,..,3} (the contacts lie in S, t = 0);
- every cap point y gets the list L(y) = {0,..,4} ∖ {c(z) : z ∈ X ∩ S, |y − z| ≥ T}; the caps are list-coloured (set-dependent).
So all set-dependence sits in the two polar caps; colour 4 is never used in the slab.

## Conditions (finite-dimensional, per configuration)
- **C0** c(p_a) = a (automatic for w = 0).
- **C1** no two points of S with the same cell are at distance in [T, 1].  (2 points; 8 variables.)
- **C2** β > β₀ := √(r − T²/4).  Then each cap is INDEPENDENT in G_T: if β ≥ √r the caps are empty; otherwise P⁺ ⊂ B̄(βN, √(r − β²))
  (for x ∈ P⁺: |x − βN|² = |x|² − 2βt + β² ≤ r − β²), whose diameter 2√(r − β²) < T.  (proved)
- **D⁺** every "dead⁺" point has depth > 1/2: if y ∈ P⁻, u ∈ P⁺, z_a ∈ S with c(z_a) = a (a = 0..3), {y, u, z_0, .., z_3} ⊂ Ω₄ pairwise
  ≤ 1 apart, |y − u| ≥ T and |y − z_a| ≥ T for all a, then t(y) < −1/2.  (6 points; 24 variables; the mirror statement for P⁺ follows
  by the symmetry t ↦ −t of the configuration and of the cells.)

## Theorem PLE4-R (reduction; proved — fresh reviewer 14:22 UTC: (a), (b), (c), ties/boundary cases, family implication CORRECT;
only gap: C2 for β ≥ √r, fixed above)
Assume C0, C1, C2 at a configuration.  For every admissible X there:
(a) the frozen slab colouring is proper (C1; pairs > 1 never occur in X), the caps are independent (C2), and a proper L-colouring of the
    caps yields a 5-colouring of G_T(X) with the contacts in colours 0, 1, 2, 3 (a SEP4-1 colouring; margin T);
(b) **component strategy**: call a cap point dead if L(y) ⊆ {4}.  If no connected component of G_T[X ∩ (P⁺ ∪ P⁻)] (a bipartite graph,
    sides X ∩ P⁺ and X ∩ P⁻) contains dead points of both caps, the caps are L-colourable: in each component give one side (one
    without dead points) anchored colours from L ∖ {4} and the other side colour 4;
(c) **orientation strategy**: if moreover D⁺ holds, PLE4 colours EVERY admissible X: colour P⁺ ∩ X with 4 and each y ∈ P⁻ ∩ X with any
    colour of L(y) ∖ {4 if some point of P⁺ ∩ X is at distance ≥ T from y}; this fails only if some y⁻ ∈ P⁻ ∩ X loses all five colours
    (a dead⁺ point, depth > 1/2 by D⁺); the mirror choice fails only for a dead⁺ point y⁺ ∈ P⁺ ∩ X of height > 1/2; both together give
    |y⁺ − y⁻| ≥ t(y⁺) − t(y⁻) > 1, impossible in X.
So **C0 ∧ C1 ∧ C2 ∧ D⁺ at every configuration of a family ⇒ Lemma SEP4 (hence Open4Fin(·, 1 − T), hence Open4) on that family.**
Proof of (a): slab–slab same colour ⇒ same cell ⇒ distance < T or > 1 (C1), the latter impossible; cap–cap inside a cap: independent
(C2); cap–slab: lists; colour 4 only on caps.  Contacts are slab points with c(p_a) = a (C0).  (b), (c) as stated. ∎

## Numerical status (regular contacts, T = 0.99, β = β₀ + 10⁻⁴)
| r | β | C1: max admissible same-cell distance (SLSQP local maxima = lower bounds) | D⁺: min dead⁺ depth (SLSQP local minima = upper bounds; superseded) | PLE4 pool CEGAR (full cap list colouring) |
|---|---|---|---|---|
| 0.302 | 0.2389 | 0.9443 | 0.4176 (D⁺ FAILS) | one colouring for the whole 3,773-point pool |
| 0.31 | 0.2550 | 0.9527 | — | MASTER UNSAT (196 colourings, 3,532-point pool) |
| 0.32 | 0.2739 | 0.9635 | — | MASTER UNSAT (1) |
| 1/3 | 0.2973 | 0.9781 | 0.5274 — WRONG: exact witness at depth 0.4869 (see below) | MASTER UNSAT (7) on um_crux4_0900 + B95 + 800 (pool missed the polar pair) |
| 0.34 | 0.3083 | 0.9797 | — | MASTER UNSAT (13) |
| 0.35 | 0.3241 | 0.9806 | — | MASTER UNSAT (10) |
| 0.36 | 0.3392 | 0.9821 | — | MASTER UNSAT (67) |
| 0.3649 | 0.3463 | 0.9831 | — | MASTER UNSAT (93) |
Non-regular configurations: with nearest-contact cells C1 FAILS (same-cell distance reaches 1.0) at short-edge 0.345/0.355, random
r 0.30–0.33, pole and lite (near three-contact) configurations.  Power cells (ple4c1w.py, Nelder–Mead over w): short-edge 0.345 and
0.355 stay at 1.0 (the witness pair lies on the boundaries 0|2 and 1|2 of cell 2: shrinking one cell enlarges the other bad one),
short-edge 0.365 0.9977 → 0.9905 (still ≥ 0.99).  Random perturbations of the regular configuration (c1map.py, contact directions
v_a + σg): r = 1/3: σ = 0.03 → C1 0.979–0.987 (all pass), σ = 0.08 → 0.986–1.000 (8 of 12 fail), σ = 0.15 → 0.991–1.000 (all fail);
r = 0.35: σ = 0.03 → 0.9855–0.9944 (6 of 12 fail).  So C1 holds only in a small neighbourhood of the regular configuration.

## EXACT REFUTATION at r = 8/25 (ple4_cex_r032_exact.json, exact_ple4cex.py; found by the PLE4 pool CEGAR with deep-cap + slab-rim
pool points, aws/pleadv_reg_0.3200)
19 points: rational contacts on |q|² = 8/25 within 10⁻⁹ of the regular tetrahedron (weights ≈ 1/4, exact and positive), 13 slab points,
two cap points y⁻ (t = −0.4754) and y⁺ (t = +0.5115) with |y⁺ − y⁻| ≥ T; the slab points far from y⁻ cover the four cells, and so do
those far from y⁺ — both lists are {4}, and they are adjacent: PLE4 cannot colour the set, for every β ∈ (β₀, 47/100) (certified: the script checks t² < β₀² =
r − T²/4 for all 13 slab points and |t| > 47/100 for both cap points).  Exact checks (Fractions): Open4 regime (ball, weights, strict interiority, diam ≤ 1), cell margins,
far/near relations, and an explicit SEP4-1 colouring of the same set (so the failure is PLE4's, not SEP4's).  This realises the D⁺
failure (dead points at depth < 1/2).  Slack of the float witness 5·10⁻⁷ (far pairs and diameter).

## EXACT REFUTATION at the regular crux r = 1/3 (ple4_cex_crux4_exact.json, exact_ple4obs.py)
Targeted 10-point search (ple4obs.py: y⁻, y⁺ and one killer per cell for each, maximising the slack of the far conditions) finds the
obstruction with slack 0.0199 = 1 − T² (the largest the formulation allows: killers at distance exactly 1; numerical) at every
sampled regular configuration:
r = 0.31, 0.32, 0.325, 0.33, 1/3, 0.34, 0.35, 0.355, 0.36, 0.3649 (none found at 0.302, below which M1 applies anyway).  Exact
version at crux4: contacts (±1,±1,±1,0)/3, 10 rational points (denominator 10¹²), all checks in Fractions: Open4 regime, killers in
the slab with t² < β₀² = 1/3 − T²/4 and strict cell margins, cap points at t = −0.4869 and +0.4959 (> 9/20 in absolute value),
|y⁺ − y⁻| ≥ T, every killer at distance ≥ T from its cap point: both cap points have PLE4 list {4} and are adjacent, for EVERY β in
(β₀, 9/20).  The same 14-point set is SEP4-1-coloured (explicit colouring, checked exactly).
Note: the SLSQP depth minimisation for D⁺ (0.527 at 1/3) missed these witnesses (depth 0.487) — local optimisation in 24 variables
is not a bound; the targeted search seeded from the 8/25 witness was.  The adversarial pool CEGARs at 1/3, 0.35, 0.3649 also missed it.
**Verdict (labels: reduction PROVED; witnesses and their SEP4-1 colourings CERTIFIED by exact scripts; the rest numerical): PLE4 as
specified (nearest-contact frozen slab + independent polar caps, T = 0.99) has certified counterexamples at the crux r = 1/3 (every
β ∈ (β₀, 9/20)) and at r = 8/25 (every β ∈ (β₀, 47/100)); numerical polar-pair witnesses at the sampled regular radii 0.31–0.3649.
This rejects this freezing rule, not its conditional reduction, adaptive freezing in general, or separator/list extension itself.  Mechanism ("polar pair"): two
near-polar points of opposite caps at distance ≥ T, each at distance ≥ T from slab points of all four cells.**

