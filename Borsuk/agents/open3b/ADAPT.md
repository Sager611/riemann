# ADAPT.md — contact-adapted central fans: a reopening trigger candidate for the parked UB(1) route at r = 1/3 (open3b, 2026-12-03 00:38 UTC)

Labels: PROVED, NUMERICAL.  Context: UB(1) at r = 1/3 (Haar-random central simplex fan, E[#closed cells holding a diametral pair] < 1)
is parked (review 0012): room ×2.5 (sup E_1 ≈ 0.40 at the contact star, certified >= 0.36571 by cex4), and cap's union techniques lose
more than ×2.5.  Here the frame measure is changed, not the rule.

## Definition and lemma
**Contact-adapted frames** A_M: frames Q (cells T_1..T_5 of the rotated regular simplex) such that the three contact directions p̂_k lie in
three distinct closed cells and, for EVERY closed cell T containing p̂_k, max_{v ∈ T} ∠(p̂_k, v) <= 120° − M, i.e. d(−p̂_k, T) >= 60° + M
(spherical distance: d(−p̂, T) = 180° − max_{v∈T} ∠(p̂, v)).  (The codes test the argmax cell only; ties have Haar measure 0.)  μ_M = Haar measure
conditioned on A_M (P_Haar(A_2) ≈ 0.369, estimate).
**Lemma A (PROVED, elementary).** (i) If E_{μ_M}[#closed cells holding a pair of X at distance >= T] < 1, then some frame in A_M splits X
into five parts with all same-part distances < T (as for UB).  (ii) For Q ∈ A_M, no closed cell holds a contact and a point z with
|p_k − z| >= T whenever 2 arcsin(T/(2R)) > 120° − M STRICTLY (reviewer: at equality the cutoff can be attained).  Proof: z = 0 is excluded
(|p_k| = R < T); for s = |z| ∈ (0, R] and d = |p_k − z| >= T, cos ∠(p̂_k, ẑ) = (R² + s² − d²)/(2Rs) decreases in d and has s-derivative
(s² + d² − R²)/(2Rs²) > 0 when d >= T >= R, so ∠ >= 2 arcsin(T/(2R)) (value at s = R, d = T); the contacts lie in distinct cells.  So
contact-involving pairs are NEVER captured; for M = 2° this holds for every T > 2R sin 59° = 0.98975.  Reviewer (2026-12-03 00:50 UTC):
GAPS on wording only (monotonicity in |z| needs d >= R; strictness; ties; z = 0) — all fixed here.

## Numbers (NUMERICAL, estimates; ub_adapt.py 3,000 frames, star_E1_ad.py 6,000 frames, T = 0.999 unless stated)
| set | Haar E | adapted E (M = 2°) |
|---|---|---|
| continuum contact star X_0 (exact antipodes, 8,000 grid points, T = 1) | 0.377 (0.197 contact pairs + 0.180 Σ_0 pairs) | 0.091 (0 + 0.091) |
| star0 (1,503 points) / star-plus s54 (1,912) | 0.361 / 0.386 | 0.075 / 0.083 |
| spread adversaries adv740 / adv1281 | 0.310 / 0.334 | 0.163 / 0.182 |
| C15* / tstar_r333 (certified T* set) | 0.092 / 0.085 | 0.061 / 0.057 |
The extremal structure changes: the contact star drops ×4; spread adversaries ×1.9.  The decisive question is an adversary
re-optimised against adapted frames (P-ADAPT in [local file], remote ad201–ad204).

## Outcome P-ADAPT (2026-12-03 01:08 UTC): HOLDS
Cell-targeting adversary re-optimised against adapted frames (ubinc_ad.py, ADAPT=2, T = 0.999, 3,000 training frames, fresh 5,000
adapted frames): from scratch 0.175 / 0.136 (60,000 steps), 0.149 / 0.160 (120,000 steps, training frames refreshed every 10,000); from
adv740 0.178; from star0 still running (training 0.127).  Max observed adapted E_0.999 = 0.178 (vs Haar 0.31–0.39 for the same adversary
class): room ×5.6 instead of ×2.6 (NUMERICAL, estimates).  Contact pairs contribute exactly 0 (Lemma A).
Assessment: this removes the contact star as the extremal structure but does NOT meet the NOGO reopening trigger for the parked UB route
('a first-order union bound for 120°-arc families over C^{1,1} surfaces, or an off-sphere capacity'): the recorded method barriers lose
factors ×10–25 (ub/MACHINERY.md), more than ×5.6.  Recorded as data for a future UB attempt, not as a reopening.

## Where the adapted E lives (2026-12-03 01:32 UTC; ub_adapt.py, 3,000 frames, T = 0.999)
| set | Haar E | adapted E | adapted, sphere–sphere pairs | adapted, pairs with an interior point |
|---|---|---|---|---|
| adapted adversary s201 (379 pts) | 0.258 | 0.165 | 0.099 | 0.137 |
| adapted adversary s204 (912 pts) | 0.327 | 0.176 | 0.097 | 0.159 |
| adapted adversary s206 (825 pts) | 0.268 | 0.175 | 0.084 | 0.174 |
| star0 (1,503 pts) | 0.361 | 0.075 | 0.075 | 0 |
(cells can hold both kinds; the columns overlap.)  Reading: adaptation removes the contact star (the extremal structure of the
spherical tube capacity, where cap's capacity is tight) and leaves an OFF-SPHERE-dominated remainder — exactly the stratum where no
capacity is known (cap §7).  So adaptation raises the room (×5.6) but moves the difficulty to the trigger's second clause ('an
off-sphere capacity'); it does not supply either clause.  Decision for the review: not a reopening trigger by itself; if UB is
reopened for another reason, use μ_M (it removes the spherical extremal term for free).

## Side check: FIXED contact-dependent fans above r = 0.3 (fixfan2.py, 2026-12-03 01:08 UTC)
For equilateral contacts at r = 0.305, every frame tried (random and locally optimised) has a cell whose intersection with the outer body
Ω(r) = B(0,√r) ∩ ⋂ B(p_k,1) contains the full long diagonal 2√r·sin 65.9° = 1.0083 (SLSQP from the opposite-edge-midpoint starts), so a
unit pair lies in one cell: fixed central fans fail just above 0.3 (NUMERICAL).  Mechanism: a fixed fan works iff every cell's three long
diagonals lose an endpoint to the excluded zone ⋃_k cap(−p̂_k, 180° − 2 arcsin(1/(2√r))); the 10 edge midpoints with 'opposite in a cell'
form the Petersen graph, whose minimum vertex cover (6) is the edge-midpoint set of one cell.  (An earlier sampled value 0.977 was a
sampling artefact — the same trap as N2–N7.)

## Lemma CZ — contact-zone exclusion for anchored fans (PROVED, 2026-12-03 02:10 UTC; reviewed, wording fixed)
Setting r = 1/3, R = 1/√3, anchored frame V(0, β) (V_k = (√(5/6) p̂_k, (cos β, sin β)/√6), k <= 3; V_4, V_5 ∈ Π), closed cells
C_k = {x : ⟨x, V_k⟩ >= ⟨x, V_j⟩ ∀ j}, T_k = C_k ∩ S³.
- (depth) cap(p̂_k, δ) ⊂ int T_k for δ < δ0 := arcsin(1/√3) = 35.26° (k <= 3): the wall normals V_k − V_j make sin-distance
  ⟨p̂_k, n̂⟩ = √3/2 (j <= 3, 60°) and √(5/6)/√(5/2) = 1/√3 (j = 4, 5, 35.26°) with p̂_k.
- (reach) max_{v ∈ T_k} ∠(p̂_k, v) = 90° (k <= 3): C_k = cone(−V_j, j != k) (⟨−V_j, V_k − V_i⟩ = (5/4)δ_ij), T_k = C_k ∩ S³, and
  ⟨p̂_k, −V_j⟩ ∈ {√(5/6)/2, 0} >= 0; −V_4 attains 90°.
- (angle) x, z ∈ B̄(0, R) minus the origin, |x − z| >= T0 >= R ⟹ ∠(x̂, ẑ) >= γ(T0) := 2 arcsin(T0/(2R)) (T0 <= 2R; with a = |x|,
  b = |z|, d = |x − z| >= R the cosine-law expression has a-derivative (a² + d² − b²)/(2a²b) > 0, likewise in b, so
  cos∠ <= 1 − d²/(2R²)); z = 0 is impossible when T0 > R (|x| <= R), and the lemma's threshold forces T0 > R.
**Lemma CZ.** If δ < δ0 and γ(T0) > 90° + δ (i.e. T0 > 2R sin(45° + δ/2)), then for every β no closed cell C_m contains x, z ∈ B̄(0, R)
with |x − z| >= T0 and ∠(x̂, p̂_k) <= δ for some k.  Proof: x̂ ∈ int T_k, so C_k is the only closed cell containing x; if ẑ ∈ T_k then
∠(p̂_k, ẑ) <= 90° by (reach), but ∠(p̂_k, ẑ) >= ∠(x̂, ẑ) − δ >= γ(T0) − δ > 90°.  ∎
**Corollary CZ (a class with an explicit uniform margin).**  Every admissible X at r = 1/3 whose pairs at distance >= T0 all have an
endpoint within angle δ of a contact direction is split by EVERY anchored fan (any β; boundary points assigned to any incident cell)
with all same-part distances < T0 (for compact X each part is compact, so its diameter is < T0).  Thresholds 2R sin(45° + δ/2):
0.94588 (δ = 20°), 0.97387 (δ = 25°), → 1 as δ ↑ 30°.  Reviewer (2026-12-03 02:20 UTC): GAPS on wording only (set identity, origin case,
diameter vs pair bound, threshold digits) — fixed here.
(This quantifies UB.md's one-liner 'symmetric fans with α = 0 never capture contact pairs' to 25° cones.  It does NOT cover the contact
star's Σ-internal pairs, so its class is narrow; it removes the near-contact part of any union bound over anchored fans.)
