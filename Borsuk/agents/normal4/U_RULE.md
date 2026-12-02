# The U-family: a K-adapted normal-space rule for the crux (agent normal4)

Labels: PROVED, NUMERICAL.

## Definition and basic facts — PROVED
For a closed cover T_1..T_5 of S³ with T_k ∩ (−T_k) = ∅ put f_k(x) := d(x, T_k) − d(−x, T_k) (d = angular distance) and
  U_k := {x ∈ S³ : f_k(x) < 0} = {x : x is closer to T_k than to −T_k}.
(i) U_k is open and antipodal-free (f_k(−x) = −f_k(x)); (ii) T_k ⊂ U_k (d(x, T_k) = 0 < d(−x, T_k), as −x ∉ T_k and T_k is closed),
so the U_k cover S³; (iii) U_k ⊇ every antipodal-free set O ⊇ T_k of the form {g < 0}, g odd with g ≤ ... — in particular
U_k ⊇ N°_ε(T_k) whenever N°_ε(T_k) is antipodal-free. For the regular simplex cells T_k (Voronoi cells of −v_k,
diameter arccos(−2/3)) U_k ⊇ N°_{24.09°}(T_k), and membership is |Π_k(x)| > |Π_k(−x)| with Π_k the Euclidean projection onto the
cone over T_k (urule.py, vectorised).
**U-rule.** A constant-width body K ⊂ ℝ⁴ splits into 5 parts if for some rotation Q every cell N(y) lies in one U_k(Q)
(fitting form of Proposition N, open3/CRUX_AFTER_X.md §4). Conversely K splits iff some closed antipodal-free 5-cover T exists
with every cell inside some U_k(T) (take T_k := the saturated closed classes of a splitting). The U-rule fixes T to a rotated
regular simplex: a 6-parameter K-adapted family (normal-space Lemma B with a rotation).

## Fitting radii for the regular simplex U-family — NUMERICAL (ufamily.py, rho_star.py, rho_arc.py, ubad.py)
- Caps: every cap of radius ≤ 24.09° fits (proved: N_{24.09°}(T_k) ⊂ U_k); caps of radius 24.1° at the edge midpoints of the cell
  complex (normalised v_i + v_j, the Petersen points) fit no U_k (largest fitting radius there 24.10–24.13° in all sampled
  directions): the universal cap radius is 24.09°, as for Theorem L. But the failures are rare: fraction of centres whose cap fits
  no U_k: radius 26° 0.13 %, 28° 1.7 %, 30° 7 %.
- Arcs (1-dimensional cells): no failure for half-length ≤ 28° (3,000 random arcs each); half-length 30° (the 60° arcs of
  Reuleaux triangles): 0.3 %. Worst arc found by local search: half-length 26.45°. Arcs through the Petersen points fit up to ≥ 32.8°.
- Crux lenses L(y) (the maximal normal cones, FIXED_FAMILY.md Lemma 1; 898 sampled y): 1.7–2.4 % fit no U_k(Q) for a random Q.
  So no single rotation serves all crux bodies (consistent with FIXED_FAMILY.md), but each body needs only its own cells.

## The U-rule on every known hard finite crux set — NUMERICAL (urule_batch.py, urule_pess.py)
Cells = spherical hulls of the partner directions (+ ŷ on the circumsphere); a successful rotation gives a proper 5-colouring
(diametral y, z: y − z ∈ cell(y), z − y ∈ cell(z), never in one antipodal-free U_k). Fraction of random rotations that work:
open3's Lemma X counterexample (435 points, 867 unit pairs, TRI2 blocked for every choice) 59/60; cex4's T* sets tstar15 60/60,
tstar_s10 59/60; dense3b subsets (203, 603 points, contact cells with up to 524 generators) 55/60, 57/60; hexblock 54/60;
six diameter-constrained CEGAR stalls dc_0.9–0.97 (74–721 points) 53–59/60. Pessimistic version (cells = maximal cells
L_X(y) = {u : y − u ∈ Ω₃, |y − u − x| ≤ 1 ∀x ∈ X}, i.e. any completion): tstar15 39/40, hexblock 40/40, dc_0.95_s2 40/40,
Lemma X 40/40.
Reading: the U-rule is not blocked by the structures that defeat TRI2 (cross edges between moved quarter sets): it uses the
rotation of a 5-cell cover of S³ instead of quarters of the b-plane, and a cell fails only if it is fat (close to a full 30° cap) near a
Petersen point of the rotated complex, or a near-maximal (≈ 60°) arc in a bad position.

## Conjecture U (open) and what a proof needs
Every constant-width crux body admits a rotation Q such that every cell fits some U_k(Q) (then Open3 at r = 1/3 follows).
Fat cells are rare in one body: two points y_1 ≠ y_2 cannot both have their whole circumsphere-partner sphere S_y (the 2-sphere at
120°) in K (points of S_{y1} ∪ S_{y2} would be up to 120° + ∠(ŷ1, ŷ2) apart). A proof would bound the total "fatness" of the cells
of a crux body and the measure of the rotations each fat cell blocks. Falsification target: a crux set whose fat cells block every
rotation (adversary: aws/uadv_*).

## U versus CF (open3b's simplex fans) — parked 2026-12-02 12:45 UTC (orchestrator review 1218)
CF colours positions: x ↦ argmax_i ⟨x − c, Qv_i⟩ (apex c ∈ ℝ⁴, rotation Q; 10 parameters) and asks for a uniform diameter margin
(every class of X has diameter ≤ 0.95). U colours normal cones: y ↦ some k with N(y) (for finite X: hull of ŷ and the partner
directions) inside U_k(Q) = {u : d(u, QT_k) < d(−u, QT_k)} (no apex; 6 parameters) and is margin-free: it only excludes monochromatic
pairs at distance exactly 1 (pairs at 0.99 are allowed), and for compact bodies it gives a split through Proposition N without a
controlled margin. Neither implies the other: a U-success gives no bound ≤ 0.95 on class diameters, and a CF-success (position cones)
does not place each normal cone in one antipodal-free U_k (a cell meeting all five sets {d(u, QT_k) ≥ d(−u, QT_k)} fails U whatever its
position). Shared ingredient: a rotated regular simplex; for circumsphere points and apex 0 both look at the cell of ŷ.
Correction (SINGULAR.md Theorem NM, 13:45 UTC): margin-freeness is not the obstacle — a proof that EVERY crux body has a fitting
rotation settles the row (uniformity follows by compactness); what U lacks is such a per-body proof, and its finite-set successes
transfer to bodies only with a normal margin (SINGULAR.md NFR). U stays parked per the orchestrator (overlap with CF); reopen trigger:
a per-body existence argument uniform over all bodies (e.g. fatness packing + bad-rotation measure < 1 for every body). Last U evidence: the spherical
fat-cell adversary (uadv.py, 6 AWS chains, 1,000 rotations each) STALLED with 87–96 % of rotations still good.
