# Exact adversaries for the union bound UB (a research track → agent ub, a research track; 2026-12-02 18:49 UTC)

E_T(X) = expected number of closed cells of a Haar-random central simplex fan (apex = circumcentre) that contain two points of X at
distance ≥ T. UB(1): E_1(X) < 1 for every compact X of diameter 1 at circumradius² r. Labels: EXACT (set defined exactly) / NUMERICAL.

## 1. The compact contact star — largest known E_1 at r = 1/3
- **Set (EXACT, compact):** R² = 1/3, unit triangle p, q, r on the circle of radius R in a 2-plane W (centred at 0);
  X_0 = {p, q, r} ∪ Σ_p, Σ_p = {x : |x| = R, |x − p| = 1} = {x : |x|² = 1/3, ⟨x, p̂⟩ = −√3/6}, a round 2-sphere of radius ½ centred at
  −(√3/6)p̂ (q, r ∈ Σ_p). diam X_0 = 1 (antipodal points of Σ_p are exactly 1 apart, p is 1 from all of Σ_p); circumradius R; the
  triangle p, q, r is a 3-contact representation (Open3 at r = 1/3).
- **Diametral pairs:** (p, y), y ∈ Σ_p (central angle 120°), and the antipodal pairs of Σ_p (central angle 120°). Nothing else.
- **E_1(X_0) = 0.405 ± 0.003 (NUMERICAL, exact per-rotation tests, 40,000 Haar fans; cex4/star_exact.py):**
  0.2027 = P(the cell containing p̂ contains a direction at angle ≥ 120° from p̂) (NNLS projection onto the cell cone; = open3b's
  q*(120°) = 0.2025) plus 0.2025 = P(the cell containing −p̂ contains an antipodal pair y, y* of Σ_p) (with w_j = u_k − u_j: c = −p̂ in
  cell k and the 4-slab polytope {e ⊥ c : |⟨e, w_j⟩| ≤ ⟨c, w_j⟩/√3} reaches the unit sphere). The two parts are different cells
  (p̂ and −p̂ never share a cell); they agree within error — possibly an identity E_1(X_0) = 2q*(120°).
- Room for UB(1) at r = 1/3: factor 1/0.405 = 2.47. Finite samples UNDER-estimate it at T = 1 (the antipodal pairs of Σ_p are
  missed): 20,000 points of Σ_p give 0.41 (T = 0.999) but only 0.33 (T = 0.99999) with the older non-Haar sampler.
- **Along the row (EXACT family, 2026-12-02 19:27 UTC; cex4/star_family.py):** for 0.3 ≤ r ≤ 1/3 let θ_r = 2 arcsin(1/(2√r)) (central angle
  of a chord of length 1 on the circumsphere; 131.81° at r = 0.3, 120° at 1/3) and
  X_0(r) = {p, q, r} ∪ S_p(r) ∪ ∂Cap(−p̂, θ_r/2),
  S_p(r) = circumsphere points at angle θ_r from p (a 2-sphere of angular radius 180° − θ_r about −p̂), ∂Cap(−p̂, θ_r/2) =
  circumsphere points at angle θ_r/2 from −p̂. All cross angles are ≤ θ_r for θ_r ≥ 120° (p–cap 180° − θ_r/2; q, r–cap ≤ 60° + θ_r/2;
  q, r–S_p ≤ 240° − θ_r; S_p–cap ≤ 180° − θ_r/2; S_p internal ≤ 360° − 2θ_r), so diam = 1, circumradius √r, 3 contacts (sampled
  check: max distance 1.000000000000). At r = 1/3 both spheres are Σ_p (the contact star). Diametral pairs: (p, S_p(r)) and the
  antipodal pairs of the cap boundary; no others for r < 1/3. Hence **E_1(X_0(r)) = q*(θ_r) + s*(θ_r)**, q*(θ) = P(cell of a
  random u reaches angle ≥ θ from u), s*(θ) = P(cell of a random c contains c cos(θ/2) ± e sin(θ/2) for some unit e ⊥ c).
  NUMERICAL (50,000 uniform directions, fixed closed-form fan, exact per-sample tests):

  | r | 0.30 | 0.305 | 0.31 | 0.315 | 0.32 | 0.325 | 0.33 | 1/3 |
  |---|---|---|---|---|---|---|---|---|
  | θ_r | 131.81° | 129.74° | 127.80° | 125.97° | 124.23° | 122.58° | 121.01° | 120° |
  | q*(θ_r) | 0 | 0.0010 | 0.0059 | 0.0207 | 0.0558 | 0.1059 | 0.1613 | 0.2017 |
  | s*(θ_r) | 0 | 0.0057 | 0.0220 | 0.0470 | 0.0838 | 0.1289 | 0.1720 | 0.1988 |
  | E_1(X_0(r)) | 0 | 0.007 | 0.028 | 0.068 | 0.140 | 0.235 | 0.333 | 0.400 |

  (standard errors ≤ 0.003; at r = 1/3 the star_exact.py run gives 0.405 ± 0.003.) This dominates every finite-set row scan I know
  (open3b at T = 0.999: 0.006 at r = 0.31, 0.07–0.08 at 0.32, 0.14 at 0.325, 0.25 at 0.33, 0.31 at 1/3). E_1(X_0(r)) is continuous
  in r; the bare star {p} ∪ S_p(r) alone has only q*(θ_r) (it loses the internal pairs for r < 1/3).
- **CERTIFIED lower bound (cert_star2.py, outward-rounded intervals; reduction and v2 certificate reviewed NO GAPS, 2026-12-02 21:37 UTC):** E_1(X_0) ≥ 0.36571
  at r = 1/3. Monte Carlo with exact tests (2,000,452 directions): q*(120°) = 0.20278 ± 0.00028, s*(120°) = 0.20096 ± 0.00028,
  E_1(X_0) = 0.40373 ± 0.0004 (so 2q*(120°) = 0.4056 slightly over-states the star).
- **Samples for other evaluators:** cex4/x0r_points.py r N OUT.npy (contacts first; cap rows in exact antipodal pairs);
  sets/X0r_{0.31, 0.32, 0.33, 0.3333333333333333}.npy (8,003 points each, max distance 1.000000000000). Finite samples
  under-estimate E_1 (ub_eval.py at T = 1 − 10⁻⁶: 0.100 / 0.299 / 0.365 at r = 0.32 / 0.33 / 1/3 against the exact 0.140 / 0.333 / 0.400).
- **Rigidity at r = 1/3 (EXACT, elementary):** a 2-sphere of diameter 1 on the circumsphere (cap boundary of angular radius 60°
  about c) is compatible with the contacts only if each contact is within 60° of c or antipodal to it — c ∈ {−p̂, −q̂, −r̂}; two
  different such spheres, and two full corner stars, are never compatible; for r < 1/3 the full cap ∂Cap(−p̂, θ_r/2) excludes every
  point at angle θ_r from q or r (triangle inequality: θ_r − 60° > θ_r/2). So the cheap ways to add a third "unit" (≈ 0.2) are closed.

- **Mixtures and 3-parameter families do not beat X_0(r) (NUMERICAL, 2026-12-02 20:06 UTC):** atoms_search.py (partial corner stars + partial cap
  spheres at all three contacts, 360 patches, greedy + seeded restarts + swap search) returns X_0(r) at one contact for r = 0.31 …
  1/3. Lens sets X_c = contacts ∪ (B(c, ½) ∩ Ω₃) (a 3-parameter family of antipodal chords through c; lens_family.py): E_1 = 0.24 /
  0.27 / 0.31 / 0.35 at |c| = 0.25 / 0.27 / 0.28 / 0.286 along −p̂ (→ the star at |c| = 1/√12), ≤ 0.21 in other directions.

- **Other contact types at r = 1/3 (P-CT):** continuum partial corner stars on the inscribed regular tetrahedron / 5-simplex:
  E_1 = 0.221 / 0.236 (± 0.005). **Two Σ-spheres (two_sigma.py):** chords of two diameter-1 2-spheres on the circumsphere with
  centres ≥ 5° apart form a conflict graph with a perfect matching: at most one sphere's worth of chords survives (δ = 1°:
  2,809 + 265), and the union carries the E_1 of one Σ-sphere.

## 2. Other sets (NUMERICAL, cex4/ub_eval.py, 3,000 fresh Haar fans, closed cells, T = 0.999)
| set (cex4/) | points | E(0.999) |
|---|---|---|
| sets/star_p0_5000.npy (5,000-point sample of Σ_p + contacts) | 5,003 | 0.413 |
| aws/skel_d3b_Y.npy (greedy crux completion) | 13,118 | 0.253 |
| aws/cb_s2_Y.npy / cb_s1_Y.npy (greedy completions) | 11,933 / 11,454 | 0.183 / 0.105 |
| aws/rb_star_X.npy (continuum blocking adversary from the star, stuck) | 430 | 0.223 |
| aws/rb_c0999_X.npy (continuum blocking adversary, T = 0.999) | 77 | 0.165 |
| sets/C15star.npy (open3b's C15*) | 15 | 0.093 |
| sets/tstar_r333.npy (certified T* set, t(X) ≥ 0.902793) | 46 | 0.081 |
| open3's 435-point Lemma X set | 435 | 0.031 |

## 3. What a counterexample to UB(1) at r = 1/3 would need (falsifier's reading, cex4/falsifier_fans.md)
Capturable diametral pairs have central angle 120°–131.8° and both radii ≥ 0.5178; at relative-interior points of K ∩ S(0, R) the
partner is at 180°, so only rims and corners contribute; two full stars are incompatible. Continuum blocking adversaries stall with
≥ 80 % of rotations good. No set with E_1 > 0.41 is known.

Scripts: star_exact.py (compact star, exact tests), ub_eval.py (finite sets), rot_block.py + stuck_check.py (continuum blocking),
ub_max.py / ub_max2.py (greedy E maximisers). All use a Haar sampler with the QR sign fix and a closed-form regular simplex.

## 4. Independent re-checks of other agents' exact adversaries (2026-12-02 20:09 UTC)
Scripts written without reading the authors' verifiers: cex4/check_low5.py (integer-row sets: exact admissibility in int64 / Fractions,
λ > 0 by an exact linear solve, E_T with my Haar sampler and closed-form simplex) and cex4/check_low5_star.py (rational unit-pair sets:
all squared distances in big integers, unit pairs exactly 1, E_1).
| file (low5/exact/) | exact check | my estimate (Haar fans) | low5's value |
|---|---|---|---|
| ub_drq0372.json (r = 0.372, 1,318 points) | VERIFIED (max distance 0.99999986) | E_0.999 0.878 ± 0.009, **E_0.99 1.160 ± 0.011**, E_0.97 1.72 (10,000) | 0.880 / 1.167 / 1.74 |
| ub_drq0372_w3.json (r = 0.372, 2,114 points) | VERIFIED | E_0.999 0.911 ± 0.010, **E_0.99 1.226 ± 0.011** (10,000) | 0.911 / 1.237 |
| star2_drq0372.json (r = 0.372, 359 points, 354 exact unit pairs) | VERIFIED (no pair > 1; exactly the listed unit pairs; λ > 0) | **E_1 0.779 ± 0.006** (20,000) | 0.782 ± 0.005 |
So UB with an explicit 1 % margin (E_0.99 < 1) is false at r = 0.372 on an exact set (CERTIFIED admissibility, NUMERICAL E), and
sup E_1 ≥ 0.78 there.
