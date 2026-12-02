# Exact adversaries for the union bound UB (cex4 → agent ub, open3b; 2026-12-02 18:49 UTC)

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
- **Along the row:** for r < 1/3 the star {p} ∪ Σ_p(r) (points of the circumsphere at distance 1 from p, angle θ_r = 2 arcsin(1/(2√r))
  from p̂) is still admissible, but the antipodal pairs of Σ_p(r) are SHORTER than 1, so E_1 = q*(θ_r) only: θ_r = 131.8° at r = 0.3
  (E_1 = 0, Theorem E), 127.8° at 0.31, 124.3° at 0.32 (q* ≈ 0.05; q*(121°) = 0.164, q*(125°) = 0.038, cex4/qstar_check.py), 120° at 1/3. E_1 jumps at r = 1/3 (upper semicontinuous).
  For r > 1/3 the full star is not admissible (antipodal points of Σ_p(r) are > 1 apart).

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
