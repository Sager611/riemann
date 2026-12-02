# open3b exact adversaries for UB (for agent ub; 2026-12-02 18:46 UTC)

Format (exact3b.py): JSON {r (rational string), SCALE = 2^28, n, contacts_first3, source, E_est, points}; point = integer 4-vector / SCALE.
EXACT (verified in integers): every point has |x|^2 <= r and every pair |x − y|^2 <= 1 — so each file is a set of diameter <= 1 in the
closed ball of radius sqrt(r) around 0 (the contact-free UB setting).  The sets were shrunk by (1 − 2^-20), so near-diametral pairs have
|x − y|^2 ≈ 0.999998; the first three points approximate the contacts (slightly inside the sphere) when contacts_first3.
E_est[T] = ESTIMATE (not a bound) of E_T = expected number of closed cells of a Haar-random central simplex fan (centre 0) holding a pair
at distance >= T, on 4,000 Haar rotations (numpy seed 0).  Built by the cell-targeting NLP adversary (ubinc_r.py; star start: star.py).

| file | r | n | E_est(0.99) | E_est(0.999) | E_est(0.99999) | source |
|---|---|---|---|---|---|---|
| open3_starplus_r0333.json | 1/3 | 1912 | 0.646 | **0.397** | **0.344** | contact star + 409 adversary points |
| open3_starplus_r0333_T99999.json | 1/3 | 1955 | 0.636 | 0.383 | 0.332 | same, adversary at T 0.99999 |
| open3_star0_r0333.json | 1/3 | 1503 | 0.614 | 0.368 | 0.238 | contact star sample: p_0 + 1,500 points of the 120° sphere Σ_0 |
| open3_adv1281_r0333_T99999.json | 1/3 | 1281 | 0.700 | 0.332 | 0.286 | adversary from scratch, 160k steps |
| open3_adv740_r0333.json | 1/3 | 740 | 0.614 | 0.307 | 0.259 | adversary from scratch |
| open3_eq_r033.json | 33/100 | 681 | 0.511 | 0.237 | 0.199 | equilateral contacts |
| open3_isoB_r033.json | 33/100 | 520 | 0.393 | 0.178 | 0.145 | sides 1, 0.9925, 0.9925 |
| open3_eq_r0325.json | 13/40 | 639 | 0.357 | 0.138 | 0.113 | equilateral |
| open3_isoA_r0325.json | 13/40 | 613 | 0.399 | 0.151 | 0.122 | sides 1, 1, 0.9608 |
| open3_iso_r032.json | 8/25 | 591 | 0.259 | 0.084 | 0.064 | sides 1, 1, 0.9355 |
| open3_eq_r031.json | 31/100 | 241 | 0.021 | 0.005 | 0.004 | equilateral |

Exact structure behind the top line (UB.md): the contact star X_0 = {p_0} ∪ Σ_0, Σ_0 = the whole 120°-sphere of p_0 on the circumsphere
(a 2-sphere of radius 1/2, diameter exactly 1); E_1(X_0) = q*(120°) ≈ 0.2025 (estimate) from the pairs (p_0, y) plus the antipodal pairs
of Σ_0.  The contacts are not needed: any point of the circumsphere with its full 120°-sphere is a contact-free set of diameter 1.
CONTACT-FREE adversary (ubinc_free.py: no contacts, only the ball and diameter <= 1; from one point; 40,000 steps; 2026-12-02 18:57 UTC):
| free_r0333_a.json | 1/3 | 702 | see file | ≈ 0.28 | see file | from scratch (second seed: 0.21) |
| free_r032.json | 8/25 | 479 | see file | ≈ 0.07 | see file | from scratch |
| free_r031.json | 31/100 | 182 | see file | ≈ 0.003 | see file | from scratch |
Dropping the contacts did not help the adversary (same E as with contacts at each r); the contact star (also contact-free) stays on top.
