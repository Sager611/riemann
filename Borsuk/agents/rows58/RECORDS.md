# rows58 records (numerical; P-TOP and P-UB dropped by review 2026-12-04_1212 — records only, no decision rides on them)

## TOP: contact cells near Jung (topcell.py; SLSQP over contacts + two cell points, analytic Jacobians; remote top1,
40 starts × 2 perturbation scales per (n, r); cell = nearest-contact cell ∩ ⋂ B(p_j, 1), as Settle4.P7Cell)
Max squared cell diameter found (numerical lower bounds on the true maximum):

| n | Jung | row floor (n−1)/(2n) | r → max diam² |
|---|---|---|---|
| 4 | 0.4 | 0.375 | 0.385 → 0.9428; 0.381 → 1.0816 (sanity: known numerical threshold 0.3830) |
| 5 | 0.41667 | 0.4 | 0.416 → 0.835; 0.414 → 0.851; 0.412 → 0.872; 0.41 → 0.900; 0.405 → 1.035 |
| 6 | 0.42857 | 0.41667 | 0.428 → 0.908; 0.426 → 0.927; 0.424 → 0.956; 0.42 → 1.082 |
| 7 | 0.4375 | 0.42857 | 0.437 → 0.954; 0.435 → 0.978; 0.433 → 1.018; 0.43 → 1.220 |
| 8 | 0.44444 | 0.4375 | 0.444 → 1.004; 0.443 → 1.016; 0.442 → 1.033; 0.44 → 1.095 |

Numerical contact-cell thresholds: n = 5 in (0.405, 0.41), n = 6 in (0.42, 0.424), n = 7 in (0.433, 0.435); n = 8 fails
already at 0.444 (Theorem A(8) exactly critical). Regular-simplex cell diam² (Theorem A margin) ≈ 0.83 / 0.90 / 0.95 for
n = 5 / 6 / 7. At the row floor two contacts may merge (diam² 2.3–2.4 there: degenerate configurations).

## UB: full contact star at r = 1/3 (star_E1.py, exact per-sample tests, 20,000 directions; ub_const.py 200,000)
X_0 = {p_0} ∪ Σ_0, Σ_0 = {|x|² = 1/3, ⟨x, p_0⟩ = −1/6} (radius 1/2, contains p_1, p_2). Only the cell of p_0 (event A:
a direction ≥ 120° from p_0 in it) and the cell of −p_0 (event B: an antipodal pair of Σ_0 in it; vertex enumeration of
the slab polytope) can be bad, so E_1 = P(A) + P(B).

| n | q*_n(120°) = P(A) | P(B) | E_1(X_0) | P(no bad cell) | single pair p_n(120°) |
|---|---|---|---|---|---|
| 4 | 0.201 | 0.203 | 0.404 (60,000 directions; cex4: 0.4037 ± 0.0004) | 0.67 | 0.0033 |
| 5 | 0.337 | 0.333 | **0.672** | 0.50 | 0.0027 |
| 6 | 0.470 | 0.439 | 0.909 | 0.37 | 0.0021 |
| 7 | 0.586 | 0.541 | **1.129** | 0.26 | 0.0017 |
| 8 | 0.684 | 0.618 | **1.297** | 0.19 | 0.0015 |

Reading: the plain union bound UB(1) for Haar central fans is false at r = 1/3 for n = 7, 8 (numerical, explicit set);
for n = 5 the star leaves room ×1.49. Full-star capture q*_n(θ) at the row tops θ = 109.47° (3/8), 104.48° (2/5):
n = 5: 0.718, 0.835; n = 8: 0.933, 0.976.
