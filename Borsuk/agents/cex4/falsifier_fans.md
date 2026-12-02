# Falsifier report: can compatible far pairs block every central fan? (cex4, 2026-12-02 17:40 UTC)

Question (review 1617, START 1): is there a compact admissible crux set X (r = 1/3) such that EVERY rotation Q ∈ O(4) has a closed
cell of the central simplex fan F_Q containing two points of X at distance ≥ T (T = 1: exact diametral pairs)? Such an X refutes
CF0 and open3b's UB(1)/row route; E_T(X) ≥ 1 alone already refutes UB(T). Labels: PROVED / NUMERICAL. Verdict: **no such X is in
sight; the best compact set found (the contact star) blocks ≈ 33 % of rotations and has E_1 = 0.405 ± 0.003 (exact per-rotation test).**

## 1. Facts (PROVED, elementary)
- Shell: a same-cell pair with |x − y| ≥ T has both radii ≥ √(T² − 5R²/9) − 2R/3 (0.5178 at T = 1) — from the cell angle
  u·v ≥ −2/3 (open3b/UB.md).
- Rim: if K ⊇ X is a completion inside B̄(0, R) and x lies in the relative interior of K ∩ S(0, R), the normal cone of K at x is {x̂},
  so the diametral partner of x is x − x̂ at central angle 180° — never in one cell. Capturable diametral pairs (central angle
  120°–131.8°) come only from the rim of the spherical part and from corners (contact stars).
- A full block at T means: best central fan of X ≥ T.

## 2. Measurements (NUMERICAL; scripts in cex4/)
| test | result |
|---|---|
| best central / general fan on every hard set (T* sets, completions, C15*, Lemma X set) | = t(X) ≤ 0.9036 (fan_eval.py) |
| fan CEGAR, 10 runs × 400 adversarial points (fan_cegar.py) | best fan never above the seed's t(X) |
| continuum blocking, monotone growth with exact placements (rot_block.py) | stuck at fresh Haar P(good) 0.914 / 0.903 (contacts, T = 1 − 10⁻⁶), 0.797 (contact star), 0.929 (tstar_r333), 0.850 (T = 0.999) |
| stuck states, 40,000 admissible sample points (stuck_check.py) | 24–28 of 30 good rotations unblockable by ANY admissible point or pair |
| E_T on completions / T* sets / C15* / Lemma X set (ub_eval.py, T = 0.999, Haar) | ≤ 0.253 |
| compact contact star X_0 = contacts ∪ Σ_0, exact per-rotation test (star_exact.py, 40,000 Haar fans) | E_1 = 0.405 ± 0.003 = 0.2027 (cell of p reaches 120°) + 0.2025 (cell of −p̂ holds an antipodal pair of Σ_0) |
| greedy E-maximisers (ub_max.py; ub_max2.py with 150–300 random vertices and exact partner spheres) | 0.167 fresh; 0.06 |
| random FINITE families (block_csp.py, verified) | blocked for M ≤ 16 (T = 0.99), M ≤ 12 (T = 0.999) — tailored easy sets, says nothing about O(4) |

Note: values before 17:55 UTC used a non-Haar sampler (QR without the sign fix); corrected values above.

## 3. Reading
- Every route to a block runs into admissibility: a full 120°-sphere Σ_v forces all other points into the lens it bounds, two full
  stars are incompatible, and once a few dozen capturable pairs are placed most good rotations admit no further admissible
  blocking point or pair.
- Pairs with central angle above 125° are captured with probability ≤ 1.7·10⁻⁴ each, so interior (non-spherical) pairs add little.
- What would change the verdict: a compact X with a 3-dimensional family of near-120° diametral pairs spread over O(4)-inequivalent
  positions (e.g. a body whose boundary near the circumsphere has normals tilted ~29°, partners at ~122.6°); none of the tested
  completions has it. If one appears with fresh P(good) → 0, the plan is: exact rational set + interval box cover of O(4).
