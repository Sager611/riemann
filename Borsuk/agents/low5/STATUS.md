WORKING
UTC 2026-12-02 11:35 (date -u)
Node: Open5 bottom — five contacts, 3/10 ≤ r ≤ 3/8, no 3-/4-contact representation.

Results so far
- PROVED (SNAP.md; reviewer 11:10 UTC: no gap in Steps 1–5, corollary geometry, compactness; presentation fixes applied):
  Lemma SNAP + Corollary SNAP5. d := dist(o, ∂Δ) = min_m λ_m h_m ≤ R λ_min/(1 − λ_min) ≤ R/4. A homothety of ratio 1 − ε*(r, d)
  (ε* ≈ 0.72 d) maps K into a 3-/4-contact set; so K splits if ε* < 1 − 𝒯 (𝒯 = best-cover margin of 3-/4-contact sets).
  Consequences: (i) the light-contact boundary of Open5 is not an independent obligation (uniform cutoff δ₀ = 0.1359 / 0.0684 /
  0.0412 for 𝒯 ≤ 0.90 / 0.95 / 0.97); (ii) complete reduction: 𝒯(0.28125) ≤ 0.887 ⇒ all of Open5 (r ∈ [0.3, 0.4]);
  (iii) same for Open4 → Open3 (3-contact margin ≤ 0.854–0.865).
- CERTIFIED (exact rationals, falsify5.py + independent verify5.py: VERIFIED): contact cells and powd:β (β = 0.15, 0.25, 0.35)
  FAIL in the deep bulk: one configuration at R = 5592405/2²⁴ ≈ 1/3 with λ = (0.174, 0.182, 0.184, 0.239, 0.221),
  dist(o, ∂Δ) = 0.116 (max possible R/4 = 0.144); outer-body cell diameters 1.047 / 1.052 / 1.055 / 1.058.
  Files fals/bulk0333_{cc,powd_0.15,powd_0.25,powd_0.35}.json, conf_bulk0333.json.
- NUMERICAL (geom5.py, fastdiam.c, bulkmap.py): regular contacts: contact cells = √(10r/3) on (0.3, 0.310], fail up to r ≈ 0.3204
  (1.0165 at 0.31), pass above (0.979 at 1/3, 0.913 at 3/8); best rotated central fans at the regular configuration ≈ 0.997
  (r = 0.3), ≥ 1.005 (0.305), ≥ 1.007 (0.31) (noisy optimiser; rechecks). Random bulk configurations (60 at r = 0.31, 60 at 1/3):
  contact cells and powd:β all ≥ 1.03 (max 1.15), even at d = 0.116.
- P2 (rotated fan near 3/10) FALSIFIED numerically beyond r ≈ 0.302 at the regular configuration; P3 r_c = 0.3204 (edge of the
  predicted [0.32, 0.35]); P4 open (optimised rules pending).

Prediction and stop trigger (before the AWS grid frontier1, 960 runs, 12 processes):
- P5: for each r the fixed rules fail on {d ≥ d0} for every d0 below a frontier d*(r): contact cells d*_cc(1/3) ∈ (0.125, 0.14),
  d*_cc = ∞ (fail even at regular) for r < 0.3204; powd:β frontiers within 0.01 of d*_cc. Hence SNAP + contact rules give
  Open5 from a 3-/4-contact margin T₀ = 1 − ε*(d*) ≈ 0.90–0.91 (not much better than the complete reduction, 0.887).
  Stop: the grid (≤ 1 h on AWS). No larger grid unless the frontier is non-monotone in d0.

Files: SNAP.md, snapnum.py, snapnum2.py, geom5.py, fastdiam.c + fd.py, bulkmap.py, bestrule.py, frontier.py, falsify5.py,
verify5.py, run_jobs.sh, jobs_frontier1.txt, fals/, conf_bulk0333.json.
Next: frontier grid on AWS; optimised power/fan rules at the hardest fat configurations; write NOTE.md (structure of Open5-low).

Update 11:40 UTC (frontier1 done, 911/960 rows; aws/frontier1.jsonl, tmp/an2.py):
- NUMERICAL: fixed contact rules (cc, powd:0.15/0.25/0.35) FAIL on every d-level for r ≤ 0.345, even for d ≥ R/4 − 0.004
  (near-regular: all λ ≈ 0.2, contacts within ≈ 7.5° of a regular simplex): r = 1/3 ≥ 1.077, r = 0.31 ≥ 1.044. Reason: d is
  quadratic in the angular deviation from the regular simplex, cell diameters are linear in it. r = 0.36: fail below d0 ≈ 0.13,
  pass (0.996) above 0.142; r = 0.37: pass for d0 ≥ 0.08 (powd:0.25 ≤ 0.989); r = 0.375: pass for d0 ≥ 0.06 (powd:0.15 0.953).
  P5 FALSIFIED: no frontier d* below R/4 exists for r ≤ 0.345. The Procrustes-aligned regular fan reaches the L2 maximum √(10r/3)
  (1.0165 at 0.31, 1.0541 at 1/3) on the same configurations.
- NUMERICAL: best power diagram of the contacts (4 free weights, 7 starts) at conf_bulk0333: 1.0232 (all five cells equal) —
  configuration-dependent power weights (ExPow) fail there at the outer-body level.
Predictions and stop triggers (before AWS jobs powopt1 = 76 configurations, powblock1 = CEGAR):
- P6: optimised power weights fail (≥ 1) at all frontier configurations with r ≤ 0.345, pass for r ≥ 0.37 (all d0 ≥ 0.06);
  crossover near r = 0.36. Stop: one pass.
- P7 (60%): CEGAR (powblock2.py) at conf_bulk0333 reaches BLOCKED (an admissible K blocking every weight vector) within 200
  iterations. Then: rationalise + exact box-tree certificate over the weight box (powcert.py). Stop: 200 iterations or 8 h;
  STUCK ⇒ record the surviving weight vector (ExPow then not refuted at this configuration).

Update (date -u 11:55 UTC):
- CERTIFIED (POWCERT.md; exact box certificates cert/powall_*.json, independent exact verifier powverify5.py: VERIFIED ×3):
  Theorem PowAll — at three rational five-contact configurations (r ≈ 1/3 bulk, λ_min 0.174; r ≈ 1/3 near-regular,
  λ ∈ [0.196, 0.202]; r = 0.3000000119 near-regular) EVERY weight vector w ∈ ℝ⁵ leaves a unit pair of an admissible 7-point
  K_w (Open5 regime) inside one closed power cell of the contacts. So configuration-dependent power diagrams (ExPow type) cannot
  prove Open5 below ≈ 0.33 (reviewer running). P6 confirmed numerically: optimised weights ≥ 1.02 at all 35 finished frontier
  configurations with r ≤ 0.32 (aws/powopt1.jsonl).
- Anatomy: the far pairs join "lens points" L_ab (|L − p_a| = |L − p_b| = 1, negative barycentric coordinates at a, b) along
  Petersen edges ({a,b} ∩ {c,d} = ∅), as the critical pairs of the central fan at r = 3/10.
- P7 (CEGAR for a K-dependent blocking set) STUCK at 89 points (aws/powblock1.out): the weight vector found splits every
  compatible extension. Next: pool + SAT version (powblock3.py) to decide whether K-dependent power weights can be blocked.
- Lens-cap recolouring (list colourings of the Petersen graph, 4368 exist): halfspace-cap version FAILS (1.105–1.109 at
  conf_bulk0333, lcr.py) — caps sharing an index are also far apart.

Prediction and stop trigger (before AWS powadv1: 54 runs = r ∈ {0.335 … 0.375} × d0 ∈ {0.03, 0.08} × 3 seeds, adversary for the
BEST power diagram, V(P) = min_w max cell diameter):
- P8: max V > 1 for r ≤ 0.355 and < 1 for r ≥ 0.37 at d0 = 0.08; ExPow threshold r_pow ∈ (0.355, 0.37). Stop: one pass.

Update (date -u 12:15 UTC):
- CERTIFIED: PowAll extended — ExPow fails also at r = 0.355 (λ_min 0.148), 0.36 (λ_min 0.149) and 0.37 (λ_min 0.130, d 0.060):
  cert/powall_adv0355.json, powall_adv036.json, powall_fr037.json, all VERIFIED (python -O). Six configurations from r = 3/10⁺ to 0.37.
- NUMERICAL (powadv1, 54 runs, done): adversary for the best power diagram: V > 1 for r ≤ 0.36; ≤ 0.985 for r ≥ 0.365 (weaker than
  frontier+powopt, which found 1.012 at r = 0.37, d = 0.06); all ≤ 0.972 at 0.375. P8: crossover r_pow ∈ (0.37, 0.375) (shifted up).
- PROVED (petersen15.py, exact): K_c = regular contacts c(e_a − 1/5) + ten points −(1/2)(e_j + e_k − 2/5) in {Σ = 0} ⊂ ℚ⁵, r = 4c²/5
  ∈ (3/10, 0.3204]: admissible, Petersen diameter graph on the ten points; for EVERY weight vector the closed power cell of a
  max-weight contact s contains the six points z_jk (s ∉ {j,k}), three Petersen pairs among them ⇒ no closed-cell power diagram of
  the contacts splits K_c, even with K-dependent weights. Not robust: tie-broken contact cells split it (list colourings), MILP t* = 0.
Prediction and stop trigger (before AWS frontierDRp: 72 runs, fixed rules on the deep rest below 3/8,
DR′(r) = {λ_min > λ*(r), η_m > max(H_a, H_b)(r) ∀m}, r ∈ {0.3705, …, 0.375}):
- P9: fixed powd rules fail on DR′(r) for r ≤ 0.374 (as p7cert saw at 0.372/0.374); best power diagrams fail at least at
  r = 0.371–0.372 (60%). Stop: one pass + powopt5 on the worst configuration per r + powcert5 where > 1.
