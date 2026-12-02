DONE
UTC 2026-12-02 21:31 (date -u)
Node: Open5 bottom — five contacts, 3/10 ≤ r < 3/8 (low5's scope since review 2013). Main file: NOTE.md; shared target: SHAPEMAP.md;
UB tests: UB5.md; exact adversaries for ub/cex4: exact/README.md.

Current summary (only PROVED coverage counted)
- PROVED: r ≤ 0.301 (ub's M1-T, contact-free); SNAP + certified T4 margins (1/256 at r_J ≥ 0.369, 1/100 at r_J ≥ 0.37; t4eta.c) remove
  {r − d² ≥ 0.369, d < 0.0054} ∪ {r − d² ≥ 0.37, d < 0.0139}; p7cert's covers above 77/208. Open: the residual R₅ in (0.301, 3/8).
- CERTIFIED: PowAll at twelve configurations; fixed-rule falsifiers; Petersen 15-point set (PROVED); ceiling Open5Fin(5592405/2²⁴, η)
  false for η > 9.723 % (exact/crux5_r333.json, DRAT); β₅ ≥ 0.87 on exact/b0333_610.json; exact UB/E_1 adversary sets (geometry).
- NUMERICAL: contact-determined fans fail on [≈0.304, ≈0.36]; fans chosen per K were never blocked at 0.95; UB estimates
  E_0.999 ≤ 0.93 and E_1 ≈ 0.81 at r = 0.372 (worst found), E_0.99 > 1 on six exact sets.

Log (oldest first)
[superseded 11:35 summary]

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

Update (date -u 12:25 UTC) — orchestrator review 12:18 (degeneration test):
- ANSWER: the complete reduction is UNREACHABLE. cex4's CERTIFIED 46-point crux set (t ≥ 0.902793 at r = 1/3, 3-contact
  representation) gives 𝒯(ρ) ≥ 0.9028 for all ρ ≤ 1/3, while the complete reduction needs 𝒯(15r/16) ≤ 0.899–0.892 (fails on
  [0.3, 0.3556]; above, it would need unknown 4-contact margins ≤ 0.890; T4 ≈ 0.993, cones 0.968 at ρ = 0.28125).
  Best case (𝒯 = 0.9028) SNAP covers d < 0.132–0.136; fat configurations up to √r/4 = 0.137–0.153 remain. SNAP = partial
  reduction (light-contact boundary only). SNAP.md and NOTE.md updated. Returning to the Open5 bulk.
- Bulk, next (prediction before compute): P10 — K-dependent simplex fans (rotation + apex chosen per finite K, as open3b's
  Lemma CF for the crux) keep a uniform margin on admissible five-contact sets at the PowAll configurations: a fan CEGAR
  (attacker adds admissible points, defender optimises fans) STALLS at T = 0.95 within 300 rounds at r ≈ 1/3 and r = 3/10⁺
  (70%). Falsifier: BLOCKED at 0.95 confirmed by a 30,000-fan re-search. Stop: 4 runs × ≤ 300 rounds (AWS), then report.

Update (date -u 12:45 UTC):
- NUMERICAL (fan_cegar5.py, aws/fc5_*.jsonl): P10 HOLDS — K-dependent simplex fans (rotation + apex per finite K) on admissible
  five-contact sets built by the attacker (300 rounds, 305 points) at the PowAll configurations: best fan 0.831–0.860 (T = 0.95 and
  0.97 runs), plateau ≈ 0.85 from round ≈ 150. So where every configuration-dependent power diagram fails (certified), set-dependent
  fans keep ≈ 14 % room — the X-dependent rule family of open3b's Lemma CF (crux) also fits Open5's bulk. Compact bridge for any
  uniform-margin finite statement: ε-net + closed thickening (crux3's UM bridge).
- Prediction and stop trigger (before AWS fan5L: 6 configurations × T = 0.92 × 1500 rounds): P11 — best fan stays ≤ 0.90 on all six
  (75%). Falsifier: BLOCKED at 0.92 (30,000-fan confirmation). Stop: 1500 rounds or 6 h.
- Prediction and stop trigger (before AWS pbT: level-T CEGAR for K-dependent power diagrams, T ∈ {0.95, 0.98}, two configurations,
  ≤ 250 iterations): P12 — BLOCKED at T = 0.95 (an admissible K on which every power diagram of the contacts, weights chosen after seeing
  K, has a part with a pair ≥ 0.95) within 250 iterations at both configurations (55%); i.e. X-dependent power diagrams have < 5 % room
  where fans have ≈ 14 %. Stop: 250 iterations or 8 h.

Update (date -u 13:05 UTC):
- NUMERICAL (fan5L, 1500-round fan CEGAR, still running except b0333): P11 FALSIFIED at the bulk configuration — K-dependent fans
  BLOCKED at T = 0.92 by a 610-point admissible set (aws/fc5L_b0333_X.npy; 30,000-fan confirmation 0.92008). Its far graph is
  5-colourable at 0.88 and not at 0.85 (tfar.py): t(X) ∈ [0.85, 0.88), so fans lose ≈ 4 % to the best partition there. Other
  configurations at round ≈ 720: best fans 0.877–0.904 and still creeping up.
- NUMERICAL (pbT): K-dependent power diagrams at level T = 0.95 nearly blocked (MILP t* = 9.4·10⁻⁵ at 161 points, then STUCK) —
  power diagrams have < 5 % room on adversarial sets, fans ≈ 8 %.
- NUMERICAL (powopt2): the ExPow-failing DR′ configurations at r = 0.3705/0.371 are covered by Lemma P instance (c) (my DRp region
  omitted (c) and the direct T4h′ cover); corrected region DRq running (aws/frontierDRq.jsonl, powadvq.jsonl).

Update (date -u 13:20 UTC) — COMMON rule on estimates noted (pilots, measured triggers only). NOTE.md "Not pursued" will be replaced
by measured pilots.
- NUMERICAL (fanopt5.py, aws/fanopt.jsonl): best CONTACT-DETERMINED central fan for the outer body: nearreg030 (r = 3/10⁺) 0.9956
  (apex o) / 0.9937 (free apex) — fans WORK there with ≈ 0.5 % where every power diagram fails (certified); bulk0333 1.0023 / 0.9987;
  nearreg0333 1.0075 / 1.0028 — fail. So the brief's candidate 1 (central cones adapted to the contacts) survives near 3/10 with tiny
  margin and dies by r ≈ 1/3 (near-regular); fan certificates need configurations with a larger fan value: adversary fanadv.py next.
- NUMERICAL (powopt3, region DRq = deep rest below 3/8 outside every T4h′/Lemma P cover): best power diagram 1.031 and 1.012 at
  r = 0.3705, 1.00016 at 0.371, ≤ 0.9995 at 0.372, ≤ 0.987 from 0.373. ExPow threshold inside the M5-style cover ≈ 0.372.
  Certificates for the two r = 0.3705 configurations running (powcert3).
- fan5L at ≈ 950 rounds: 0.875–0.900 (four configurations still climbing slowly); b0333 BLOCKED at 0.92 (610 points).
- Prediction and stop trigger (before fanadv: 4 runs × 60 outer steps): P13 — the configuration adversary pushes the best
  contact-determined fan to ≥ 1.02 at r ≈ 1/3 (70%); then a fan box-certificate pilot (apex o, O(4) via quaternion charts) is run and
  its box count measured. Stop: 60 steps per run.

Update (date -u 13:33 UTC):
- CERTIFIED: PowAll now at twelve configurations (cert/powall_*.json, all VERIFIED): + near-regular r = 0.305, 0.31, 0.32, 0.345
  and two deep-rest (DRq) configurations at r = 0.3705 (inside the M5-style cover's residual just above 77/208).
- NUMERICAL (fanadv.py, running): contact-determined fans pushed to ≈ 1.009–1.012 at r ≈ 1/3 (fail), but only to 0.956–0.964 from
  r = 0.36–0.37 starts: fans may be a contact-determined rule for the UPPER band where power diagrams fail (certified at 0.36, 0.37).
- Prediction and stop trigger (before fanadv2: four starts at r = 0.345, 0.36, 0.371, 0.375 incl. light-contact frontier
  configurations, 60 outer steps): P14 — best contact-determined fan stays ≤ 0.98 for r ≥ 0.36 and exceeds 1 at r = 0.345 (60%).
  Stop: 60 steps per run.

Update (date -u 13:47 UTC):
- NUMERICAL, CAUTION: the multi-fan attacker (multifan.py) finds unit-or-longer pairs inside cones of fans whose fast estimate was
  < 1 (e.g. pool fan 0.9857 at conf_fanadv0345 has a cone pair 1.015): fast fan estimates (4 random starts) are optimistic. fanadv's
  F values (0.94–0.99 for r ≥ 0.36) are therefore NOT reliable; strong rechecks with fanopt5 (warm starts, final 24 starts × 30
  iterations) running (fanopt2). Multi-fan rule: every 2- and 3-fan combination at conf_fanadv0345 (r = 0.345) and nearreg0333 is
  jointly blocked by compatible pairs (τ = 1.008–1.047): "use whichever of 2–3 fixed fans works" fails there (numerical).
- Fan certificate pilot (fancert5.py at conf_fanadv0345, apex o, all 64 charts): measured 13 boxes/s, 4,000 boxes → 1,988 leaves in
  298 s, smallest half-width 1/64 so far, stack 88 (running).

Update (date -u 14:12 UTC):
- NUMERICAL (fanopt2: strong rechecks of contact-determined fans on fanadv's final configurations): best fan 0.948 (r = 0.375),
  0.967 (0.371), 0.971 (0.37), 0.974 / 0.999 (0.36), 1.019 (0.345), 1.001 / 1.013 (1/3). Contact-determined central fans (rotation +
  apex from the configuration) work numerically from r ≈ 0.36–0.37 (where every power diagram fails, certified at 0.36 and 0.37) and
  fail at 0.345 and 1/3. P14 partly: > 1 at 0.345 ✓; ≤ 0.98 at 0.36 ✗ (0.999 at one configuration).
- MEASURED (fanpilot.py, unbiased estimator E[1/leaf volume] over 100 uniform random rotations, aws/fanpilot.log): the fancert5 box
  tree for "no central fan (apex o) splits Omega5" at r = 0.345 needs ≈ 2.4·10¹¹ leaves (median depth 31). At the measured 13 boxes/s
  per process this is infeasible; per-chart runs stopped on this measured count (not on an estimate). A fan NOGO needs better bounds
  (Taylor/second-order, S₅ symmetry) — not attempted.
- Prediction and stop trigger (before fanadv3: contact-determined fan adversary at r = 0.30 (two starts), 0.305, 0.31, 0.315, 0.32;
  60 outer steps, then strong rechecks): P15 — fans fail (> 1 after recheck) at every r ≥ 0.305 and work (< 1) only at r = 0.30
  (55%). Stop: one pass + rechecks.

Update (date -u 14:22 UTC):
- Petersen 15-point set: reviewer GAPS (c > 0 needed; exact range r ≤ (37 − 3√65)/40 = 0.32033; converse of the Petersen
  characterisation) — fixed in petersen15.py (assert c > 0; overlapping pairs checked at exactly 1/2; c = 0.6328 now FAILS) and NOTE.md.
- NUMERICAL (midrad.py): the far-pair midpoint radius of Ω₅ equals the generic √(r − 1/4) for every configuration tested — Lemma A
  gains nothing from the five contacts (as expected: two sphere points at distance 1 always exist in Ω₅).
- NUMERICAL (colanat.py): an optimal 5-colouring (t = 0.88) of the 610-point fan-blocking set follows a Petersen list colouring of the
  lens regions (lens (a,b) mostly coloured by a contact of the opposite face, Petersen-adjacent lenses apart), with some lens regions
  split between two classes.
- NUMERICAL (beta5.py, 1,605 boundary samples incl. lens circles): far graph of Ω₅ at conf_bulk0333 is 5-colourable at t = 0.95, 0.98, 1:
  NON-CONVEX contact-determined partitions may exist where every convex one fails.
- Prediction and stop trigger (before AWS beta5: N = 4,000–8,000 samples, four hard-core configurations, t ∈ [0.9, 1]): P16 — the far
  graph stays 5-colourable at t = 0.95 for N = 8,000 at r ≈ 1/3 (60%), i.e. sampled β₅(Ω₅) < 0.95: the hard core may be handled by
  contact-determined non-convex rules. Stop: one pass.

Update (date -u 14:35 UTC): prediction and stop trigger before colcegar (CEGAR for a contact-determined NON-CONVEX cone partition of Ω₅
— colour of x = colour of x/|x|; boundary far graph {|X(u) − X(v)| ≥ t} must be 5-coloured; nearest-sample colouring of 40,000 fresh
test directions per round; four hard-core configurations, t = 0.97 and 1.0): P17 — at r ≈ 1/3 the sample far graph becomes UNSAT
(no cone partition) before the test value drops below t, for t = 0.97 (65%) — then contact-determined cone partitions are dead too and
the hard core is genuinely X-dependent; if instead the test value reaches < 1, the NOTE.md claim "X-dependent rules needed" must be
withdrawn. Stop: UNSAT, no violation at 40,000 test directions, or 2,500 rounds.

Update (≈15:03 UTC; the four stamps 15:10/15:20/15:30/15:45 were guessed ahead of the clock, corrected to ≈15:03/15:05/15:08/15:12):
- NUMERICAL (fanopt3: strong rechecks, free apex, of fanadv3's adversarial configurations): best fan 0.992 / 0.994 (r = 0.30), 1.003
  (0.305), 1.003 (0.31), 1.011 (0.315), 1.016 (0.32). Regular contacts (fanopt5 local): 0.9946 (r = 0.3001), 0.9979 (0.302), 1.0005
  (0.305). P15 CONFIRMED: contact-determined fans fail from r ≈ 0.304; they work only on [3/10, ≈0.303] and again from ≈ 0.36.
- MEASURED (colcegar, non-convex cone partitions): no convergence — after 300–360 rounds (n ≈ 20,000–23,000 samples) test values
  1.000–1.030 with ≈ 2,800 violations per 40,000 test directions, SAT still satisfiable. Stopped on measured memory (11–14 GB per
  process, host free memory down to 12 GB). P17 inconclusive (neither UNSAT nor convergence). beta5 (random samples, no CEGAR): far graph
  UNSAT at t = 0.93 and SAT at 0.95 (n = 4,000–8,500, r = 1/3, 0.345, 3/10⁺) — the sampled threshold rises with n; P16 not decisive.
- Next (prediction before compute): "rotating-pair" fan certificate. For each rotation Q, test fixed direction pairs (s, t) inside the
  reference cone a, rotated with the fan — they stay inside cone a of fan Q, so no robust-in-box condition is needed and the margin is
  h_D(Q) − 1 instead of the cone-boundary margin. P18 — at r = 0.32 and 0.345, min over Q of h_D (D = the 15 Petersen midpoint pairs,
  pushed into the cone interior) exceeds 1.003 (55%). Stop: one minimisation per configuration (20,000 random Q + 20 local refinements).

Update (≈15:05 UTC): P18 FALSIFIED — rotating Petersen midpoint pairs give min_Q h = 0.907 (r = 0.345) and 0.924 (r = 0.32);
a 165-point grid per cone 0.997 (fan value ≈ 1.02): far pairs of cut cones move with Q. Exact fan NOGO dropped on measured counts
(fanpilot 2.4·10¹¹ leaves; rotating-pair margin ≈ 2 % ⇒ ≈ 10¹² boxes of radius 0.01). NOTE.md updated (fan window [3/10, ≈0.303],
hard core [≈0.304, 0.36], non-convex cone partitions undecided).

Update (≈15:08 UTC): decision test for the X-dependent fan family at the Open5 hard core (does the CF decision threshold 0.95
transfer to five contacts?). fanW: fan CEGAR at T = 0.95 warm-started from the 610-point set that blocks fans at 0.92 (bulk, r = 1/3,
two seeds), from the 1,300-point nr0333 set, cold at the fan-adversarial configurations r = 0.345 and 0.32; T = 0.97 from the 610 set.
P19 — at least one T = 0.95 run gets BLOCKED within 3,000 rounds (35%); if none, X-dependent fans keep ≥ 5 % room at the hard core
(numerical). Stop: BLOCKED, 3,000 rounds, or measured RSS > 3 GB per process.

Update (≈15:12 UTC): new contact-determined family not yet tested — GENERAL 5-cell power diagrams (cells argmax of 5 affine
functionals <x, v_a> + c_a: free sites, i.e. simplex fans with IRREGULAR directions and any apex; contains PowAll's family and the
regular fans). Pilot genpow.py at conf_bulk0333 (r = 1/3): 0.99865 from the contact-cell start in 600 evaluations (regular fans with free
apex: 0.99873 there, so no gain at this configuration). P20 — at the fan-adversarial configurations (regular fans 1.003–1.019, r =
0.31–0.345) general power diagrams reach < 1 at ≥ 3 of 6 (40%). Stop: 5 starts × 1,500 evaluations per configuration.

Update (date -u 15:24 UTC):
- NUMERICAL (genpow.py, general 5-cell power diagrams, 5 starts × 1,500 Nelder–Mead evaluations, starts: contact cells, farthest-contact
  fan, random fans): 1.032 (r = 0.345), 1.023 / 1.034 (1/3), 1.005 (0.32), 1.014 (0.315), 1.011 (regular 0.31) — none < 1; P20
  falsified as run, but the 20-dimensional search is weak (it misses regular fans that are better at 3 configurations).
- Prediction before genpow2 (start AT the best regular fan, 4 × 3,000 evaluations inside the general family, six fan-adversarial
  configurations r = 0.31–0.345): P21 — the general family improves the best fan by ≥ 0.01 at ≥ 3 configurations and reaches < 1 at
  ≥ 2 (40%). Stop: one pass.

Update (date -u 15:33 UTC):
- NUMERICAL (genpow2, general power diagrams started at the best regular fan): 1/3 near-regular 1.00068 → 0.99841; 1/3 bulk 1.01292 →
  1.00513; 0.345: 1.01917 → 1.00801; 0.31: 1.00282 → 1.00269 (two runs pending). Irregular simplex directions + any apex gain ≤ 0.011:
  the contact-determined convex obstruction persists for general power diagrams (numerical).
- Coordination: dr5's Band D (77/208 < r < 0.3727) is parked for lack of a rule; there ExPow is CERTIFIED false (powall_drq03705*.json:
  any weights, two DRq configurations at r = 0.3705) while contact-determined regular fans give 0.967–0.971 at r = 0.37–0.371 (fan-
  adversarial starts). Prediction before fanadvD (fan adversary constrained to DRq, FANADV_REGION=DRq, r = 0.3705 / 0.371 / 0.372, six
  starts from the worst ExPow configurations, 60 steps, then strong rechecks): P22 — max over DRq of the best fan ≤ 0.985 at all three r
  (55%), i.e. fans are a candidate rule for Band D with ≥ 1.5 % margin. Stop: one pass + rechecks.

Update (date -u 15:43 UTC):
- genpow2 final: 0.315: 1.01069 → 1.01063; 0.32: 1.01573 → 1.01573. P21 FALSIFIED (gain ≥ 0.01 at 1 of 6, < 1 at 1 of 6).
- NUMERICAL (fanadvD, fan adversary inside DRq, fast values): r = 0.3705: 1.006 (d = 0.024) and 0.950; 0.371: 0.958, 0.945; 0.372: 0.957,
  0.934. P22 FALSIFIED at r = 0.3705 — but the failing configuration is light (d = 0.024 < δ₀(0.97) = 0.0412: SNAP's side).
- Prediction before fanadvD2 (same adversary with d ≥ 0.0412, r = 0.3703 / 0.3705 / 0.371) + strong rechecks of fanadvD's finals:
  P23 — on fat DRq (d ≥ 0.0412) the best fan stays ≤ 0.98 (60%): then Band D = SNAP (d < δ₀) + contact-determined fans (d ≥ δ₀),
  numerically. Stop: one pass + rechecks.

Update (date -u 16:03 UTC):
- NUMERICAL (strong rechecks of fanadvD finals, free apex): r = 0.3705, d = 0.024: 1.031 (fans FAIL); 0.371: 0.963; 0.372: 0.960.
  fanadvD2 (DRq, d ≥ 0.0412): 0.946 (r = 0.3703), 0.938 (0.3705), 0.945 (0.371). P23 holds so far (adversary local; few starts).
  Reading: dr5's Band D splits into a light part (d small: power diagrams CERTIFIED false, fans 1.031) — SNAP's side, needs an Open4
  margin 𝒯 ≤ 1 − ε*(d) at r′ ≈ 0.37 (T4's cap rule gives only 0.988–0.990, too weak for d = 0.024) — and a fat part (d ≥ 0.0412) where
  contact-determined fans give 0.94–0.96.
- Prediction before drqscan (Metropolis walk over fat DRq, d ≥ 0.0412, r = 0.3703–0.3725, 100 fast fan evaluations each): P24 — worst
  fast value ≤ 0.98 at every r (65%). Stop: one pass; worst three per r get strong rechecks.

Update (date -u 16:17 UTC):
- NUMERICAL (drqscan: Metropolis walk over fat DRq, d ≥ 0.0412, 100 samples per r, best fan with light search): worst 0.967 (r = 0.3703),
  0.953 (0.3705), 0.962 (0.371), 0.974 (0.3715), 0.962 (0.372). P24 HOLDS (≤ 0.98 at every r; the 0.3725 start was outside DRq).
- NUMERICAL (alignscan.py: EXPLICIT rule F_al = regular simplex fan, apex o, Procrustes-aligned u_a → p_a/|p_a|; hill climb maximising
  it over DRq with d ≥ d0, strong recheck): r = 0.3705: 0.989 (d0 = 0.03), 0.986 (0.035), 0.983 (0.0412), 0.977 (0.05), 0.973 (0.06);
  r = 0.3703: 0.973, 0.970, 0.969, 0.966; r = 0.371: 0.967 and r = 0.372: 0.976 (d0 = 0.0412). Maxima sit on d = d0 with λ_min ≈ 0.05–0.10.
  F_al fails on the light configuration (1.049 at d = 0.024) and at r = 1/3 (1.027 bulk, 1.045 near-regular).
- Band D picture (numerical): fat part d ≥ 0.03 — explicit fan F_al ≤ 0.989, optimised fans ≤ 0.974; light part d < 0.03 — SNAP with a
  four-contact margin 𝒯₄ ≤ 1 − ε*(0.03) = 0.9785 at r′ ∈ [0.3693, 0.3727] (T4's cap rule is ≈ 0.99 there: insufficient).
  F_al is nonlinear in the contacts (polar factor), so dr5's LP machinery (cells linear in p) does not apply as is.
- fanW (T = 0.95) after ≈ 650 rounds (b0333 warm) / 1,600–1,800 (cold): best fans 0.906–0.909 / 0.846–0.867, not blocked.

Update (date -u 16:19 UTC): next — the ANY-SHAPE contact-determined obstruction (crux3's band method, B95 for four contacts):
by the band fact a fixed rule on Ω₅ has margin η on all admissible sets iff no monochromatic pair at distance in [1 − η, 1]; an UNSAT
band graph on exact points (+ DRAT) would certify "no contact-determined rule of any shape has margin ≥ η" at that configuration
(covers the non-convex rules colcegar could not decide). Pilot: 2,000 sphere points at bulk0333: SAT at [0.95, 1], [0.97, 1], [0.99, 1].
P25 — with 8,000–14,000 sphere(+ray) samples the band graph [0.95, 1] at r = 1/3 becomes UNSAT (50%). Stop: one pass; measured memory
> 8 GB per process kills.

Update (date -u 16:30 UTC) — orchestrator review 1617 (START 2) adopted:
- SNAP complete reduction: dead (recorded 12:30). SNAP stays a PARTIAL light-contact reduction; from now on coverage is counted only with
  PROVED Open3/Open4 margins (nothing conditional). NOTE.md to be rewritten accordingly.
- bandsat (random samples, any-shape contact-determined rules): band [0.95, 1] SAT at 6,000 sphere + 6,000 ray points; [0.97, 1] and
  [0.99, 1] SAT at 14,000 sphere points (r = 1/3, bulk and near-regular). P25 FALSIFIED as run: no any-shape fixed-rule obstruction from
  random samples (crux3 needed a CEGAR with ≈ 42k samples at four contacts). Not pursued further (set-dependent rules are the target).
- Plan (shared target with crux3 + set-dependent attack):
  T1 PROVED-margin shape map: which five-contact shapes SNAP removes for each proved margin; today's proved margins are the trivial ball
     fan (r′ < 3/10) and T4 (four contacts, r′ ≥ 0.369, diam < 1 with an implicit margin). Make T4's margin explicit: rerun crux's t4vert
     certificate (copy in low5/) with N replaced by (1 − η)N. Prediction P26: the certificate passes at η = 0.002 and fails at
     η = 0.01 (60%); then SNAP removes only {nearest face a facet, r − d² ≥ 0.369, d ≲ 0.003}. Stop: η ∈ {0.001, 0.002, 0.004, 0.008}.
  T2 exact admissible five-contact adversaries (rational, exact checks) from the CEGAR sets.
  T3 set-dependent rules vs exact adversaries: (a) decision test "uniform margin of ANY set-dependent rule < 5 %?" via a
     diameter-constrained SAT adversary (cex4's dcegar adapted to Ω₅) at T = 0.95; (b) set-dependent fans (fanW running).

Update (date -u 16:49 UTC):
- CERTIFIED (t4eta.c = crux's T4 certificate with N → x·N; reviewer ≈16:47 UTC: NO GAPS in the scaled certificate for full runs;
  audit t4eta_check.py: 16/16 faces ok + ALL OK + exact D ≥ d₄(r₀)): T4's cap rule has parts < 1 − η for every four-contact set with
  r ≥ r₀: η = 1/256 at r₀ = 0.369 (C = −0.225), η = 1/100 at r₀ = 0.37 (C = −0.22). Not certified: η = 0.005 at 0.369 (C = −0.225, −0.23),
  η = 0.0117 at 0.37, η = 0.0125 at 0.3705 (method limit; T4's adversary gives ≥ 0.988–0.990 at 0.37). P26 roughly confirmed (passes at
  0.002–0.0039, fails at 0.005–0.01 for r₀ = 0.369).
- Shared target (PROVED-only SNAP map): with these margins SNAP removes exactly the five-contact shapes with r − d² ≥ 0.369 and
  d < δ(1/256) ≈ 0.0054, or r − d² ≥ 0.37 and d < δ(0.01) ≈ 0.0139; nothing with r < 0.369 (no proved Open3/Open4 margin there).
  SHAPEMAP.md to be written (parametric table for crux3/open3b).
- dcegar5 (cex4's diameter-constrained SAT adversary, any set-dependent rule) STALLS at t = 0.90–0.95 on five contacts (N = 49–225)
  but ALSO at the crux (t = 0.90, N = 101), where a certified 0.9028 set exists: calibration says it is too weak to decide anything.
- Prediction before atlas_cegar (finite fan atlas rule: M contact-determined fans, K uses whichever splits it; CEGAR attacker at
  T = 0.99; M = 4 and 16; bulk0333, near-regular 1/3, fan-adversarial 0.345): P28 — M = 4 is BLOCKED at 0.99 at all three (70%);
  M = 16 is not blocked within 800 rounds at ≥ 2 of 3 (50%). Stop: BLOCKED or 800 rounds.

Update (date -u 16:59 UTC):
- fanW stopped on measured flatness (6,600 s; b0333 warm 0.906–0.908 after 830–890 rounds, cold fa032 0.867 / fa0345 0.847 after
  1,850–2,100, nr0333 0.8965): P19 FALSIFIED as run — set-dependent fans were not blocked at 0.95 on any five-contact adversary.
- atlas_cegar (finite atlas of M contact-determined fans, CEGAR attacker at T = 0.99, 800 rounds): not blocked — best atlas fan on X
  0.930 / 0.984 / 0.842 (M = 4; bulk, fan-adversarial 0.345, near-regular) and 0.906 / 0.916 / 0.821 (M = 16). P28 FALSIFIED as run, but
  the greedy attacker is weaker than multifan's pair-system NLP (2–3 fans jointly blocked at 1.008–1.047) and open3b's family blockers:
  not evidence that small atlases work.
- NUMERICAL (rotmeasure5.py, open3b's union-bound target UB(T), Haar rotations, apex o): E[#bad cells] on 19 five-contact adversarial
  sets (r = 0.30–0.37, 101–2,117 points): T = 0.999: ≤ 0.279 (max at r = 0.37); T = 0.99: ≤ 0.50; T = 0.97: up to 1.18; T = 0.95: up to 2.35.
  Same picture as open3b's crux (≤ 0.38 at 0.999): UB(1) is a plausible COMMON proof target for Open3 and the Open5 bulk.
- Prediction before ubinc5 (open3b's UB adversary adapted to five contacts, T = 0.999, 20,000 steps, six configurations incl. r = 0.37):
  P29 — fresh E[#bad cells] stays < 0.6 at every configuration (65%); E ≥ 1 anywhere would refute UB(0.999) for five contacts.
  Stop: 20,000 steps or measured stall.

Update (date -u 17:03 UTC):
- CERTIFIED (exact admissible adversary): exact/b0333_610.json = the 610-point fan-blocking set made exact (exactify5.py: rational
  contacts on |p|² = R = 5592405/2²⁴, points scaled by (1 − 2.9·10⁻⁷) and rounded to ℤ/2²⁸; exactverify5.py: VERIFIED — five contacts,
  λ > 0, points strictly inside the ball, all distances ≤ 1). betacert5.py: far graph at t = 87/100 not 5-colourable (kissat UNSAT,
  drat-trim VERIFIED), SAT at 22/25: every partition of this K into five parts has a part of diameter ≥ 0.87 (β₅ ∈ [0.87, 0.88)).
- NUMERICAL (ubinc5 = open3b's UB adversary on five contacts, T = 0.999, 20,000 steps, fresh 5,000-rotation E): r = 0.31 regular 0.004;
  1/3: 0.228 / 0.286; 0.345: 0.472; 0.36: 0.691; 0.37: 0.733. P29 FALSIFIED (≥ 0.6 at r = 0.36, 0.37) but UB(0.999) survives (E < 1
  everywhere); E rises with r. Next: longer chains and r = 0.32–0.375 (P30 — some configuration reaches E ≥ 1 at T = 0.999 for
  r ≥ 0.37 (45%); below 0.36 E stays < 0.8 (70%)). Stop: one pass.

Update (date -u 17:10 UTC):
- NUMERICAL (ubinc5 second pass, fresh E[#bad cells] at T = 0.999): r = 0.32: 0.057; 0.355: 0.569; 0.36: 0.588 at T = 0.99999 (0.691 at
  0.999); 0.372 (DRq): 0.804; 0.375: 0.734; 0.37 with 100k steps: train 0.707 at step 72k (no growth past 0.733). Lower bounds for the
  worst E by r: 0 (0.31) → 0.06 (0.32) → 0.29 (1/3) → 0.47 (0.345) → 0.57 (0.355) → 0.69 (0.36) → 0.73 (0.37) → 0.80 (0.372).
  P30: E ≥ 1 for r ≥ 0.37 — FALSIFIED as run (max 0.80); E < 0.8 below 0.36 — HOLDS.
- NUMERICAL (beta5bis, SAT bisection, any partition): large CEGAR sets have β₅ 0.840–0.874 (fcW_b0333_s31 0.8738–0.8742, 1,505 points).
- Prediction before ubinc5 third pass (r = 0.3705 / 0.37 / 0.3727 / 0.3795 incl. regular contacts, warm restart at 0.372): P31 — the
  worst E stays < 1 up to r = 0.3727 (60%) and reaches ≥ 0.9 at 0.3795 (50%). Stop: one pass (40k–60k steps).

Update (date -u 17:17 UTC):
- NUMERICAL (ubinc5 third pass, fresh E at T = 0.999): regular contacts 0.539 (r = 0.355), 0.641 (0.37), 0.713 (0.3727), 0.679 (0.3795);
  DRq 0.647 (0.3705); 0.37 long run 0.710; warm restart at 0.372 (DRq) train 0.85 at 60k steps. P31: E < 1 up to 0.3727 HOLDS; ≥ 0.9 at
  0.3795 FALSIFIED (0.68). Worst E found: 0.85 (r = 0.372).
- Prediction before ubinc5 fourth pass (Band D, r = 0.3705–0.3727, six 100k-step chains incl. two warm restarts): P32 — E stays < 1
  (65%); if some chain reaches E ≥ 1, UB(0.999) is refuted numerically in Band D. Stop: 100k steps.

Update (date -u 17:25 UTC): reviewer on SHAPEMAP/window/Theorem E transfer: (A) window, (C), (D) HOLD; (B) wording — "exactly"
→ sufficient conditions with conservative cutoffs (uniform ε* bound added), "nothing below 0.369" → only for the T4 certificates. Fixed in
SHAPEMAP.md, UB5.md, NOTE.md. New PROVED coverage: Open5 on [3/10, 3/10 + δ] (non-explicit δ) via open3b's Theorem E (contact-free).
ubinc5 warm restart at r = 0.372 (DRq): fresh E = 0.850 (P_good 0.40) — the worst so far; Band D chains (ub5d) running.

Update (date -u 17:39 UTC):
- NUMERICAL (ub5d, Band D chains, fresh E at T = 0.999): r = 0.3705: 0.673; 0.371: 0.789; 0.372: 0.740 / 0.819 / 0.894 (third warm stage of
  one chain: 0.80 → 0.85 → 0.89 with 20k → 60k → 100k more steps); 0.3727 regular warm: 0.785. P32 holds so far (E < 1) but the warm chain
  keeps rising. Four contacts (regular tetrahedron, ubinc5 with 4 contacts): 0.301 (r = 0.345), 0.570 (0.36) — the closure members behave
  like five contacts.
- Prediction before ub5e (warm restarts, 200k steps each, r = 0.371–0.3727): P33 — some chain reaches fresh E ≥ 1 at r ≈ 0.372 (40%);
  then UB(0.999) is numerically false in Band D and set-dependent fans need more than the union bound there. Stop: 200k steps.

Update (date -u 17:49 UTC): exact admissible UB adversary — exact/ub_drq0372.json (warm chain at r = 0.372, DRq; exactify5 →
R = 1560281/2²², 1,318 points; exactverify5 VERIFIED: five contacts, λ_min 0.080, points strictly inside, all distances ≤ 1).
NUMERICAL on the exact set (rotmeasure5, 20,000 Haar rotations): E[#bad cells] = 0.880 at T = 0.999 (P_good 0.385), 1.167 at T = 0.99
(P_good 0.308), 1.74 at 0.97, 2.23 at 0.95. So UB(0.99) is FALSE (numerically) on an exact admissible five-contact set at r = 0.372,
while fans still exist (31 % of rotations good): in Band D the union-bound route has < 1 % margin, like every other rule there
(ExPow 0.9995 at r = 0.372).

Update (date -u 17:55 UTC): four contacts (regular tetrahedron) at r = 0.37: UB adversary E = 0.794 (closure members as hard as
five contacts). Prediction before ub5f (warm restarts, 200k steps, core r = 1/3, 0.345, 0.36): P34 — warm chains raise E by ≥ 0.1 in the
core too (55%), i.e. the adversary is not converged and UB is tight beyond Band D. Stop: 200k steps.

Update (date -u 18:15 UTC): reviewer (≈18:15 UTC) on exactify5/exactverify5/betacert5 + exact/b0333_610.json: NO GAPS (reran:
VERIFIED; 610 vertices, 57,878 edges at t = 87/100, kissat UNSAT, drat-trim VERIFIED). Chains: r = 0.372 warm-3 train E 0.904 at 117k steps
(still rising); core warm chains 0.74 (0.36?) at 97k; four contacts 0.374: 0.670, 0.372: train 0.835 at 56k.

Update (date -u 18:32 UTC):
- NUMERICAL (bestfan_set.py, 30,000 fans + Nelder–Mead, rotation + apex): the UB-adversarial sets are EASY for fans chosen per K —
  best fan 0.752 on exact/ub_drq0372.json (r = 0.372; E = 0.88 at T = 0.999), 0.739 (0.345), 0.779 (0.36), 0.820 (1/3). The union bound
  loses ≈ 25 % of margin there; fans per K keep ≥ 8 % on every five-contact adversary (worst: fan-CEGAR set, blocked at 0.92).
- anchorfan.py (one-anchor rule, e = −p̂ of the lightest contact, r = 0.345, 6 anchors, light search): worst anchors 1.02–1.05 (search not
  warm-started from the Ω₅-optimal fan, so these are weak upper bounds; the top anchor removes almost nothing): no evidence that one
  anchor in a fixed direction helps. Not pursued (crux3 found the same at the four-contact crux).
- Four contacts, regular tetrahedron: UB adversary E = 0.840 (r = 0.372), 0.670 (0.374). Chains: r = 0.372 warm-3 train 0.910 at 159k
  steps; core warm chain 0.56 at 124k.

Update (date -u 18:32 UTC): prediction before fanD (fan CEGAR, fans chosen per K, in Band D: light DRq r = 0.3705 where
contact-determined fans fail at 1.031, and DRq r = 0.372; T = 0.92 and 0.95, 1,500 rounds): P35 — not blocked at 0.92 within 1,500 rounds
at either configuration (65%): fans per K keep ≥ 8 % in Band D, unlike every contact-determined rule and UB. Stop: BLOCKED or 1,500 rounds.

Update (date -u 18:50 UTC) — orchestrator: UB is the unifying route; agent 'ub' owns the general rigorous contact-free UB
machinery. low5 keeps row-specific work and posts exact adversaries (large E) in exact/ (index exact/README.md, to be written); no
general measure lemma here.
- Chains: r = 0.372 warm-3 train E 0.910 at 195k steps; final fresh E: 0.3727 regular 0.818, 0.372 (DRq b) 0.861, 0.371 0.828. Core warm
  chain 0.54 at 159k. T = 0.99 adversary at r = 0.36: train E 0.994 at 24k steps (UB(0.99) about to fail in the core too).
- fanD (fans per K in Band D, T = 0.92): best fans 0.844 (r = 0.372), 0.875 (light r = 0.3705), 0.852 (light, T = 0.95) after 700–790
  rounds — not blocked; P35 on track.

Update (date -u 19:00 UTC):
- Final r = 0.372 warm-3 chain: fresh E(0.999) = 0.926 (P_good 0.369, 2,119 points) — new maximum; r = 0.36 warm: 0.758.
- Caveat for ub: exactify5 shrinks non-contact points (κ ≈ 10⁻⁷), so exact/*.json have NO pair at distance exactly 1 except possibly
  contacts: they bound sup E_T for T ≤ 0.999, not E_1. For UB(1) itself, new starub5.py builds exact-unit-pair adversaries: star points
  x = p_a + u (|u| = 1; rational u gives |x − p_a| = 1 exactly), all other distances ≤ 1 − 10⁻⁹. Pilot r = 1/3 (60 points): E₁ 0.19
  train / 0.11 fresh. Prediction before AWS star runs (6,000 training rotations, 600 steps, r = 1/3, 0.36, 0.372, 0.3727): P36 — fresh
  E₁ of contact-star adversaries stays below 0.5 everywhere (60%) — i.e. exact diametral pairs with contacts alone are far from
  refuting UB(1). Stop: 600 steps.

Update (date -u 19:02 UTC): process cap breach (17 > 12) found and fixed — cause: earlier 'pkill -f <pattern>' inside the ssh
command string killed its own shell (pattern matched the command line), so the 16:59 fanW kill missed one job (fa032) and the 19:06
exactE batch was launched on top of everything. Now pkill uses '[x]yz' patterns; exactE (exact-set E with 20,000 rotations) will be
rerun after the star runs; 12 processes running.

Update (date -u 19:30 UTC):
- exact/README.md posted for ub: 9 exact admissible five-contact sets with E_T (T = 0.999 / 0.99 / 0.97, 10,000 rotations): r = 0.372:
  0.911 / 1.237 / 1.83 (ub_drq0372_w3.json); 0.3727 regular: 0.812 / 1.170; 0.371: 0.833 / 1.143; 0.36: 0.761 / 1.086; 0.345: 0.454 /
  0.660; 1/3: 0.281 / 0.489; 0.32: 0.061 / 0.177. UB(0.99) fails on five exact sets at r = 0.36–0.3727.
- NUMERICAL (starub5, E₁ adversaries with exact unit pairs only to contacts — contact stars; fresh 20,000 rotations): 1/3: 0.165;
  0.36: 0.613; 0.372: 0.644; 0.3727: 0.613. P36 FALSIFIED (> 0.5 from r = 0.36). Rerun with margin 10⁻⁶ (needed for exact
  rationalisation of the stars) launched: star2 (r = 1/3, 0.345, 0.36, 0.372, 0.3727; 900 steps).
- ub5 core warm chains: 1/3: 0.369; 0.345: 0.548; 0.36: 0.758 (T = 0.999). T = 0.99-targeted adversary at 0.36: 0.974.
- fanD after ≈ 1,200 rounds: best fans 0.857 (r = 0.372), 0.885 / 0.847 (light r = 0.3705, T = 0.92 / 0.95): not blocked.

Update (date -u 19:32 UTC): EXACT E₁ adversaries posted (exact/README.md): exactstar5.py makes starub5 outputs exact (rational
unit vectors → |x − p_a| = 1 exactly; all other constraints verified with Fractions: VERIFIED ×4); e1measure.py (20,000 rotations):
E₁ = 0.646 ± 0.005 (r = 0.372, DRq), 0.611 (0.36), 0.604 (0.3727 regular), 0.164 (1/3). These are lower bounds on sup E₁ that any UB(1)
proof must respect (agent ub). Bug caught on the way: unit-pair indices were off by the five contacts (E₁ 2.80 → fixed 0.114 on the pilot).

Update (date -u 19:33 UTC): treeub5.py — E₁ adversary with a TREE of exact unit pairs (new point = existing point + unit
vector; stars are the depth-1 case); pilot r = 0.372, 40 steps: fresh E₁ 0.44. Prediction before AWS tree runs (r = 0.372, 0.36; 6,000
rotations, 1,500 steps): P37 — tree adversaries exceed the star value (0.646) and reach E₁ ≥ 0.8 at r = 0.372 (45%); E₁ ≥ 1 would
refute UB(1) at r = 0.372 for five-contact sets (then ub's M3 target r₀ = 3/8 is false). Stop: 1,500 steps.

Update (date -u 19:33 UTC) — orchestrator: dr5 closed the upper Open5 band 3/8 ≤ r < 0.3795 and runs band B (five contacts,
50351/135868 + 1/256 ≈ 0.374495 ≤ r ≤ 3/8). Band B is dr5's; low5's scope is now [3/10, ≈0.374495) (incl. Bands C and D).

Update (date -u 19:53 UTC): star2 (margin 10⁻⁶, 900 steps), exact (exactstar5 VERIFIED ×5) E₁ (20,000 rotations): r = 0.372 DRq
0.782 ± 0.005 (354 unit pairs to contacts); 0.3727: 0.613; 0.36: 0.614; 0.345: 0.367; 1/3: 0.167 — posted in exact/README.md.
First tree runs stopped early (sampler too weak): 0.717 (0.372), 0.550 (0.36). Improved sampler (cap-uniform unit vectors) pilot 0.53
after 30 steps. tree2: warm starts from the star2 sets (adds point–point unit pairs), 4,000 rotations, 1,500 steps. P37 pending.

Update (date -u 19:55 UTC): star3 (E₁ stars near 3/10: regular r = 0.305, 0.31, 0.32 and fan-adversarial 0.32) running for
ub's M1 calibration; starscan.py (walk over five-contact configurations at r = 0.372, quick star-E₁ per configuration; free and DRq)
launched to find the contact shapes with the largest star E₁. Prediction: P38 — some configuration at r = 0.372 reaches quick star-E₁
≥ 0.85 (50%); then a long star/tree run there is the best candidate for E₁ ≥ 1.

Update (date -u 20:13 UTC):
- tree2 (point–point unit pairs added on top of the star2 sets; exactifiable trees): fresh E₁ 0.807 (r = 0.372), 0.663 (0.3727), 0.664
  (0.36) — +0.03–0.05 over stars; runs stopped early (no further gain found). P37 (≥ 0.8 at 0.372): HOLDS (0.807); E₁ ≥ 1 not reached.
- star3 near 3/10 (for ub's M1): E₁ = 0.0003 (regular r = 0.31), 0.021 (regular 0.32), 0.019 (fan-adversarial 0.32).
- starscan relaunched (bug: every proposal was rejected, the walk never moved; now adaptive step) at r = 0.372 (free, DRq) and 0.3727.
- fanD ≈ 1,440 rounds: fans per K not blocked in Band D (0.849 at r = 0.372; 0.887 / 0.847 at the light r = 0.3705): P35 HOLDS.

Update (date -u 20:16 UTC): exact trees posted (exact/tree2_*.json, VERIFIED): E₁ = 0.805 ± 0.006 (r = 0.372), 0.655 (0.3727),
0.658 (0.36). starpolish.py (local search moving leaf points on their unit spheres + greedy additions) pilot: one pass, 68 moves, train E₁
0.80 → 0.87 (1,500 rotations). Prediction before AWS polish (5,000 rotations, 12 passes): P39 — fresh E₁ ≥ 0.9 at r = 0.372 (50%),
≥ 1 (20%). Stop: 12 passes.

Update (date -u 20:32 UTC): polish (12 passes, 5,000 training rotations): train E₁ 0.88 but fresh 0.811 at r = 0.372 (overfit);
exact polish_drq0372.json E₁ = 0.806 ± 0.004 (40,000 rotations); 0.3727: 0.692; 0.36: 0.681. P39 FALSIFIED (fresh < 0.9). starscan (302
quick evaluations) found no configuration better than drq_0.372_1 (0.73–0.74 quick). E₁ adversaries look saturated near 0.81 at r = 0.372:
UB(1) is numerically TRUE with ≈ 20 % room for five contacts up to 0.3727 (exact/README.md updated for ub).

Update (date -u 20:34 UTC): read ub's STATUS and review 2013. ub's Theorem M1-T (PROVED, reviewed): every compact X with r ≤ 0.301
splits by one central fan into parts < √0.999 — contact-free, so Open5 ∩ {r ≤ 0.301} is PROVED with an explicit margin (SHAPEMAP.md,
NOTE.md cover map updated). Review 2013: low5 stays on the five-contact bulk; dr5's band B stopped (shaving) → scope [3/10, 3/8) again;
ub now owns UB for the Open3 row (M2 = 1/3, contact-free ⇒ also Open5 ∩ [0.3, 1/3]). Open for low5: (1/3, 3/8), where five-contact E₁
adversaries saturate near 0.81 (r = 0.372).

Update (date -u 20:37 UTC): row-specific UB structure for (1/3, 3/8):
- NUMERICAL (starcap.py): X-independent full-star bound Σ_a q_a (q_a = P(the cell of p_a meets the whole admissible star region of a)):
  0.464 (1/3), 0.873 (0.345), 1.188 (0.36), 1.35 (0.372), 1.39 (0.3727), 1.40 (0.3744). So the star part of E_1 is < 1 without any
  compatibility argument up to r ≈ 0.35; above, compatibility between star points must be used.
- treeub5ns.py (unit pairs only between non-contact points) pilot at r = 0.372: 0.23 after 30 steps. AWS runs (1/3, 0.36, 0.372) to
  measure the non-star part. Prediction P40: non-star E_1 ≤ 0.5 at every r (55%).

Update (date -u 20:48 UTC):
- Non-star E₁ (treeub5ns, unit pairs only between non-contact points; runs stopped early at ≈ 145 pairs): 0.133 (1/3), 0.437 (0.36),
  0.521 (0.372). P40 narrowly FALSIFIED. Stars (0.78) and non-star trees (0.52) overlap: combined adversaries give 0.806 at r = 0.372.
- fanD ended (1,500 rounds): fans per K not blocked in Band D at 0.92 / 0.95 (best 0.849 at r = 0.372; 0.887 and 0.847 at the light
  r = 0.3705 configuration where every contact-determined rule fails): P35 HOLDS.

Update (date -u 20:52 UTC): reviewer on exactstar5/e1measure: exact geometry, stereographic unit vectors and the EXACT barycentric
check pass; GAPS fixed — contact–contact unit pairs recorded (none: all < 1, so unit_pairs is complete), owner validated (length, integer,
0 ≤ owner_j < 5 + j), JSON written only on VERIFIED (verdict stored), E_1 reported as Monte Carlo estimates ± SE (the exact expectation is
the lower bound on sup E_1, not the sample mean). All 15 star/tree/polish sets regenerated: VERIFIED.

Update (date -u 20:55 UTC): CERTIFIED ceiling on the Open5 uniform margin — crux5ext.py transports cex4's certified crux set
(46 points, r = 1/3, β₅ ≥ 0.902793) into an exact admissible five-contact set exact/crux5_r333.json (R = 5592405/2²⁴; two extra rational
contacts in the rare directions within < 1 of all crux points (37 of 400,000 sampled; margin 0.0035), weights ≈ 10⁻⁶; crux triangle tilted
by 7·10⁻⁷ so that o = Σ λ_a p_a with all λ_a > 0; 43 crux points shrunk by 10⁻⁵): exactverify5 VERIFIED (five contacts, λ_min ≈ 10⁻⁶ > 0
exact), betacert5 at t = 90277/100000: 48 vertices, 485 edges, kissat UNSAT, drat-trim VERIFIED. So Open5Fin(r, η) is FALSE for
η > 9.723 % at r = 5592405/2²⁴ — the five-contact row inherits the crux ceiling through its light-contact degeneration (as Open4: 9.06 %).

Update (date -u 21:03 UTC): consistency/labelling audit (reviewer ≈21:10 UTC: GAPS) applied — NOTE.md rewritten (scope [3/10, 3/8),
open part (0.301, 3/8) after M1-T; R₅ = domain minus the union of M1-T, the two SNAP strips and p7cert's covers; Monte Carlo values are
estimates; ExPow certified at twelve specified configurations only; fans reported as best values found; Band D SNAP split marked
CONDITIONAL with η > ε* throughout W(r, d); 9.723 % at r = 5592405/2²⁴; counts as non-contact points), SHAPEMAP.md (proved vs numerical
margins, conservative cutoffs, "not removed by current proved margins" except the certified never-removable shapes r = 0.3,
d ∈ [0.1323, 0.1369]), UB5.md (estimates, "may lose contacts", refutation criterion E_1 ≥ 1, 0.926 = float chain vs 0.911 exact),
exact/README.md (format sections, six sets with E_0.99 > 1, no "sup E_1 ≥" claims, float-only runs marked).

Update (date -u 21:05 UTC): exploratory — doubleoracle.py: union bound with a CONFIGURATION-DEPENDENT rotation distribution μ
(zero-sum game: μ on 2,000 Haar rotations vs exact-unit-pair adversaries; LP + weighted greedy best response). Its value v satisfies
v ≤ the Haar UB value (Haar is one μ). Prediction P41: at r = 0.372 the game value is ≤ 0.6 (vs Haar ≈ 0.81) (50%) — then a weighted
union bound would have ≈ 2× the room. Stop: 300 rounds.


[Showing lines 1-507 of 512 (50.0KB limit). Use offset=508 to continue.]
Update (date -u 21:30 UTC): occupancy case split re-tested jointly (lensco.py, SLSQP, 20 restarts): ten points, one on each lens
circle S(p_a, 1) ∩ S(p_b, 1) ∩ Ω₅ (exactly at distance 1 from both contacts), with all mutual distances ≤ 1 EXIST at r = 1/3 (bulk,
near-regular), 0.345 and 0.36 (τ* = 0); at regular r = 0.31 the deepest joint occupancy is τ* = 0.008 (NUMERICAL). So above 1/3 no

[Showing lines 1-509 of 512 (50.0KB limit). Use offset=510 to continue.]
Update (date -u 21:31 UTC) — DONE. Deliverable (BRIEF + reviews 1218/1617/2013) complete; final state in NOTE.md:
- PROVED coverage of the five-contact row below 3/8: r ≤ 0.301 (ub's M1-T); SNAP strips with certified T4 margins; p7cert's covers above
  77/208. Explicit residual R₅ (NOTE.md §4). Shared target with crux3: SHAPEMAP.md (reviewed).
- Exact obstructions: PowAll ×12, fixed rules, Petersen 15-point set, ceiling Open5Fin(5592405/2²⁴, η) false for η > 9.723 %.
- Set-dependent attack: fans per K never blocked at 0.95 (numerical); UB(1) tested with exact adversaries (exact/README.md for ub):
  estimated E_1 ≤ 0.81 and E_0.999 ≤ 0.93, worst at r ≈ 0.372; lens-occupancy case splits cannot help above 1/3.
- No proof route for R₅ within reach of low5's tools: it needs a uniform-margin argument for fans chosen per K (Lemma FF type) or
  UB(1) on (0.301, 3/8) (ub's machinery). AWS: no low5 process running; logs trimmed (< 1 MB each).
