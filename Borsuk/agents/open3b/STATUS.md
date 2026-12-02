WORKING
2026-12-02 13:02 UTC (date -u)
Node: type-3 crux (Open3, m = 3), r = 1/3. Goal (BRIEF): X-dependent 5-colouring rule with uniform margin T* < 1, or exact obstruction.
Orchestrator review 1218 (#1 action for open3b + cex4): test CF's 0.95 claim adversarially; attempt certification over its full space.
Current lemma: CF0 (CENTRAL simplex fans, rotation only, 6 parameters) — every finite admissible crux set X (r = 1/3) has Q in O(4)
  whose fan (cells argmax <x, Q v_i>, v_i regular simplex) has all cells of X-diameter <= 0.95.  (CF0 => CF => compact crux at r = 1/3
  by the compactness principle; open3/CRUX_AFTER_X.md.)
Evidence so far (NUMERICAL): best central fan <= 0.884 on every hard set (cex4 T* sets 0.872-0.903 attained exactly by fans; dcegar
  stalls; C15* sqrt(2/3)); random Haar rotations are good with probability 0.25-0.96 at T = 0.95 (rot_measure.py: dc stalls 0.26/0.28,
  completions 0.54/0.68, T* sets 0.63-0.82, Lemma X cex 0.96) and 0.48-0.96 at T = 0.97.  Exact orthant embeddings (a linear-algebra
  shortcut: Gram matrix completely positive of cp-rank 5 => margin 1/5) FAIL already on C6 (orthant.py; max-min coordinate -0.134).
Running (2 local jobs max): measure_adv.py — adversary that MINIMISES the measure of good central fans (greedy blocking of a fixed
  2000-rotation Haar sample, targeted candidates).
  PREDICTION P-M (written 13:02 UTC by date -u, before the runs): within 400 steps P_good(sample) drops below 0.02, but the best central fan of
  the final set (20,000 fresh rotations + Nelder-Mead from the best 10) stays <= 0.94 (CF0 survives; a union-bound measure proof does
  not).  FALSIFIER: best central fan > 0.95 on the final set => candidate fan barrier: exact set + box cover of O(4) by bad-pair
  certificates.  STOP TRIGGER: 400 steps or P_good(sample) = 0 => evaluate, report, stop.
Results (details BARRIERS.md, NOTES.md):
- PROVED + CERTIFIED, fresh reviewer: BARRIERS.md, exact 15-point spherical crux set C15* (Q(sqrt3)): (A) T* >= sqrt(2/3);
  (B) every 5-split into parts of diameter < 1 separates some contact from one of its own crowns (0.2989 away): fat contact cells fail;
  (C) quarter rules (one b-quarter-to-colour map on the nine crowns) force a pair >= 0.9774: slack < 2.26 %.
- NUMERICAL: rigid families fail (RJ Pi-rotation blocked at 0.97; contact-aligned regular fans 1.0 on C15*); fixed spherical rules are
  near-critical (band graph [0.97, 1] on 2,000 random spherical points: SAT undecided in 600 s; sph_band.py).
- PROVED (NOTES.md §4): blow-up polarity at contacts; meridian identity (y = cos(th) p + sin(th) R e, z = cos(th') q + sin(th') R e'
  diametral iff u^2 + u'^2 + 4<e,e'> u u' = 0, u = tan(th/2)).
Files: BARRIERS.md, NOTES.md, crown_exact.py, c3b.py, fan_*.py, cafan.py, central_fan.py, cfan_sph_adv.py, ffam_adv.py, rot_measure.py,
  measure_adv.py, orthant.py, sph_band.py, core.py, d4test.py, anneal.py, b5ascent.py, rj*_adv.py, q*.py, out/.
Next: (1) P-M runs; (2) structural lemmas for central fans (shell reduction, Petersen bad-pair zones) toward a measure/degree proof.
