WORKING
2026-12-02 12:20 UTC (date -u)
Node: type-3 crux (Open3, m = 3), r = 1/3. Goal (BRIEF): X-dependent 5-colouring rule with uniform margin T* < 1, or exact obstruction.
Current lemma under test: CF (simplex fans) — every finite admissible crux set X has a simplex fan (apex c, rotation Q; cells =
  argmax <x - c, Q v_i>, v_i a regular simplex) whose five cells all have X-diameter <= 0.95.  PREDICTION: true (best fans 0.82-0.90
  on every hard instance, = optimum sqrt(2/3) on C15*).  STOP TRIGGER: an admissible X on which 2,000 random fans + Nelder-Mead from
  the best 8 never go below 0.95 => record the fan barrier, switch to power diagrams (25 parameters).
Results (details BARRIERS.md, NOTES.md):
- PROVED + CERTIFIED, fresh reviewer (statements and table correct; consequence wording repaired): BARRIERS.md, exact 15-point spherical
  crux set C15* (Q(sqrt3)): (A) T* >= sqrt(2/3) = 0.8165 (two-triangle core); (B) fat-contact barrier: in every 5-split of C15* into
  parts of diameter < 1 some contact is separated from one of its own crown points at distance 0.2989 — no rule keeping the
  0.299-neighbourhood of each contact in that contact's part works, even for exact finite colourings; (C) quarter barrier: every
  colouring of C15* that colours the nine crowns through one quarter-to-colour map has a pair at distance >= 0.9774 in a class —
  S120 / Theorem R / TRI2-type quarter rules have slack < 2.26 % unless they abandon the quarter rule at distance 0.2989 from contacts.
- NUMERICAL: largest beta5 of finite admissible sets found 0.841 (cex4 dcegar); annealing and greedy ascent stall at sqrt(2/3).
- NUMERICAL: rigid families fail (RJ Pi-rotation blocked at 0.97; contact-aligned regular fans give 1.0 on C15*); full simplex fans
  and power diagrams reach the optimum on C15* and 0.82-0.90 elsewhere (fan adversary: best fan stays <= 0.915).
- PROVED (short, NOTES.md §4): blow-up polarity at contacts (compact spherical sets); exact meridian identity: y = cos(th) p + sin(th) R e,
  z = cos(th') q + sin(th') R e' are diametral iff tan^2(th/2) + tan^2(th'/2) + 4 <e,e'> tan(th/2) tan(th'/2) = 0.
Suggested NOGO line: "Quarter rules and contact blobs at the type-3 crux: exact spherical 15-point set C15* (Q(sqrt3)) — any 5-split
  with parts of diameter < 1 separates a contact from one of its crowns (0.299 away); colouring the nine crowns by b-quarters forces
  a pair >= 0.9774 in a class (slack < 2.26 %). open3b/BARRIERS.md, certified, reviewed."
Files: BARRIERS.md, NOTES.md, crown_exact.py, c3b.py, cafan.py, fan_test.py, fan_adv.py, fan_struct.py, qmargin.py, qfat.py,
  rj_adv.py, rj6_adv.py, anneal.py, b5ascent.py, t_*.py, out/ (npy, logs).
Running: b5ascent.py from C15* (beta5 ascent).
Next: (1) strong fan adversary seeded with C15*; (2) look for a provable fan lemma (structure: contact cells tilted toward the Pi-point
  each contact is paired with); (3) post barriers to cex4 (crux/PAIR.md section open3b).
