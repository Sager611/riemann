WORKING
2026-12-02 16:23 UTC (date -u)
Node: type-3 crux (Open3, m = 3), r = 1/3.  Goal (BRIEF): X-dependent 5-colouring rule with uniform margin T* < 1, or exact obstruction.
Headline: no proof, no counterexample.  The fan rule CF0 is unrefuted and PARKED; its certification is reduced EXACTLY to a finite
system (Lemma FF/FF*) but measured to be out of reach; the most promising proof target is the union-bound lemma UB(T) (UB.md), which
would give the compact crux at r = 1/3 directly and has a factor ~2.5-5 of room at T = 0.999-1 against every adversary.

PROVED (reviewed):
- BARRIERS.md (exact C15* ⊂ Q(sqrt3)): (A) T* >= sqrt(2/3); (B) every 5-split into parts of diameter < 1 separates some contact from
  one of its crowns (0.2989 away) — fat contact cells fail; (C) quarter rules on the crowns force a pair >= 0.9774 (slack < 2.26 %).
- CERT.md Lemma FF: a finite family of closed 5-cell partitions with no blocking configuration (2M points of Omega_3, pairwise <= 1
  with the contacts, a pair >= T in one closed cell of each partition) splits every compact crux set into parts < T (M = 1 = crux's
  Lemma B).  Lemma FF*: for central fans FF is exact — CF0 for compact sets <=> some finite family is unblockable.
- UB.md: UB(T) => compact crux at r = 1/3 (a positive-measure set of fans is good); E[#bad cells] = 5·P(one cone bad) (Haar +
  simplex symmetry); UB(1) => UB(T_0) for some T_0 < 1 (Dini on the Blaschke space); cell angle u·v >= −2/3 (reviewer's proof) and
  the shell bound rho(T) = sqrt(T^2 − 5R^2/9) − 2R/3 (cex4); contact star X_0 = contacts ∪ Sigma_0 (the whole 120-degree sphere
  around p_0, diameter exactly 1) is a compact admissible set.
- NOTES.md §4: blow-up polarity at contacts; meridian identity.
NUMERICAL (outcomes of tested runs):
- CF0 (central simplex fans, 6 parameters) — CORRECTED WORDING (review 1617): the best central fan EQUALS the optimum t(X) on every
  hard set, so on cex4's certified set tstar_r333 it is >= 0.902793 (DRAT; measured 0.9028), and the MAXIMUM over all hard sets known
  is 0.9036 (cex4 cb_r333_f; 16 sets: 0.8165-0.9036, eval_central.py 20,000 rotations + Nelder-Mead).  My earlier line 'best fan
  <= 0.884 on every hard set' referred only to the dcegar/fan-adversary sets (whose t(X) is lower) and is withdrawn.  Open3 sets
  r = 0.30/0.32: 0.853-0.894 (= their t(X)).  Adversaries built for fans (measure: P_good 0.095 at 615 points; NLP rotation-blocking;
  cell-targeting) never produced a set whose best fan exceeds its t(X) (all their sets have best fan <= 0.87).
- Finite families are blockable: random families of 3-20 fans (mine, T = 0.999) and 10-16 (cex4, verified) and designed families of
  <= 19 fans (famcegar) by tailored easy sets; DFS B&B: M = 6 undecided in 40 min; box-CEGAR (sound; a float-'UNSAT' trap caught):
  spherical m = 20 obstruction after 36 fans, m = 24 out of memory, full crux m = 12 obstruction.  => certification PARKED.
- UB: E[#bad cells] at T = 0.999: <= 0.38 on every set (cell-targeting NLP adversary 3 x 40,000 steps: fresh 0.28-0.32; resampled
  chains 0.33-0.39 train; contact star 0.37); T = 1: contact star 0.19 ~ q*(120°) = 0.2025 (one-cell constant); T = 0.995: 0.38-0.47;
  T = 0.99: 0.85+ and rising (likely false); T = 0.97: > 1.  Partial stars at three contacts 0.08-0.22.  Open3 r = 0.30/0.32: ~0-0.1.
- Rigid families die: RJ Pi-rotation (0.97), contact-aligned regular fans (1.0 on C15*); exact orthant embeddings fail on C6.
Files: BARRIERS.md, CERT.md, UB.md, NOTES.md; code c3b.py, crown_exact.py, eval_central.py, rot_measure.py, measure_adv.py,
  incblock.py, ubinc.py, blockopt.py, famcegar.py, bb_block.py, cegar_sph(2).py, cegar4d(2).py, sound_sph.py, star.py, star_split.py,
  multistar.py, qstar.py, contact_share.py (+ older fan/quarter scripts); out/, aws/ (data, gitignored npy).
Running: AWS sph20v2 (spherical box-CEGAR, 54 fans, all fake sets escapable so far: a spherical certificate if it reaches UNSAT);
  ubincC_s11/12 (UB chains).
Next: monitor; if sph20v2 reaches UNSAT, export CNF + boxes + fan directions for cex4's exact re-check (DRAT); otherwise stop it at
  the deadline.  Suggested NOGO/TREE lines: see CERT.md §3-4 and UB.md (finite-family certificates for fans need large families;
  UB(T) as the proof target).
