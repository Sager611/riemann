DONE
2026-12-02 08:08 UTC (date -u; DONE since 08:05 UTC, goal-completion reviewer COMPLETE: review/goal_completion_review_1.md)
Node: three-contact crux (m = 3, r = 1/3, unit equilateral contact triangle), paired with cex4 (PAIR.md; review 2026-12-02_0420).
Summary: the pair deliverable (an X-dependent partition lemma tested against exact adversaries before any sweep) is met for
finite sets (S120, Q, R, D3E; TRI2 survives every exact adversary), and the compact problem is reduced by two new normal-cone
theorems: constant-width bodies split iff the closures of their singular sets do (SR, any dimension), with the finite-singular
case equivalent to colouring the singular set's diameter graph (FS). The crux is settled for constant-width crux bodies whose
singular set is finite and whose singular contact neighbours are shallow or bulge-free; open: Lemma X (finite, numerically
always true) and singular closures with infinitely many points.
Claims:
- PROVED (3 fresh reviewers; the first two found two definition gaps, repaired; then NO GAPS — review/SR_review_{1,2,3}.md; SR_note.md):
  **Theorem SR + Lemma P.** A body of constant width in ℝⁿ splits into n + 1 parts of smaller diameter iff the closure of its
  singular set does. Hadwiger (smooth) is the empty case. Borsuk in ℝⁿ ⇔ Borsuk for closures of singular sets of constant-
  width bodies. Novelty: not found (scouts: Hadwiger 1945/46, Dekster 1988/1993, Rogers 1971, Kalai 1505.04952; arXiv math.MG
  2026-11/12, math.CO 2026-11).
- PROVED (fresh reviewer NO GAPS, review/FS_review_1.md; FS_note.md): **Proposition N** (K splits into k ⇔ a closed k-cover of
  S^{n−1} with antipodal-free normal-cone saturations; margin-free) and **Theorem FS** (finitely many singular points: K splits
  into n + 1 ⇔ the diameter graph of the singular set is (n + 1)-colourable). Corollary at the crux: such crux bodies split when
  the singular contact neighbours are shallow (D3E) or bulge-free (S120); otherwise ⇔ Lemma X.
- PROVED (2 fresh reviewers; S120_note.md, review/S120_review_{1,2}.md): Lemma D3 + Theorem S120 — finite spherical sets at 120°
  with a triangle split; finite bulge-free crux sets split.
- PROVED (fresh reviewer NO GAPS, review/Q_R_review_1.md): Lemma Q (edges between non-contacts have ⟨b, b′⟩ < 0, bulges
  included) + Theorem R (finite crux sets split whenever some labelling/b-quarter choice has no cross edge between the moved
  neighbours of two contacts = TRI2).
- PROVED (fresh reviewer NO GAPS, review/D3E_review_1.md): Proposition D3E — D3's chain with bulge excess E = A^iA^j/|b|²
  (product of three excesses < 2√2); finite crux sets whose contact neighbours all have E < √2 split.
- CERTIFIED (exact points, kissat UNSAT + drat-trim VERIFIED; aws/band/w_s103/, crux_cert.py --band): band barrier — 2,203
  exact points of Ω₃^fr whose band graph [0.9799, 1] is not 5-colourable ⇒ no contacts+frame rule has margin ≥ 2.01 % at the crux.
- certified by kissat (DRAT check still running on AWS drat1 at DONE time; log aws/core/cert_s1_drat.log): far graph of 3,576
  exact points of Ω₃^fr at 0.9899 not 5-colourable (β₅ ≥ 0.9899).
- numerical: Lemma X (finite crux) — TRI2 never fails: 2,600 random/adversarial sets; exact CEGAR adversaries (crux x3b, d3p,
  canon_adv; cex4 tri2_adv) all stall. Canonical form Lemma X″ (p = the D3E contact, Q_1 centred in its shallow gap, some
  (q, j′) free): 731/731 sets; the canonical adversary stalls (≈ 380/400 rounds blocked). Claim D3′: 780/780 sets.
- numerical: band CEGAR at ε = 0.01 (AWS bc1, P-B(ii)) stopped at 08:08 UTC after DONE: 4,428 points, 78 fails, no UNSAT
  (undecided; not needed — the 2.01 % band barrier is certified). Far-graph DRAT (drat1) left running: check with
  `bash Borsuk/.scratch/aws_fetch.sh crux; tail -2 Borsuk/agents/crux/aws/core/cert_s1_drat.log` (ALLDONE + 's VERIFIED' upgrades it).
- Withdrawn: 'TRI is robust when a contact's normal cone has b-image ≠ ℝ²' (06:17); position-space robustifications are critical.
- Earlier (R075): Theorem T4 PROVED (four contacts, r ≥ 0.369); T4h CERTIFIED, not refereed (T4h_note.md, handed to p7cert).
Files: SR_note.md, FS_note.md, S120_note.md, CRUX_STATE.md (one-page summary), PAIR.md, notes.md, review/; code: crux_geo.py,
canon_test.py, canon_adv.py, d3p_adversary.py, d3prime_test.py, tri_rule_test.py, x3_adversary.py, dense3*.py, crux_band.py,
crux_cert.py; AWS outputs aws/ (canon_*, canonadv_*, d3p*, band/, core/).
Suggested TREE lines: "Root reduction (crux, SR): a constant-width body splits iff the closure of its singular set does — PROVED
(3 reviewers); FS: finitely many singular points ⇔ diameter-graph colouring of the singular set." "Type-3 crux: finite sets PROVED
for spherical/bulge-free (S120) and shallow-bulge (D3E) sets, reduced to TRI2/Lemma X with bulges (Q + R; numerically always);
compact = split the singular closure (SR); settled for finite shallow singular sets (FS-crux)."
Suggested NOGO lines: "Fixed contacts+frame rules at the type-3 crux: margin < 2.01 % even with the unit-band relaxation
(certified, DRAT)." "Fat-contact robustifications of position-space quarter rules (TRI/TRI2) at the crux are critical
(tangential near-partners); use normal-cone covers (Proposition N) instead."
Next (for whoever continues): Lemma X″ via cex4's Lorentzian monotonicity (cross pairs ⟨U_y, U_z⟩ ≥ 0, U = (ν, A, √3δ), edges
null; inversions need depth differences); singular skeletons of crux ball polytopes (finite face complexes) as the compact test bed.
