WORKING
2026-12-02 07:29 UTC (date -u)
Scope (orchestrator review 0420): three-contact crux m = 3, r ∈ [0.3, 1/3], first r = 1/3; paired with cex4 (PAIR.md).
Current claim (deliverable): PROVED (fresh reviewers; S120_note.md, review/) — X-dependent partition lemmas for finite sets at the
crux: Lemma D3 + Tri120 ⇒ Theorem S120 (finite spherical sets at 120° with a triangle split; bulge-free finite crux splits);
Lemma Q (every edge between non-contacts has ⟨b, b′⟩ < 0, bulges included) + Theorem R (the finite crux splits whenever some
labelling/b-quarter choice has no edge between p's moved and q's moved neighbours = rule TRI2). Tested against exact adversaries:
no failure (crux x3/x3b/d3p adversaries; cex4 tri2_adv.py — 4 seeds stuck at n = 10–38 after 100–180 rounds). P-TRI2 holds.
Results:
- PROVED (fresh reviewer NO GAPS, review/FS_review_1.md; FS_note.md): **Theorem FS** — a body of constant width in ℝⁿ with finitely
  many singular points splits into n + 1 parts of smaller diameter iff the diameter graph of its singular set is (n + 1)-
  colourable (normal-cone covers of S^{n−1} with antipodal-free cell saturations, Proposition N; odd extension of a map prescribed
  on the singular cells; V = ∅ is Hadwiger's theorem). Novelty scout: not found (closest Hadwiger 1945/46, Dekster 1988/1993;
  Dekster's 'belt of regular points' cannot exist at the crux: every great 2-sphere of normals meets a contact's 60° W-arc).
  **Corollary at the crux:** constant-width K at r = 1/3 with three contacts and finitely many singular points splits when its
  singular contact neighbours are shallow (D3E) or bulge-free (S120); in general this case is equivalent to Lemma X.
- PROVED (fresh reviewer NO GAPS, review/D3E_review_1.md; S120_note.md): **Proposition D3E** — D3's chain survives bulges with
  excess E = A^iA^j/|b|² as long as E(y)E(z)E(x) < 2√2; hence finite crux sets whose contact neighbours all have E < √2 split.
- numerical (canon_test.py, 791 sets): TRI2 with p = a contact whose shallow shadow misses Q_j always works (Lemma X′, open).
- PROVED: S120 + corollary (2 reviewers); Lemma Q + Theorem R (reviewer NO GAPS); band principle F3 (elementary).
- CERTIFIED (exact points, kissat UNSAT + drat-trim VERIFIED): 2,203 points of Ω₃^fr, band [0.9799, 1] not 5-colourable ⇒ no
  contacts+frame rule has margin ≥ 2.01 % at the crux (cex4 certified ε = 0.05 independently).
- certified (kissat UNSAT, DRAT running on AWS drat1): far graph of 3,576 exact points at 0.9899 not 5-colourable (β₅ ≥ 0.9899).
- numerical, Lemma X (only missing step for the finite crux): sufficient Claim D3′ (some ordered contact pair (v, w): v's
  neighbours having an edge to a neighbour of w miss a b-quarter) held on all 780 random/adversarial sets (d3prime_test.py, AWS
  d3p); a CEGAR adversary filling the largest linked gap (d3p_adversary.py, 8 seeds × 400 rounds) stalls with all six linked
  gaps ≥ 106° (23–31 points): new gap-fillers are blocked by the other contacts' neighbours (the D3 mechanism). Obstacle to a
  proof: D3's chain loses the bulge excess E = a^q a^r / |b|² ≥ 1 at three points (works if their product < 2√2, e.g. all E < √2).
- numerical: TRI3 (no contact in class 5) fails on a 54-point CEGAR set; TRI2 works there.
- Correction (06:17 STATUS): 'TRI robust when a normal cone's b-image ≠ ℝ²' is withdrawn — near-partners of a fat contact near
  the Reuleaux arcs approach tangentially (|b| up to √ρ), so the quantifiers are circular there too; no compact case is settled.
- PROVED (R075): Theorem T4 (four contacts, r ≥ 0.369). CERTIFIED, not refereed: T4h (T4h_note.md), handed to p7cert.
Files: FS_note.md, S120_note.md, CRUX_STATE.md (summary), canon_test.py, PAIR.md, crux_geo.py, d3p_adversary.py, d3prime_test.py, tri_rule_test.py,
x3_adversary.py, dense3*.py, crux_band.py, crux_cert.py, aws/band/, T4*_note.md, t4vert.c, cert/, review/, notes.md.
Next (superseded parts done 07:27): (1) compact crux via normal cones: for constant width K, parts x(C_i) for a closed cover C_1..C_5 of S³ work iff the
cell-saturations of the C_i are antipodal-free (exact reformulation, margins automatic; the position-space band barrier does
not apply); write it up with the crux cell bound N(x) ⊂ cap(x̂, arccos((|x|² + 2/3)/(2|x|))) and test which cell structures
defeat it; (2) Lemma X: shallow/deep split of the D3 chain; (3) monitor band ε = 0.01 runs (AWS bc1) and the far-graph DRAT check.
Suggested TREE line: "Type-3 crux, finite sets: PROVED for spherical/bulge-free sets (S120) and reduced to cross-edge-free
quarter choices with bulges (Lemma Q + Theorem R; crux); compact sets open." Suggested NOGO: "fixed contacts+frame rules at
the type-3 crux: margin < 2.01 % even with the unit-band relaxation (certified, DRAT)."
