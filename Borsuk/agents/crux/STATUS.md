WORKING
2026-12-02 05:30 UTC (date -u)
Scope (orchestrator review 0420): three-contact crux m = 3, r ∈ [0.3, 1/3], first r = 1/3; paired with cex4 (PAIR.md).
Current claim: PROVED (2 fresh reviewers; S120_note.md, review/S120_review_{1,2}.md) — the X-dependent lemma: Lemma D3 (not all three
contact-partner direction sets can be 90°-dense) + sph's Lemma Tri120 give Theorem S120: every finite spherical set in ℝ⁴ at
diametral angle 120° whose diameter graph has a triangle splits into 5 parts; Corollary: every finite diameter-1 set at the crux
(m = 3, r = 1/3) whose contact-plane projections lie in the contact triangle (e.g. all spherical ones) splits. Novelty scout: not in
arXiv (KMW 2301.13076 only conjectural; Chalmers 2611.17375 and Tolmachev 2611.16775 prove b(4) ≤ 6); sph left 120° open.
Results:
- PROVED: Theorem S120 + bulge-free crux corollary (above). Removes the fixed-partition obstruction where it lives (on the sphere).
- PROVED (elementary, PAIR.md F3): band principle — fixed rules only need to avoid distances in [1 − ε, 1] inside classes.
- numerical (exact certificate running, AWS bcert1b): band-UNSAT of Ω₃^fr at [0.98, 1] on a 13,476-point sample (2,203 working
  points, 874 of them interior): fixed contacts+frame rules have margin < 2 % even with the band relaxation.
- certified (kissat UNSAT; DRAT check running, AWS drat1): far graph of 3,576 exact points of Ω₃^fr at 0.9899 not 5-colourable (β₅ ≥ 0.9899).
- PROVED (R075): Theorem T4 (four contacts, r ≥ 0.369). CERTIFIED, not refereed: T4h (T4h_note.md), handed to p7cert.
Files: S120_note.md, dense3.py, s120_test.py, PAIR.md, crux_band.py, band_test.py, crux_cert.py (--band), T4_note.md, T4h_note.md,
t4vert.c, cert/, review/, notes.md, HANDOFF_p7cert.md.
Next: bulge extension ('Tri120 with fat contacts'): near-contact points and near-planar bulge points take contact colours, D3 for
the remaining neighbours (D3 has slack 2√2); then the compact (ε-margin) version. Band ε = 0.01 runs and both certificates continue.
Suggested TREE line: "Type-3 crux, spherical/bulge-free finite sets: PROVED (S120 = Lemma D3 + Tri120; crux). Open: bulge points
(always present in complete bodies) and compact sets." Suggested NOGO: "fixed contacts+frame rules at the type-3 crux: margin < 2 %
even with the unit-band relaxation (numerical; certificate running)."
