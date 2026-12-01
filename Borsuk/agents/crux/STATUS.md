WORKING
2026-12-01 23:09 UTC (date -u)
Current claim (numerical): type 4 (four contacts) has a contact-only rule for r ≥ ≈0.368: part 5 = deep cap {x4 ≤ c}, parts 1–4 = contact
cylinders above it (frame: e4 ⊥ contact hyperplane, short side up). Adversary max (60-start SLSQP, all pairwise ≤ 1, frame witnesses a± realised):
r = 0.375: 0.978 (c = −0.20); 0.372: 0.982 (c ≈ −0.215); 0.370: 0.988–0.990 (c = −0.22); 0.365: ≥ 1.012 (fails; cap cross-section too wide
for irregular tetrahedra, worst = 5 unit edges + 1 short edge).
Other tested rule classes (all fail at r = 0.36): Voronoi with the bottom witness, tilted cap, power diagram with polar site, apex-0 fans
(details in notes.md).
Running: type-5 near-degenerate (3/8, 0.38]: cap rule vs P7 power cells by light-contact weight (AWS a2); β₅ of the crux body Ω₃ (r = 1/3,
equilateral T, with/without frame) by CEGAR (local; ≥ 0.97 certified on samples so far).
Files: crux_adv.py (type 4), crux_adv5.py (type 5), crux_beta.py / crux_struct.py (β₅ brackets, colour-class structure), ucirc.py, notes.md, out/, aws/.
Next: close (3/8, 0.38] by switching rule; then the crux (type 3) — barrier or rule.
