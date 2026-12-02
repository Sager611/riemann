WORKING
2026-12-02 22:35 UTC (date -u)

Node: n = 4, rigorous union bound UB(1) for central regular-simplex fans on 1/3 < r <= 3/8 with m >= 4 contacts (Open4 top, Open5 top).

## Plan (decisions named before runs)
1. DONE Anatomy of the worst exact adversaries. Prediction "contact-free bad cells carry >= 10 % of E_1" FAILED: they carry 1-4 %
   (Enc 0.017/0.028/0.002/0.008 of E_1 0.72/0.69/0.80/0.67); E_1 ~ sum over contacts of the star captures (each 0.18-0.26).
2. Transport lemma (homothety): UB_T(r) => UB_1(r/T^2). Decision: how much of the range reduces to cap's r = 1/3 problem.
3. Refutation search only with a named threshold: exact admissible X with E_1 >= 1 (decides the UB route at that r).

## Results so far (all NUMERICAL unless marked)
- Polar stars (new explicit family): four contacts (regular tetrahedron in H), every sphere partner of every contact on ONE side
  (y_4 >= 0) of H, trimmed to diameter <= 1: E_1 = 0.46 (r 0.345), 0.61 (0.355), 0.67 (0.36), 0.73 (0.365), 0.76 (0.368-0.369);
  beats the adversarial searches at the regular configuration (crux3: 0.573 at 0.36). Four contacts outside Open4: 0.82 (0.372).
- X-free star bounds (regular / short-edge configuration): two-sided sum_a F_a = 1.44-1.61; ONE-SIDED sum_a F_a^+ = 0.85 / 0.85 (0.36),
  0.91 / 0.89 (0.365), 0.955 / 0.917 (0.369): below 1 on Open4. Partners of one contact on opposite sides are > 1 apart (max 1.13).
Files: anat38.py, percontact38.py, partreg38.py, geo38.py, polar38.py, fplus38.py.

## Prediction before grow38 (2026-12-02 22:55 UTC)
Greedy augmentation (interior + sphere partners of any point) of the full polar-star set at r = 0.368 (Open4, regular contacts,
fresh E_1 ~ 0.76) adds <= 0.05 (fresh E_1 <= 0.82). Stop: 300 rounds or 15 min CPU. Decision: fresh E_1 >= 0.95 -> pursue an exact
refutation (certified E_1 >= 1); else polar stars are near-extremal at the Open4 top and refutation is dropped there.
