WORKING
2026-12-02 23:55 UTC (date -u)

Node: n = 4, rigorous union bound UB(1) for central regular-simplex fans on 1/3 < r <= 3/8 with m >= 4 contacts (Open4 top, Open5 top).

## Current claim
UB(1) is numerically true on the range but has its least room at the top (sup E_1 ~ 0.77 Open4 at r -> 0.369, ~ 0.81-0.83 Open5 at
r ~ 0.372). The extremal structure is new and explicit ("polar stars"). Contact confinement does NOT give an X-free bound: every
X-free union bound tested is > 1 (full body 4.2, half-body 1.39). A proof needs the same global capacity inequality as cap's M2,
with less room. Writing NOTE.md (transport lemma = proved; structure = numerical).

## Predictions / decisions (written before runs)
1. Anatomy: "contact-free bad cells carry >= 10 % of E_1" FAILED (1-4 %); E_1 ~ sum of contact-star captures (each 0.18-0.26).
2. grow38 (22:55): greedy augmentation of the polar set at r = 0.368 adds <= 0.05 -- HELD (0.7625 -> 0.7658; the set is saturated:
   no feasible candidates after 14 rounds). Decision taken: refutation (E_1 >= 1) dropped at the Open4 top.
3. Half-body X-free bound (23:40): E_free(Omega cap {y_4 >= 0}) at regular 0.368 = 1.39 (lower estimate, 100 rotations) > 1:
   the one-sided X-free route is dead.

## Results so far (NUMERICAL unless marked)
- Polar stars: four contacts, all partners (sphere + interior) on one side of H = span(contacts), whole feasible one-sided partner
  regions are mutually compatible up to trimming: E_1 = 0.27 (r 1/3), 0.37 (0.338), 0.40 (0.34), 0.46 (0.345), 0.61 (0.355),
  0.67 (0.36), 0.73 (0.365), 0.77 (0.368), 0.76 (0.369) at the regular configuration; short-edge vertex 0.23/0.34/0.38/0.63/0.70/0.72.
  At r = 1/3 it beats crux3's Open4 adversaries (0.21) but not Open3's X0 (0.40). Open5 (4 heavy + light north contact):
  0.81 (lam5 0.02, r 0.372), 0.74 (lam5 0.08); the light contact never keeps partners. Four contacts at r = 0.372: 0.83.
- X-free one-sided contact-star bound sum_a F_a^+: 0.85 (r 0.36), 0.91 (0.365), 0.955 (0.369) regular; two-sided 1.44-1.61.
- Contact-adapted twist family (v_0 = +-n, Haar twist on H): E 0.27-0.33 on one-sided sets, but 0.65 on crux3's two-sided reg036
  set (Haar 0.57): not uniformly better than Haar.
Files: anat38.py, percontact38.py, partreg38.py, geo38.py, polar38.py, fplus38.py, onesided38.py, onesided38b.py, grow38.py,
twist38.py, efree38.py, efreec38.py (cert4 driver, too slow), efreed38.py, bodydiam38.py.

## Next
NOTE.md: Lemma T (homothety transport, proved) + structure + barriers + recommendation; fresh reviewer on Lemma T.
