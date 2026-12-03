# Exact refutation suite at the equilateral endpoint r = 1/3 (cex4; 2026-12-02 21:01 UTC)
Role (review 2013): refute claimed rules / bounds on exact admissible sets. Every entry: exact coordinates, verified admissible
(diameter ≤ 1, circumradius 1/√3 with the three contacts). Use: a rule claiming margin T on Open3 at r = 1/3 is refuted by any set
here on which the rule's partition has a part with a pair ≥ T (exact distance).

| set | points | exact data | certified property | refutes |
|---|---|---|---|---|
| sets/tstar_r333.npy + out/tstar_r333_cert.json | 46 | rationals (cert JSON), contacts in ℚ(√3) | every 5-colouring has a monochromatic pair ≥ 0.902793 (kissat + drat-trim; tstar_check.py) | any rule claiming margin < 0.902793 |
| out/tstar_s10_cert.json / out/tstar15_cert.json | 39 / 15 | same | ≥ 0.897478 / ≥ 0.87208 | margins below those |
| open3/cex_points.txt (435-point Lemma X set) | 435 | ℚ(√3) | TRI2 fails for every contact pair, shift and rotation (x_check.py) | TRI2-type quarter rules |
| out/hexblock_points.txt | 27 | ℚ(√3) | blocks labelling (p, q) at every rotation for uniform half-open conventions (hexblock_exact.py) | uniform-convention quarter rules |
| aws/bandcert_095.json (crux convention, rotate x1x2 by 90°) | 391 | rationals inside Ω₃^fr | band graph [0.95, 1] not 5-colourable (DRAT) | fixed contacts+frame partitions with margin ≥ 0.05 (crux: ≥ 0.0201) |
| open3b/exact/open3_star_exact_{200,4000}.json | 403 / 8,003 | rationals, EXACT unit pairs | exact contact-star samples | claims about diametral-pair structure (Lemma M equality, star chords) |
| sets/C15star.npy (C15*, = open3b's p3c) | 15 | Q(√3) (c15_exact_check.py) | exact blocker of every cover with contact caps > 60° (CAP60, reviewed); NC(β) depth +2.14° for all β | contact-anchored normal covers |
| X_0 = {p} ∪ Σ_p (continuum) | — | algebraic | E_1(X_0) ≈ 0.40; rigorous lower bound in progress (cert_star2.py) | UB claims sup E_1 < bound at r = 1/3 |

Normal-space harness: nc_scan.py CONF.npy r (forced cells, NC(β) depth per β); normal_conflict.py (forced-cell conflict graph, χ).
Harness: give the rule as a function X ↦ labels; check every same-label pair with exact arithmetic (Fractions / a + b√3 as in x_check.py).

- NC21_0.33327 (cex4, 2026-12-03 01:58 UTC; CERTIFIED, reviewed): 21 points in Q(√3) at r = (3361/5822)² ≈ 0.3332672 — contacts, poles R b̂_i, 9 crowns, 6 pole partners z_i± (rational unit w_±, Π-rotated) — blocks NC(β) for every β (cert_nc_below.py, 2° grid + Lipschitz). Files: out/ncb33327.json (exact), out/ncb33327_X.npy; nc_below.md. Use: any rule claimed below 1/3 must survive it.
- NC21_0.33258 (cex4, 2026-12-03 02:23 UTC; CERTIFIED, same reviewed checker): as NC21_0.33327 with t = 2669/10000, r ≈ 0.3325821; every β blocked (0.25° grid + Lipschitz). Files: out/ncb_03326.json, out/ncb_03326_X.npy.
