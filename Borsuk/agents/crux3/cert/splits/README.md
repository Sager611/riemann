# Exact split certificates at crux4 (agent a research track)
Each v_<set>_V.npy holds five float directions (a rotated regular simplex fan found by evalrule.py). splitcert.py rounds them to
rationals (denominator 10^9), puts every point of the exact set in the cone of its largest exact inner product (ties to the smallest
index), and checks in exact Fractions the largest same-cone squared distance. Re-run:
  uv run --no-project --with numpy python Borsuk/agents/crux3/splitcert.py <SET.json> Borsuk/agents/crux3/cert/splits/v_<set>_V.npy
| set | n | largest same-cone distance | certified margin |
|---|---|---|---|
| cert/um_crux4_0900.json (no colouring has margin > 9.94 %) | 886 | 0.920534 | 7.95 % |
| cert/um_crux4_0875.json | 168 | 0.875098 | 12.49 % |
| cert/um_crux4_085.json | 238 | 0.870259 | 12.97 % |
| ub_exact/open4_crux4_E1exact.json | 263 | 0.804935 | 19.51 % |
| ub_exact/open4_crux4_E0999.json | 172 | 0.758383 | 24.16 % |
| cert/k6_exact.json (contacts + 30 points; file v_crux3_k6full_V.npy) | 34 | 0.749256 | 25.07 % |
| cert/um_reg03_088.json (r = 3/10; no colouring better than 0.8799) | 3,977 | 0.909907 | 9.01 % |
| cert/um_reg03_086.json (r = 3/10; forced 0.8599) | 788 | 0.882096 | 11.79 % |
| cert/um_short0365_088.json (r = 73/200 short-edge; forced 0.8799) | 2,763 | 0.89542 | 10.46 % |
| cert/um_neardeg_0909.json (r = 1/3 near-degenerate; forced 0.9094) | 1,206 | 0.921629 | 7.84 % |
| ub38 sets/polar_short_0.368.json (Open4 polar stars, union-bound adversary; floats taken as exact binary rationals) | 1,324 | 0.856874 | 14.31 % (one cone empty) |
| ub38 sets/polar_reg_0.3689.json | 1,296 | 0.849646 | 15.03 % (one cone empty) |
| ub38 sets/polar_reg5-0.02_0.372.json (Open5) | 1,127 | 0.871311 | 12.86 % (one cone empty) |
| low5 exact/ub_drq0372.json (Open5, r = 0.372, exact) | 1,323 | 0.762214 | 23.77 % |
| low5 exact/ub_adv036.json (Open5, r = 0.36, exact) | 1,975 | 0.867225 | 13.27 % |
| ub_exact/open4_short0365_E0999.json | 168 | 0.786994 | 21.30 % (one cone empty) |
| ub_exact/open4_short0368_E1exact_best.json (largest E₁ found, 0.762) | 273 | 0.833319 | 16.66 % (one cone empty) |
| low5 exact/crux5_r333.json (Open5 r = 5592405/2²⁴; certified: Open5Fin false for η > 9.723 %) | 48 | 0.902784 | 9.7216 % — the fan matches the certified ceiling to 1.4·10⁻⁵ |
