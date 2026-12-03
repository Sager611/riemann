# Exact split certificates at crux4 (agent crux3)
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
