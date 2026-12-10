# Q12 follow-up: strict feasibility survives both additions

**Claim for review.** At \(c=433/625\), the free 238-cap assignment `strong.json` satisfies all pair constraints, all 441 specified cuts, (F), and both prohibitions in the stabilizer orbit. In fact all ten four-cap folds pass, and the pairs and 451 cuts pass at the stricter threshold \(t=c-10^{-6}=692799/10^6\). No claim on the other (M) cuts.

**Coverage.** Same 238 mandatory rows as `n7M/REVIEW_REQUEST2.md`: 126 Boolean rows with antipodes, 112 radial rows of sizes 2–5. The old cuts are 91 radial cofaces, 35 Boolean tetrahedra, and 315 Boolean `1+2+2` triples. For the ten new cuts, replace each pair from `(z3,z5,z25,z81,w49)` by the Boolean row of its omitted-mask union. The (2 3) label swap fixes `3,5,81,57` as a set; (4 7) sends it to `3,5,25,113`. These fold `(z25,w49)` and `(z81,w49)`, respectively. Since no folded cut overlaps at \(t\), each has at most three hits at \(c\); summing gives (F). No symmetry or frozen centres enter the certificate.

**Exact checker.** `verify_strong.py` reuses the reviewed `n7M/check_restricted.py` integer loader, signed comparisons and rational hull witness. It accepts nonzero integer rays in \(H\), builds radial rays with positive integer coefficients on the given axes, and assigns complementary Boolean rows by negation. Singleton and opposite six-face radial witnesses duplicate Boolean rows: the singleton pair bounds give strictly negative off-diagonal dots; a dependence of the seven axes in dimension six cannot have mixed signs (the equal positive combinations would have negative mutual dot), or omit an axis (take its dot). Its strictly positive coefficients put \(-v_i\) on the opposite face.

For a common-label pair, only a negative raw dot is squared against \(t^2\|r\|^2\|s\|^2\); for a disjoint-palette pair the raw dot must be negative and its square at least \((2t^2-1)^2\|r\|^2\|s\|^2\). For each of the 451 cuts, take the Gram matrix of outward cap rays \(-r_i/\ell_i\), where \(\ell_i=2^{-40}\lfloor 2^{40}\|r_i\|\rfloor>0\) by integer square root. Scale this Gram matrix by \((c/t)^2\): finding a convex combination of norm at most \(c\) in the scaled rays gives one of norm at most \(t\) before scaling. The inherited checker tests rational affine projections and only certifies nonnegative weights summing to one at the stated norm bound. A common cap point at \(t\) would have dot product \(>t\) with every outward ray and therefore with that convex combination, impossible. Thus the replay gives geometric slack at \(c\), not just floating tolerance.

**Replay (repo root).** SHA-256 of `strong.json`: `54600326f0dc7f407b746a0edb2a694c9db2473e02d8b48dfaf9f2c5b425498e`.

```sh
export UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 MallocLargeCache=0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=Borsuk/agents/n7ineq
bash .scratch/memcap.sh 290 15 uv run --no-project --python 3.11 --with numpy python -O "$p/verify_strong.py" "$p/strong.json"
```

Expected: `238 caps; all pairs + 451 cuts at c=692799/1000000`. Replacing the JSON argument by the original `n7M/joint_free_skeleton_orbit.json` rejects at the exact fold `3,5,81,57`. The original `--skeleton --orbit` checker separately accepts the new JSON at \(c\). One free warm start (`fit_strong.py`, 100 L-BFGS-B iterations); no optimizer trust or further search. Full (M), the row-3 cap and SNAP⁺ stay open; no compact-transfer or Lean claim.
