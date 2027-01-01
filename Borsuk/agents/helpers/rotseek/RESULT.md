# m=20 result

**Numerical:** Beat the old .7835 point estimate without reaching .90. For fixed-prefix body 700794 (R²=.3540505454), the best fresh U lower estimate is .81846 (SE .00768), with J lower .81785 (SE .00764). These are not proofs or a rejection of .90.

| Fresh sample | U lower ± SE | U upper ± SE | J lower ± SE |
|---|---:|---:|---:|
| 8192, `final2.tsv` | .81318 ± .00673 | .89930 ± .00627 | .81278 ± .00673 |
| 6144, `final3.tsv` | .81846 ± .00768 | .89361 ± .00722 | .81785 ± .00764 |

**Numerical evidence:** The 6144-frame recheck has 5,366 U witnesses, 508 unresolved and 24,846 excluded cells; 5,362 jointly witnessed. Counts union the independently rechecked unary and joint witnesses; the TSV U-low columns are unary only. J inherits U's upper bound. The best adaptive screen, 700794, had U lower .87409±.01248 and J lower .87254±.01243 (`hold4.tsv`); adaptive pairs are not a fixed-body expectation. Earlier fixed-prefix 470137 had U [.79185,.88872], J ≥.79173 (`dense1.tsv`).

**Certified seed only:** `exact.cpp` rechecked 263,100 points, four positive-weight contacts and R²=398625476112118/2⁵⁰. The support enclosures cover every centered width-one completion of that seed with the prescribed inner ball. Counts, clipping and SEs remain numerical.

**Generator and budget:** Body seed 6102217; `seek.py`, `METHOD.md`. Novel even-field chord steering, skew opposed contact pairs and reflected averages. 3630 screens (401,600 frames), 95 initial fresh retests (175,104 frames), then fixed-prefix checks. Final2/3: key 700794, seeds 116033959/116033977, size 256, 131,072 prescribed extension directions, 14 proposal frames per independent block, `--opt slab --fast --exact-seed --sparse`; final3 adds `--refine`.

**Failures and doubts:** The full 8192-frame all-prefix run timed out at 390 s (153 MB), with no estimate. Sparse and selective-refinement runs took 26 s and 36 s. No joint impossibility test or expected inequality was certified.
