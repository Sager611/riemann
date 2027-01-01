# FORM II — numerical obstruction
**Numerical:** The strongest model gives c = −0.8193606772 with a matching sparse dual on the 5,376 interior rows. No positive survivor to price on the 768 excluded rows or axial supports.

| Added family | Total columns | Rank [1,F;0,H] | c | Gain |
|---|---:|---:|---:|---:|
| FORM I | 58 | 56 | −1.79991486 | — |
| Site moments | 68 | 66 | −1.68581240 | .11410246 |
| Tangent projections | 114 | 79 | −1.53051014 | .15530225 |
| Scalar pairs | 136 | 101 | −1.24274145 | .28776870 |
| F–G contractions | 215 | 161 | −0.89861819 | .34412326 |
| G–G differences | 222 | 168 | −0.84773609 | .05088210 |
| G–G mixed contractions | 230 | 176 | −0.81936068 | .02837541 |

- **Numerical dual:** `gg_mixed.json` stores 169 row weights (min 5.55e−5) and seven degree weights (min 3.01e−7; k=1,3,5,7,9,11,19), row IDs, primal, and all 230 balances. Mass error 2.2e−16; max balance 6.25e−17 raw, 6.31e−15 scaled. Support matrix rank 176, smallest scaled singular value .00422.
- **Numerical primal:** Worst row excess 3.00e−12; min Hβ −7.28e−12, min inactive Hβ 3127.24. Rank cutoff 1e−9 lies between singular values .182 and 3.72e−12. A second scaling gave the same c to 12 digits.
- **Numerical checks:** All 120 signed S₅ actions checked (max 7.11e−15); applicable kernel nulls through k=42 checked (max relative 2.94e−16). `METHOD.md` derives the mean cancellations. All stages' saved supports replayed: `bash Borsuk/agents/helpers/rotlift/run.sh --replay`.
- **Limit:** This is a finite floating-point obstruction for the imposed mean cone, not an exact dual, an exact geometry check, or a counterexample to W.
