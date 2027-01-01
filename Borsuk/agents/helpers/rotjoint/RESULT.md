# rotjoint result

**Numerical: chord-conditioned weights resolve the sampled sign at (.314, 0, π−2θ).** For two full rings, arbitrary captured chords and no axis restriction, the signed upper estimate is **−.02352 ± .00528 SE** (approximate 95% replicate interval **[−.03569, −.01134]**).

- **Numerical:** `strat-confirm.tsv`: 9 independent stratified replicates, 2,300 axes each. Same-axis outer baseline −.01225 ± .00579 SE; paired change **−.01126 ± .00108 SE**. No support-width inconsistencies flagged.
- **Numerical:** `cond-pilot.tsv`: 2,048 IID axes, independent seed; paired change −.01255 ± .00579 SE. `replay.tsv` reproduced the first two confirmation rows to printed precision after rounding the early accept to the full baseline cap. That change can only raise a score, by at most 4×10⁻⁸ per axis.
- **Numerical:** `pilot.tsv`, `core.tsv`, `pairs.tsv`, and `dual-pilot.tsv` show no material change at 2,048 axes for antipodal patches, the shifted-D support bound, the 40-cut pair clique, or the unconditional support-chord dual.

`METHOD.md`: cover every unit chord by opposite vertex-difference caps of an enclosing cell polytope. On each cap, constrain the support chords to stay within distance 1 of both captured endpoints. Rank the cell-conditional weight bounds to control the positive signed score. No lower-only chord search enters the improvement.

Replay from root: `LIMIT_S=520 bash Borsuk/agents/helpers/rotjoint/run.sh 9 120 4 814249 4 .314 0 0 2 65 .9995 23`.

**Doubts:** Floating cuts/supports and sampling are not certified. This is one parameter point, not a neighborhood. Stopped at the verified numerical sign; larger radii not probed.
