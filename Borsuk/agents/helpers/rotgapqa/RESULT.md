# No-tie-tax audit

**Certified:** Pass. At ε=1/2000, τ=5ε=1/400 and D=100001/100000, the eight-tile Haar bound is −9613250825614733601/92233720368547758080 (<−0.104227), with no separate tie term.

- **Proved — transfer:** In [DEFECT.md §4](../../borsukten4/DEFECT.md), width gives hull diameter ≤1+ξ<D, and 2ξ+ξ²<2ε² for ξ=1/4000001. The transverse-segment translation has length <ε/√2, preserves the unit chord, and makes its transverse endpoints straddle zero. The same-cell cone bound gives original line distance >.21; the corrected axis intersection therefore has |μ|>.20. A corrected line on the axis itself is impossible.
- **Proved — pole masks:** Use raw coordinate differences (normal length √2), so the gap shift is <ε and the label's pole gap is <ε/|μ|<τ. For minimum gap ≥τ the apex is forced; dividing the relaxed inequalities uses ε/tier, with tier ≤ true minimum gap. For the south pole reflect the axial coordinates and swap endpoints to retain a≥b. `integral.cpp` uses north bit 4/min gap 3, south bit 0/min gap 1. Threshold-straddling leaves retain the apex and all candidates with gap lower bound ≤τ upper bound; union before counting.
- **Proved — generator:** For fixed oriented opposite contacts, .3138≤R²/D²≤1/3; the angle boxes cover equality, including 3θ=π. `generate.py` uses R,D,D/2 for actual support and R+ε,D+ε,D/2+ε for corrected endpoints, retaining unit chord length. For regular poles a zero transverse height either forces a nonnegative shifted numerator (omit the cap) or is impossible.
- **Proved — Gram and weights:** The norm enclosure uses all 10 Gram entries, maximum diagonal and the coordinate-range floor. Ambiguous edge divisions keep the pole possible. Width gives h≥1−H(−c) from the upper envelope H. For k mask labels the true signed score is bounded by (k−1)w⁺ if k≥2, zero if k=1, and −w⁻ if k=0. These bounds hold at every azimuth; only the sorted Haar axis is averaged. Its |Px|⁻⁴ chart density and root volume 1/6 give 10/(π²√5)>9/20, used in the correct direction for a negative sum.
- **Certified — replay:** The integer aggregator reproduced the bound from the existing depth-18/24 logs. Fresh depth-24 tile 1 matched the table hash, exact numerator −4587621989362253323560812544 over 2⁹⁴, and fingerprint `9640d99d25cfc33e`; see [audit-replay.log](audit-replay.log). Tiles 2–8 used the existing depth-18 log.

Clean-directory replay (Bash; set `ROTGAP` to the source directory before entering the clean directory):
```bash
set -e
cp "$ROTGAP"/{generate.py,integral.cpp,check.py} .
python3 -B generate.py 1/2000 1/400
c++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off integral.cpp -o integral
{ echo 'params 1/2000 1/400'; ./integral 0 18 1 18 || test "$?" -eq 1; } > d18.log
{ echo 'params 1/2000 1/400'; ./integral 1 24 1 24; } > d24.log
python3 -B check.py d18.log d24.log
```

**Scope:** No blocker found on the stated width-one band and oscillation threshold. No formal check or larger oscillation claimed.
