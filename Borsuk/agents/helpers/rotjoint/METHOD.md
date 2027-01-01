# Chord-conditioned support bound

Numerical implementation: `joint.cpp`, `compatible.hpp`, `supports.hpp`. The construction describes an upper relaxation; floating arithmetic and sampling do not certify its sign.

**Cover all unit chords.** Let P enclose D intersected with a fan cell, with vertices V. For a chord x−y=u of norm 1, (x−y)·u=1 ensures some v,w∈V satisfy (v−w)·u≥1. Thus u lies in a cap of cosine 1/|v−w| about (v−w)/|v−w|. Group caps up to reversal using the spherical triangle inequality. If a grouped cap has axis e and cosine c, label endpoints so e·(x−y)≥c. The endpoint enclosures are P cut by e·x≥c−h_P(−e) and −e·y≥c−h_P(e). A failed slab clip retains P.

**Upper-bound the weight on each cover member.** For a support point z_i in fan direction p_i, z_i−p_i also belongs to K. If a captured endpoint is in E, then for every unit n,
```
n·z_i ≤ 1 + h_E(n) + min(0,n·p_i).
```
Both cross-distances to the endpoint are ≤1. Use this inequality with nonnegative dual multipliers: charge its RHS, subtract its LHS from the linear objective, and bound the residual by h_D. The code proposes normals by seeking separation between E and the current support-chord endpoints; only the evaluated upper bound matters. For any k, the unclipped exponent is at most 20(Σ h_i+2h_k)−69. Choose k with smallest unconditioned upper support. Maximise the resulting clipped upper weight over covering members to get w_i conditional on cell i capturing a chord.

**Upper-bound the signed score.** For U≥2, sort w_i descending and take max(0, max over 2≤k≤U of (k−1) w_(k)). Indeed B=k requires k conditional upper bounds at least as large as the actual weight. Keep the original contribution for U=0/1. This bound does not require the two captured chords to be opposed, to share an axis, or even to be mutually compatible.

**Stratification.** Split each of three iid uniforms into n intervals and sample one triple per ordered interval multiset; weight by multiplicity 6, 3 or 1. Sort sample coordinates a≤b≤c. The normalized projection of (0,a,b,c,1) onto sum zero gives the axis in one simplex-symmetry chamber. If s is the squared norm before normalization, change of density is proportional to s⁻². Its mean under the sorted uniforms is √5 π²/10: the projection slice has height 1/√2, its coordinate Jacobian is √(2/5), and the corresponding spherical chamber area is 2π²/120. Independent replicates give a numerical SE.

**Replay.** From repository root: `bash Borsuk/agents/helpers/rotjoint/run.sh REPS CUTS 4 SEED 4 R ALPHA LAMBDA 2 TIGHT MERGE STRATA`. The first cutoff is the baseline; TIGHT is the cap-cover cutoff. Set LIMIT_S if needed. No independent interval validation was attempted. An interval replay would use outward polytopes across entire axis/parameter tiles, outward cap cosines, and outward support evaluations and density.
