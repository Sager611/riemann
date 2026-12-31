# Five fixed normals, a common phase and four offsets

**E5 passes all 38 registered finite samples at .94722327.** The same set of five normals, one angle, four independent offsets and two discrete reflections suffice. This does not imply the theorem for all finite inputs. [STRESS.md](STRESS.md) gives the finite system, an offset elimination and why a stationary solution does not suffice.

## Exact family

The first line of [family.tsv](family.tsv), read as a 5×4 matrix with exact terminating decimals, is N. The next three lines are shape modes V₁,V₂,V₃. For p=5,…,8 use

> U=N+Σ_{j=1}^{p−5} aⱼVⱼ, |aⱼ|≤.45.

Rotate the transverse columns jointly by angle θ, then optionally reflect planar coordinate 2 and/or transverse coordinate 4. Add biases b₁,…,b₄ with b₅=0. Assign to the largest resulting affine score. E5 needs **no shape parameter**. The reflections are discrete choices; they cannot be silently fixed when trying to disprove the rule. The number of continuous parameters is p. For the proof objective, use the [strict score exclusions](E.md#exact-finite-system) with exactly these normals and threshold .9485.

## Cost of reduction

All ratios are attained finite upper bounds, not asserted optima. Losses compare the same 38 inputs to [E19](allverified.tsv). The maximum loss column is the worst **matched** difference, not a difference of maxima. A restricted family can appear to beat the unrestricted fit because these are different heuristics.

|Parameters|Mean T|Worst T|Mean loss|Maximum loss|Worst-loss input|
|---:|---:|---:|---:|---:|---|
|19|.928678|.94719764|—|—|—|
|8|.930834|.94663969|+.002156|+.02122413|lens13-1742|
|7|.932284|.94710471|+.003606|+.02547347|lens19-8|
|6|.934636|.94710471|+.005958|+.03922829|nine-7839|
|5|.939177|.94722327|+.010499|+.03922829|nine-7839|

[reducedcheck.tsv](reducedcheck.tsv) gives all 152 integer upper bounds (p=5,6,7,8, units 10⁻⁸). E5's worst input is decagon-191, E6/E7 lens19-8, E8 star-1021. The first eight inputs are the [C regression samples](COMPLETIONS.md); the remainder are the [thirty earlier controls](../borsukcomplete4/PROOF.md). This is in-sample compression, not a held-out test or a lower bound on the number of parameters needed.

## Reproduction

First replay [the eight inputs](COMPLETIONS.md) and [the controls](../borsukcomplete4/PROOF.md#certificate-replay). In this directory:

    python3 -B -O scorecheck.py --controls
    python3 -B -O reduced_check.py >work/reduced.out
    cmp work/reduced.out reducedcheck.tsv

[reduced.tsv](reduced.tsv) fields: name, p, reflection bit on coordinate 2, sign on coordinate 4, approximate search T (ignored), angle, four offsets, then p−5 shape coefficients. The replay proposes rational t by rounding tan(θ/2) to 12 decimal places. It uses exact (cos,sin)=((1−t²)/(1+t²),2t/(1+t²)). Trigonometric accuracy is immaterial: every normal is then rational. Clear denominators, recompute labels from integers, reject insufficient seed score margins, and check every same-colour pair with the earlier distance allowances.

The optional numerical pipeline is [align.py](align.py) (centre and normalise E19, iterate orthogonal alignment under label, triangle and transverse symmetries; singular directions of residuals), [reduce.py](reduce.py) (fit each nested model with at most two far-pair passes), then [inherit.py](inherit.py) (on a miss try existing settings from other samples, without changing their parameters). With NumPy and SciPy, redirect reduce.py to work/reduced.tsv and inherit.py to a new file to compare. Before donor trials, the numbers under .9485 were 29,36,37,37 respectively; a failed trial is never a nonexistence certificate.
