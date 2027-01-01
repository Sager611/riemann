# Rotation test · results for review

For centred width-one K⊂ℝ⁴, put w=clip(exp(20Σhᵢ+40 min hᵢ−69),.05,20) at the five Haar simplex directions. W is E[Bw]<E[w], B the number of closed winner cells containing a unit chord. **General W remains open.**

## Direct W, not just finite proxies

- [All bodies of revolution](REVOLUTION.md): E[(B−1)w]≤−.05 for every SO(3)-axial K. In the original band R²≥.314 the ratio is <.8459. Proof uses the two true poles, contact rings, signed integration and finite outward bounds. Not an SO(2) result.
- [Beyond axial symmetry](ROTATION_HULL.md): for R²≥.314, support oscillation ≤1/100000 per latitude gives E[(B−1)w]<−.2454. So does [diameter-line distance](DEFECT.md) ≤1/30000 to a common axis. [Explicit non-axial examples](ASYMMETRIC.md) and [direct stability](STABILITY.md). Two full contact rings alone suffice for R²≥.333331111071.
- [Cubic](CERTIFICATE.md): h=.5+T₃/16 on an axis has a positive axis-polynomial certificate even for the separate-cell 25-direction relaxation. The [asymmetric mixture](ASYMMETRIC.md#a-second-example-with-genuinely-bad-frames) passes W despite having some strictly bad rotations.
- [General continuity](CONTINUITY.md): in dimension four ties have Haar measure zero; the uniform gap between lower and upper support-net tests is O(δ log(2/δ)). The true ratio has modulus O(√η log(2/η)) in support distance η. No practical mesh constant yet.
- [Replay map](REPLAY.md): direct integral bounds, integer dual, permanent ten-site tests and the numerical panels.
- [Limits of local tests](PROOF.md): for the revolved Reuleaux triangle mixed 4:1 with the ball every frame allows at least two individually bad cells against only the five support pairs. Even simultaneous count ≥1 rules out a strict sign for **all** weights. The unmixed example defeats all weights of range ≤1100 in the individual test.

These are mathematical submissions with checker replays, not Lean results. The signed integral uses strict binary64 with directed enclosures. An early integral implementation missed three Gram diagonals; **only the corrected inputs in the linked proofs count**.

## Which bodies came closest? (Numerical)

Among [676 continuous meridians](../helpers/rotworst/RESULT.md), the revolved Reuleaux triangle and near-triangle profiles gave the largest true weighted ratios found. On [1,048,576 fresh axis pairs](../helpers/rotworst/holdout-fine.tsv) the triangle had E[w]≈3.18334, E[Bw]≈.037756, ratio **.011860 ± .000026** (one SE). Small perturbations are not clearly distinguishable. A second 131,072-pair run gave .011784 ± .000074. This is not a claim of global optimality. The least negative *signed* score among finalists, −2.70635 at R²≈.314702, came from another meridian because E[w] varies with the body.

The ratio and numerator as functionals of h are in [REVOLUTION §1](REVOLUTION.md#1-true-w-as-a-functional-of-the-meridian), with a [uniform modulus](CONTINUITY.md) beyond axial symmetry. The measured .01186 on the continuous triangle of revolution should not be confused with the much larger .78 on the finite relaxation below or the proved upper .8459.

## Local repair curve (numerical)

Take both ends of each width chord in the stated directions, with the original five vertices always included. Additional directions, cumulative:

1. 10 normalized differences pᵢ−pⱼ, i<j.
2. 10 normalized sums pᵢ+pⱼ, i<j.
3. 20 normalized vectors 2pᵢ+pⱼ, i≠j.

Test in the containing ball against those support points only. U counts cells separately; J requires the chords for all selected labels to be mutually compatible. Both are upper tests of the true count, but finding a feasible witness gives only a **lower** bound on either local count. [Raw per-case rows](ORBITS.tsv) use the two permanent examples and the [six largest earlier C upper scores](selected.txt) after deduplication.

| Extra m | Largest U found | Largest J found | Common numerical upper | Upper excess/good odds |
|---:|---:|---:|---:|---:|
| 0 | 4.820 | 3.968 | 4.820 | ∞ |
| 10 | 1.523 | 1.504 | 1.523 | 19.952 |
| **20** | **.780** | **.776** | **.784** | **.389** |
| 40 | .684 | .682 | .688 | .255 |

The first passing tested size is **m=20**. The highest upper score there is .7835106 (descriptive SE .0217) on `assault347-short.p768.719875`. The largest excess/good odds, .3887369, occur on `30326-simplex5-cap.p307.1402861`. The upper is the *separate* count including every ambiguous cell; no simultaneous achievability is attributed to it. Odds are E[(U−1)₊w]/E[1{U=0}w]; a zero empirical denominator is treated as unbounded. The weight-corrected means in the preceding three columns are E[Uw]/E[w] or E[Jw]/E[w]. Maxima need not be at the same case.

Each panel selects one of 24 independent Gaussian-QR frames with probability proportional to a preliminary weight, in each of 768 blocks. Divide final weight by 24 times selection probability. Use exact support formulas up to roundoff on the two revolutions. In the other six cases, extend a common 2,048-diameter prefix by adding paired endpoints in **all** sampled directions, not a separate set per label. This last adaptive operation need not produce a fixed body independent of the frame panel; the reported SE is only a scale diagnostic. The same enlarged support sample is used across orbit sizes. The lower joint search tries label orders, installs actual chords and rechecks every chord, label and cross-distance separately. An unsuccessful heuristic search does not certify impossibility. See [sampler](weighted.py), [witness checks](curve.py) and [geometric kernels](local.cpp).

[New attacks](../helpers/rotseek/RESULT.md) came closer to .9. A distinct fixed-prefix procedure on 8,192 fresh frames gave a numerical U bracket [.8131,.8993] (SE .0067,.0063), J lower .8128. The upper is too close to the gate to claim robustness. Sampling is not a uniform inequality.

## Certificate decision

[Form I](CERTIFICATE.md), a 58-column quadratic minorant using known nonnegative harmonic means, is ruled out exactly by a 49-row dual even for J. Form II adds cubic and quartic zero-mean contrasts; the 230-column LP still has a strongly negative optimum numerically. These tests do **not** close arbitrary support-based certificates. The direct proof above bypasses them.

[Dimensions 5 and 6](../helpers/rot56/RESULT.md): dimension-adjust the centring to (n+1)/2. At T=.9999 in dimension 6 the regular and thin profiles at r=.4278 reach ratios ≈1.5505 and 1.5399 (SE ≈.018) on a fresh panel. This cautions against direct extrapolation; no continuum refutation is claimed. In dimension 5 the largest listed fresh case was ≈.902.
