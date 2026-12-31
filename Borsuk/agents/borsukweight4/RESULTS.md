# Smallest tested worst-case envelope: weight C

**W survived the attacks; it is not proved.** Write hᵢ=h_K(Qvᵢ) for the five unit simplex directions at the circumcentre. My choice is

    w = clip(exp(20(Σhᵢ−2.5) + 40(min hᵢ−.45) − 1), .05, 20).

The minimum term penalizes even one poorly supported vertex. On [fresh confirmation](CONFIRM.tsv), the largest empirical ratio was **.2591 ± .0201** using sampled chords, **.4330 ± .0237** charging every possible or unresolved cell and taking the worse support-weight endpoints. Errors are one frame-sampling SE at the indicated row, not simultaneous confidence intervals or errors for all bodies. The second number is the decision metric. It is a floating-point estimate of a sufficient **upper test**, not a certified bound on W.

| Weight | Worst proxy | Worst outer test | SE of outer test |
|---|---:|---:|---:|
| Unweighted | .8259 | 1.0024 | .0125 |
| Original sum, λ=20, clip [.1,10] | .5056 | .6405 | .0150 |
| Sum 10, minimum 40, offset −1, clip [.05,20] | .2988 | .5138 | .0276 |
| Sum 20, minimum 80, offset −2, clip [.05,20] | .2451 | .4713 | .0403 |
| **C: sum 20, minimum 40, offset −1, clip [.05,20]** | .2591 | **.4330** | .0237 |

Each column maximizes over 12 adversarial landmark systems and 3 continuous controls, with 4,096 common fresh frames per case. Among nine support-only finalists C had the lowest maximum **outer** score, not the lowest point-cloud mean. A shifted-centre penalty on sampled cells scored .2657 at worst on the 12 clouds but has no corresponding support bracket. Contact alignments, bisectors, seam, spread and shifted-centre scores were also tried.

### Adversaries and uncertainty

- The raw samples were hardest at high r. Weighting moved the worst case down: the highest proxy is `assault347-short` at r≈.346693365, and the highest upper estimate is `32204-short-fill` at **r≈.342357231**. Both start with four points, five unit edges and one short edge. The latter reflects a unit triangle's last vertex through the span of the other two, then saturates rays and adds 2,048 matched diameters. At that row the proxy .1986 rises to .3738 with the cell envelope and .4330 with support uncertainty. The proxy uses T=.9999, not exact equality.
- [Early pilot](PILOT.tsv): 997 profiles × 64 frames, including one .3136 out-of-band control. Its peak upper .9123 (SE .2552) was not reliable. [Fresh stress](STRESS.tsv) on the six highest pilot scores, same point budgets and 4,096 fresh frames each, peaked at .3874 ± .0173. [Earlier validation](RESULTS.tsv) on 20 profiles and three controls yielded .2637 ± .0204 proxy and .4190 ± .0240 upper for C. That panel informed weight selection, so the table above uses a separate seed. None of these panels samples the space of bodies uniformly.
- The [continuous controls](METHOD.md) use true geometric support formulas rather than sparse support interpolation. At r=1/3, the revolved Reuleaux triangle gives .0121 ± .0007 vs .4128 unweighted. At r=.366 the two revolved Meissner bodies mixed with balls give lower/upper numerical estimates [.1610,.2036] and [.1323,.1676]; the gaps charge unresolved direction boxes. [Additional controls](EXTRA.tsv), 1,024 frames each, include the old maximum-support blocker with its whole anti-cap constraint, its two in-band variants, the cyclic strict blockers, and six interpolated polar stars. Largest C upper .2950 ± .0366.
- **The E₁≥1.0592 example is not a body.** It is a relaxation allowing incompatible chords. The squared cross distance 4/3 in [METHOD.md](METHOD.md) proves it. The 4,096-chord family gave 1.4668 unweighted at 512 frames but was never included as a body. Compatible prunings were tested separately. The five-tip construction was explicitly checked at its planted bad frame; random frames alone missed it.
- On confirmation the effective sample sizes for C were 404–1,085 per case. At ρ=.85 the smallest log evidence statistic for the [signed test](METHOD.md) was 16.23, exceeding log(15/.05)=5.70. This check is for the fixed numerical statistics and iid-frame model, not the correctness of the geometry or a universal inequality. Counts can be correlated between cases. The cutoff test for three chosen clouds at 96 versus 121 cuts was stable on the sensitivity subsample; see [replay](REPLAY.md).

### What would prove it?

[PROOF.md](PROOF.md) gives the exact one-cell formula and a finite support–diameter criterion. Record the contacts and one support chord in each of a **common** net of directions. Let U count cells whose intersection with the resulting outer body has diameter ≥1. Use w₊,w₋ from the support intervals. It suffices to show uniformly

    E[(U−1)₊ w₊] < E[1{U=0} w₋].

The one-cell outer test is sharp conditional on these landmarks. In fact W for this fixed weight is equivalent to a uniform strict sign on some sufficiently fine finite net and frame partition. This reduction neither adds chord probabilities nor assumes independence of different fan labels.

**Main obstacle: net size.** In [the ablation](NET.tsv) we removed all landmarks except the contacts and the two ends of each listed diameter. Worst empirical outer scores over the 12 cases at 512 frames:

| Common diameter directions | 32 | 64 | 128 | 256 | 512 | 1024 | 2048 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Worst upper ratio | 1.528 | .988 | .851 | .755 | .652 | .589 | .562 |

This suggests testing 128–256 directions but **does not justify** fixing that resolution for a proof. Missing: certify the sign over every compatible configuration, including ties. The upper test is obtained without knowing which completion realizes a given witness. The sign over all configurations is the unresolved implication, not a consequence of the finite panels.