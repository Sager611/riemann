# Moving octahedral cells · six labels

**Decision.** The extreme triangle is the first bottleneck. At .295 the finite estimate .9894 leaves under .001 below the gate. Calibrated against the omitted tight pairs, that is not a robust prediction of .99. At .30 the five-point obstruction is already >.9954. There can be no all-shape interval reaching .29553 or higher with T≤.99 in this family. The narrow leftover requires a continuum construction, not extrapolation.

## Regular and extreme triangle comparison

T is diameter in original units, r squared circumradius. “Stress” is a planning sensitivity band rounded outward at .0001, **not** a rigorous upper or a confidence interval. The paired † rows use additional analytically identified primal constraints as calibration. Numbers in the two finite columns are verified *sample* successes, not generic continuum covers.

| r | shape | axis grid | seam + random | hardened finite optimum | stress |
|---|---|---:|---:|---:|---:|
| .295 | regular † | .97862 | .98129 | .984304–.984314 | .9843–.9916 |
| .295 | extreme † | .97061 | .98237 | .989317–.989400 | .9893–.9967 |
| .30 | regular † | .98700 | .98952 | .989674–.989684 | .9896–.9970 |
| .30 | extreme † | .97650 | .98823 | .995438–.995449 | .9954–1.0027 |
| .31 | regular | 1.00752 | 1.00752 | 1.007510–1.007520 | 1.0075–1.0148 |
| .31 | extreme | .99284 | 1.00707 | 1.007041–1.007070 | 1.0070–1.0144 |
| .32 | regular | 1.02723 | 1.02723 | 1.027225–1.027235 | 1.0272–1.0345 |
| .32 | extreme | 1.01825 | 1.02658 | 1.026489–1.026583 | 1.0264–1.0339 |
| 1/3 | both | 1.05244 | 1.05244 | 1.052428–1.052438 | 1.0524–1.0597 |

At 1/3 both triangles are equilateral; imposing just a single reflection there would be the wrong group. In the extreme case the contacts have angles 0, ±arccos(−M). Seven additional isosceles geometries at .295 produced no stronger finite exclusion in a pilot. This is not a proof of where the supremum over all shapes lies.

## What was optimized

Use the [signed orbit reduction](PROOF.md). At each sampled ray allow any subset of the six labels with the stipulated symmetries; no circular-cap model is imposed. Retain the last admissible point of each ray inside the five-ball clipped by the contacts. Negative clauses forbid a specific conflict, positive clauses require a legal colour. Solve by separation: at each current assignment add the farthest currently violating partners, stopping on contradiction or after verifying every labelled pair. A label in group i must also fit its own contact. A SAT model is always restricted to the listed variables; unmentioned variables are not directions. The limiting points at the contact use the own pair alone. Only solved instances bound the finite optimum.

[calibrate.py](calibrate.py) uses 260–390 coarse sites, 995–1361 axis-grid sites (with critical pole cases), then 3301–4946 sites including seams, zero coordinate loci, axial degeneracies and random stress. The hardened test changes the seed and includes [optimized probes](PROOF.md) for the missed constraints, reaching 3305–4950 sites. It checks transformed sample pairs directly after the solver. Floating-point comparisons use a tiny tolerance; near-tight point bounds are not interval claims. The optimization aims at the least T among these arbitrary signed patch assignments. Near pᵢ extend the own pair on a small neighbourhood when strict slack permits it; no finite data can prove that extension over the rest of the domain.

**Calibration.** At .295 extreme, omitting the adversarial witnesses gives a successful seam sample at .982368, yet the certified five-site bound exceeds .989327. At .30 extreme the analogous figures are .988235 versus >.995448. Omitting them therefore hid at least .00695 and .00721. Use .00722 as a one-sided repeat of this worst observed underestimate after hardening. In contrast the regular analytical controls at .31, .32, 1/3 are recovered to within .00002 by the final sample bracket. The reported stress upper adds .00722 and rounds outwards; it does not bound the error from cases not yet discovered. The threshold .99 is conclusively excluded **only** by an actual obstruction. The larger figures above one retain mandatory opposite-cap exclusion, which is an extra restriction there.

**Replay.** In this directory with NumPy, SciPy and python-sat available and BLAS single-threaded, run `python3 calibrate.py 0,1,2,3,4 0123`. Output fields: r, regular flag, resolution, orbit count, finite lower and achieved upper, then the trial thresholds with U/S/? for UNSAT/success/unknown. The archived table rounds the earlier two sample columns to the nearest last digit. Verify the independent five-site continuum lower test with `python3 witness.py`.
