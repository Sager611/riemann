# Orthogonal chord test in four dimensions

**Decision: no full-slab attempt from this map.** No family with at most seven parameters reached the 0.010 planning margin simultaneously for four and five supports at any tested radius. See [mixed-data verdict](#mixed-data-verdict). The centred two-chord body at 0.355 and the three-chord body at 0.366 each contain a graph that needs more than five colours at threshold 1; see [the proof](PROOF.md). This rules out a blanket covering argument for these relaxed bodies, not adaptive frame selection.

Distances are in **diameter-one units**; multiply coordinates by √3 to convert to the other convention. r is the squared minimum radius. The test asks whether the **whole relaxed intersection** fits five pieces, not whether the original set X can be partitioned. A large value is a reason to require more data, not a counterexample for X.

## Protocol

For k chords orient them along the first k coordinate axes. Their sites are mᵢ±eᵢ/2 with mᵢᵢ = 0. Require ‖mᵢ‖² ≤ r−1/4 and for i≠j

    ‖mᵢ−mⱼ‖² + |mᵢⱼ| + |mⱼᵢ| ≤ 1/2.

These are precisely the ball and pairwise compatibility inequalities for the sites. No additional necessary condition from the existence of omitted contacts is inferred. Every relaxation includes the ball bound ‖x‖² ≤ r. For each of n scrambled Sobol directions u (Hopf parametrization), intersect the ray with all constraints. Each unit-ball site p contributes the upper radius

    u·p + sqrt(1−‖p‖²+(u·p)²).

Take the minimum, scale by 1−2·10⁻⁶ and round coordinates to multiples of 10⁻⁷. The 1,200-point graph is nested in the larger ones.

**Search.** [frames.py](frames.py) uses 5 candidates for every (k,r): zero, simultaneous maximal offset in the fourth direction, random compatible, and two optimized frames. One optimization maximizes mean fourth power of the sum of opposite radial lengths on 768 directions by constrained SQP from three starts; it is only a surrogate. The other optimizes the local graph colouring result itself at n = 1,200 with three starts per candidate, generating six initial and twelve progressively smaller trial perturbations and projecting radially onto the compatible region. The width surrogate breaks discrete ties. Neither method certifies global optimality over midpoints.

[paint.cpp](paint.cpp) is a multilevel tabu search, following [the three-contact sampler](../borsukband4/PROOF.md). At each resolution use only the distance graph, starting from random colours at n=1,200 and transferring from nearest neighbours thereafter. The thresholds are searched numerically by bisection. A high returned value can reflect a local minimum; it is not evidence that an untested threshold is impossible. The map uses two longer searches per candidate at n=5,000 (seeds 141 and 211, also used with shorter iterations at the optimization level) and reports the better result.

## Calibration

The specified full ball at r = 0.300 has reference T = 1. Its measured local threshold was 0.955, 0.976, 0.986, 0.990 at 1,200, 5,000, 16,000 and 40,000; all three pilot seeds returned 0.976 at 5,000. Applying the same additive correction to the centred three-chord sample at 1/3 gives 1.032 at n=5,000 and 1.030 at 40,000 (observed 1.008 and 1.020). We use +0.024 at 5,000 as a **point estimate**, not a bound. Not all bodies have the same size or geometry of their farthest sets; the same correction can be inappropriate. In particular a ball calibration may overcorrect a lens. Treat differences below roughly 0.01 as unresolved.

## Exact lower tests on pure chord bodies

Use **T in thousandths** in the tables. A pair a/b means that at T = a the finite graph is **not** five-colourable, while b is the local search success at n = 5,000. The lower tests use n = 1,200 with edges when distance > T. The centred cases were checked independently in the compressed and direct encodings from [the earlier lens audit](../borsukcell5/MAP.md). Failure at one threshold is conclusive as a lower limit; the chosen limits are not claimed optimal. Noncentral rows use the compressed solver only and an inward rational adjustment of the sites as below. The final column adds 24 to the largest local value across that row. The largest **found** values, not certified suprema, determine the planning verdicts.

For reproducibility, [records.json](records.json) stores all sampled frame coordinates and outcomes. A key cK-I contains the five candidates for K chords and radius index I = 0,…,5 (in table order). Within a candidate, the first array lists m coordinates in row order, skipping each diagonal entry. The next array is the numerical local report at 1,200 and 5,000. bK-I records centred SAT trials (S, U, ? = SAT, UNSAT, unresolved); aK-I gives extra lower tests. All zero offsets reuse the centre test. To avoid floating-point assumptions, [extras.py](extras.py) checks the finite sample in the frame with each midpoint multiplied by 1−10⁻⁶ and rounded to the 10⁻⁷ grid. The lower bound is for that compatible rational frame, **not necessarily the exact unrounded optimizer**. This adjustment is immaterial for the worst-case lower bound but matters to the interpretation of a single candidate.

**Worst found:** zero offset ties or beats every alternative on 12 of 18 rows. On the other six, graph optimization improves the maximum by exactly one 0.004 step with every midpoint norm <0.032 (k = 1 at 1/3; k = 2 at .322, 1/3, .355 and .366; k = 3 at .322). These changes are below the calibration uncertainty; use the centred configurations for stress tests. Exact numerical optimizer coordinates are in the corresponding tabu entries of the records. No monotonicity in the offsets is assumed. The common outer offset, which shifts every chord along the same fourth axis, is not a good proxy for the worst case.


| r | k | centre | outer | random | volume | tabu | adjusted maximum |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.310000 | 1 | 925/988 | 915/972 | 910/984 | 925/988 | 925/988 | 1012 |
| 0.310000 | 2 | 925/980 | 915/956 | 910/968 | 925/980 | 910/980 | 1004 |
| 0.310000 | 3 | 930/980 | 895/940 | 915/956 | 930/980 | 930/980 | 1004 |
| 0.322000 | 1 | 945/1000 | 930/988 | 940/996 | 945/1000 | 940/996 | 1024 |
| 0.322000 | 2 | 950/996 | 920/968 | 925/984 | 950/996 | 925/1000 | 1024 |
| 0.322000 | 3 | 935/992 | 890/940 | 930/972 | 935/992 | 925/996 | 1020 |
| 0.333333 | 1 | 965/1016 | 940/1000 | 945/1004 | 965/1016 | 950/1020 | 1044 |
| 0.333333 | 2 | 955/1008 | 920/968 | 935/992 | 955/1008 | 950/1012 | 1036 |
| 0.333333 | 3 | 955/1008 | 900/948 | 920/968 | 955/1008 | 955/1008 | 1032 |
| 0.345000 | 1 | 980/1032 | 965/1008 | 960/1032 | 980/1032 | 980/1032 | 1056 |
| 0.345000 | 2 | 975/1024 | 920/964 | 950/1004 | 975/1024 | 975/1024 | 1048 |
| 0.345000 | 3 | 970/1024 | 900/940 | 940/996 | 970/1024 | 950/1024 | 1048 |
| 0.355000 | 1 | 985/1044 | 960/1000 | 960/1032 | 985/1044 | 985/1044 | 1068 |
| 0.355000 | 2 | 985/1036 | 925/968 | 955/1004 | 985/1036 | 965/1040 | 1064 |
| 0.355000 | 3 | 980/1032 | 900/948 | 960/1012 | 980/1032 | 955/1028 | 1056 |
| 0.366000 | 1 | 1000/1056 | 955/992 | 980/1020 | 1000/1056 | 980/1052 | 1080 |
| 0.366000 | 2 | 990/1044 | 925/968 | 980/1016 | 990/1044 | 985/1048 | 1072 |
| 0.366000 | 3 | 985/1040 | 900/948 | 915/972 | 985/1040 | 985/1040 | 1064 |

## Mixed-data verdict

The rows below use [the parameter counts and existence proofs](PROOF.md). C1, C2, C3 refer to chord-only data. For these, the displayed count is the **reduced** one, but the estimate is from the **unrestricted** midpoint search. The reduced families retain the centred worst candidates. The prefixes 4 and 5 indicate the cardinality of a minimal support. A model that needs all five contacts uses nine parameters and is included for comparison only.

- H1BB: heaviest contact plus two orthogonal balanced chords perpendicular to it, with e₁ perpendicular to m₂.
- H2B: two heaviest contacts plus one balanced chord perpendicular to both.
- H3B: three heaviest contacts plus one balanced chord perpendicular to their differences.
- H3P: same three plus longest transverse projection pair and projection cylinder.
- H4: heaviest four. The four-contact row uses all four.
- all: all five.

**Readout.** Worst calibrated T found, in thousandths. At most **990** is the screening threshold for a margin of 0.010. A number above 990 means no recommendation to start a full certificate on this evidence; a value above 1000 is **not** an impossibility verdict except where a separate exact obstruction is stated.

| Data | Parameters | .310 | .322 | 1/3 | .345 | .355 | .366 |
|---|---:|---:|---:|---:|---:|---:|---:|
| C1 | 1 | 1012 | 1024 | 1044 | 1056 | 1068 | 1080 |
| C2 | 3 | 1004 | 1024 | 1036 | 1048 | 1064 | 1072 |
| C3 | 6 | 1004 | 1020 | 1032 | 1048 | 1056 | 1064 |
| 4·H1BB | 5 | 1000 | 1016 | 1028 | 1048 | 1052 | 1044 |
| 4·H2B | 4 | 1008 | 1008 | 1024 | 1028 | 1028 | 1028 |
| 4·H3B | 7 | 996 | 1004 | 1012 | 1012 | 1008 | 1012 |
| 4·H3P | 7 | 996 | 1000 | 1008 | 1004 | 992 | 988 |
| 4·H4 | 5 | 996 | 1004 | 1008 | 1012 | 1004 | 992 |
| 5·H1BB | 5 | 1000 | 1016 | 1028 | 1048 | 1052 | 1044 |
| 5·H2B | 4 | 996 | 1020 | 1024 | 1028 | 1028 | 1028 |
| 5·H3B | 7 | 1004 | 1008 | 1022 | 1004 | 1012 | 996 |
| 5·H3P | 7 | 992 | 1000 | 1008 | 1008 | 1000 | 1004 |
| 5·H4 | 6 | 992 | 1000 | 1008 | 1008 | 1000 | 1004 |
| 5·all | 9 | 988 | 1000 | 1008 | 996 | 992 | 986 |

### How the combined search works

[hybrid.py](hybrid.py) starts from actual balancing supports, not independent unconstrained contacts. It includes the regular shape, one or two short disjoint edges with remaining edges equal, a nearly light vertex over a regular face when possible, and additional interior or boundary shapes. For these last shapes it solves

    (1−2r) 1ᵀ(I+tD)⁻¹1 = 1

for nonnegative symmetric random deficit directions D with zero diagonal, then uses ordinary Gram (I+tD−(1−2r)11ᵀ)/2. Here 1 denotes the all-ones vector. Only positive balances with mutually compatible contacts are used. The four- and five-contact searches use up to 15 shapes per row, fewer when the generator or the chord proposals find no compatible case. This is a sample over contact shapes, not a shape classification.

For H1BB/H2B/H3B vary chord directions and midpoint lengths and directions; for H3P vary the phase, projection length and transverse displacement. Retain all hidden contacts for the **compatibility** tests and omit them only for the resulting **body**. In the projection test, impose the cylinder on every hidden contact and on the entire sampled body. The endpoint compatibility and cylinder tests are necessary, not asserted sufficient to extend the data to a constant-width completion with that maximum. Maximize a surrogate (mean fourth power of distance to the sample centroid), shortlist high values and the regular and short-edge shapes, then rank by actual graph search. Check at least the two most difficult short-listed samples per row at 5,000 points with two starts.

[refine.py](refine.py) tests a particularly important overlap. On regular tetrahedra and on the five-contact one-short-edge shape, the fourth point P is perpendicular to the heavy triple's differences. It is an allowed projection maximizer with B=√r. Its opposite is in the ball of radius 1−√r; its cut is redundant. So is the projection cylinder. This **reproduces H4 exactly inside H3P** on these inputs. Use the higher estimate, not just the seemingly worst phase from a volume proxy. At rows passing the 5,000-point screen retest the selected worst shape at 16,000 and retain the larger adjusted estimate (add 14 at 16,000).

The records hN-I list the retained cases per family as [local T at 5,000, shape, local T at 1,200, geometry]. Geometry gives all support sites, sites defining the test body, projection basis and projection upper bound (0 if unused). The dN-I records give overlap and optional 16,000-point retests. [report.py](report.py) verifies the orientation-independent compatibility, balance, cylinder and summary arithmetic. Every combined-data score is numerical, not a certificate.

### Decision by radius

Only three cells of the mixed table meet 990. The full five-contact control at .310 and .366 is nine-dimensional. At .366 the four-support H3P estimate 988 clears the cutoff by just 2 thousandths, less than calibration uncertainty; the corresponding five-support estimate is 1004. These three flags are at radii already treated by the [low-radius work](../borsukfour4/PROOF.md) or [upper-band work](../borsukfive4/PROOF.md), not a new interior interval. The mixed rows between .322 and .355 have **no** flag.

The most useful next comparison is H3P versus H3B, not adding further orthogonal centred chords. For example, on four supports at .355 the extra projection information lowers the estimate from 1008 to 992. On five supports the projection family still contains the short-edge H4 obstruction candidate. Moving beyond this test would need adaptive contact choice or information not captured by these fixed intersections.

**Recheck.** Use Python with assertions and NumPy, SciPy and python-sat. From the repository root:

```sh
cd Borsuk/agents/borsukframe4
uv run --no-project --with numpy --with scipy --with python-sat python report.py --verify
uv run --no-project --with numpy --with scipy --with python-sat python replay.py
```

The latter checks all base-sample lower limits, with Kissat on PATH (or set KISSAT to its executable). Calibration and optimization can be run separately in a copy:

```sh
clang++ -O3 -std=c++20 paint.cpp -o paint
run() { uv run --no-project --with numpy --with scipy --with python-sat python "$@"; }
run paint.py 40000
run frames.py
run bound.py run
run extras.py
run hybrid.py 0 1 2 3 4 5
run refine.py
run report.py --pack
```

A fresh search may differ by environment, solver or tie. The geometric negative certificate in [PROOF.md](PROOF.md) uses archived integer coordinates and no random-number assumptions.

**Additional seam tests.** At .366 we sampled the sphere by clamping the first k coordinates at ±0.383999 and restoring the radius in the other coordinates, repeating as necessary. With k = 2 or 3 the resulting 1,200-point graph excluded threshold 1. At .355 the analogous cap is ±0.394999 and we used 1,400 points. Two chords excluded threshold 1; the three-chord test was inconclusive. The [exact obstruction and proof checker](PROOF.md) supersede the numerical screen for these exclusions.
