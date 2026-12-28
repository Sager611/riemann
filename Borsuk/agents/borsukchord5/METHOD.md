# Estimating six-part diameter thresholds

For each admissible support and chord list the objective T is the infimum of maximum part diameter over all six-partitions of Ω(F). For a row report an estimate of the **supremum** over the indicated parameters. Local colours on finitely many sites do **not** upper-bound T; a certified continuum upper bound comes separately from the circumball.

## Search

- Fixed r, one line per shape/chord choice. [bodies.py](bodies.py) uses the three circular gaps in dimension two. Each gap is at most α=2 arcsin(1/(2√r)), hence the gaps have form α−(3α−2π)wᵢ with nonnegative wᵢ summing to one. Include regular, extreme, isosceles and interior triangles. In higher contact dimension perturb all vertices on the support sphere up to a first pair constraint, checking the affine weights. Include the regular shape. These trials allow all shape directions but **do not exhaust** them.
- Use centred, transverse, contact-bearing and random midpoint offsets. Eliminate the chord's own axis component and for one chord rotate the remaining transverse projection onto a coordinate axis. Truncate along rays at the simultaneous norm, contact and pair constraints in [PROOF.md](PROOF.md), also taking interior offsets. The one-chord transverse singleton in the table is a norm, not a second contact-plane coordinate.
- Maximize the finite tabu threshold by 24 starts and 8 mutations of the top three (except the single uncut regular triangle at 1/3). Perturb offsets and retain or resample the support. Rescreen the best two per row at two larger nested resolutions. On the worse finalist at the largest resolution, repeat with an independent sample. Worst cases refer to this optimization only; a missed parameter choice can only increase the true supremum. Equal scores may occur for symmetry copies.
- [stress.cpp](stress.cpp) samples defining sites and isotropic rays to the boundary, with roughly one-third of directions on sphere/constraint seams (reject if another ball clips). Shrink by 1−2·10⁻⁶ and round coordinates to 10⁻⁷. Start from fixed regular cone labels, search six colours directly by tabu moves on conflicts, bisect on a .003 grid, and record the actual achieved diameter rounded up to .001. The grid trajectory is heuristic. No symmetry on labels is enforced.
- [audit.py](audit.py) checks contacts, chord compatibility, nested prefixes and every monochromatic squared distance. [lower.py](lower.py) applies the [exact graph solver](../borsukpart5/map.py) to the 1,152-point prefix of the selected finalist, using strictly longer edges and integer threshold tests, a .01 grid and at most 3,500 conflicts per target. Only UNSAT provides a lower bound. Timeout and SAT both decrease the trial threshold; neither proves impossibility. Solver conclusions concern the rounded sample; the checks of placement relative to the real bodies are floating-point.

## Calibration protocol

The circle and ordinary 2-sphere have known six-part optima. On the unit circle this is 1 by the six equal arcs and the arc-length lower bound. On the sphere in ℝ³ of radius .6 it is √.96 by the Heppes result cited [here](https://arxiv.org/abs/2612.37824). A separate 5D calibration uses the **fixed initial rule** on the full ball of squared radius .30. Its exact worst diameter is √((2+√2)·.30) by the [simplex angle bound](../rows58/LOW.md), attained as a supremum by the complementary two- and three-block rays. The optimum over arbitrary 5D colourings is not assumed known.

Report three different notions of uncertainty:

1. Finite exact solver floor versus the full-ball rule bound √((2+√2)r). This broad bracket is the only one with a mathematical basis independent of an extrapolation model (up to sampling roundoff and solver trust for the lower end).
2. A plug-in estimate for planning, not an inequality. Fit a tail constant times N^(−p) from 4,608 to 13,824 sites. Use p=1/3 centrally and p=1/4 to 1/2 as stress values, consistent with slow convergence of fixed-rule extremes and faster convergence on the lower-dimensional controls. Report how this model performs on the controls.
3. Two-sample variation on finalists, finite-solver gap, local optimization error, and incomplete search of the parameter space. These uncertainties do not admit a coverage probability from this experiment. A predicted margin near zero is not evidence that Ω fails to split.

The operational gate is at most seven parameters at fixed r and a stable estimated worst T≤.99 after calibration. Failing it means **not selected for a slab certificate**, not a negative theorem. For one chord on a triangle, even counting r as an additional parameter leaves the count within seven.

Report formula in [report.py](report.py): M and L are the largest local thresholds among each row's two finalists at N=4,608 and 13,824 (one finalist when unique); R repeats the latter winner at 13,824 with another seed. Let U=√((2+√2)r), Aₚ(y)=y+max(0,y−M)/(3ᵖ−1). The planning estimate is min(U,A₁⁄₃(L)). Let G₁,G₂ be the smaller and larger known gaps at 13,824 on the 3D sphere optimum and fixed-label 5D calibration. The stress band is

> [min(U,A₁⁄₂(L),min(L,R)+G₁), min(U,max(A₁⁄₄(max(L,R)),max(L,R)+G₂))].

Thus a row must also survive the repeat draw and the larger of the two measured nontrivial control gaps. The upper end is an operational stress value, **not** an upper confidence limit. At U the fit is censored, not evidence that the full ball partition is optimal. A substantial gap to the solver floor means a more effective search might change the decision.

## Replay

From this directory, with NumPy and python-sat installed, run single-threaded. All shapes and meshes regenerate from the seeds. Output lines of stress have fields: numeric shape ID, site count, seed, fixed-label diameter and local diameter (the last two in thousandths).

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH=..
clang++ -O3 -std=c++17 stress.cpp -o stress
for n in 1536 4608 13824; do ./stress controls.dat "$n" 815 4000 3 0; done > control.log
for f in screen mutate; do
  python3 bodies.py "$f"
  ./stress "$f.dat" 1536 815 3000 3 0 > "$f.log"
done
python3 bodies.py elite
./stress elite.dat 4608 815 6000 3 1 > mid.log
./stress elite.dat 13824 815 10000 3 1 > deep.log
python3 audit.py
./stress finalists.dat 13824 923 10000 3 1 > second.log
python3 audit.py second
while read -r key rest; do python3 lower.py "$key"; done < finalists.dat > sat.log
python3 report.py
```

Compiler, standard-library normal sampler and solver versions can affect numerical selections. Use the saved finalist rows to identify the actual worst observed parameters rather than treating an ID as an invariant across implementations.

For the extra selection in [PROOF.md](PROOF.md#one-more-constraint-for-two-chords), run the same commands in a fresh subdirectory, with `EXTRA_CHORD=1`, `PYTHONPATH=../..`, reading the scripts and binary from the parent and copying control.log. This sets the e₂ component of the first midpoint to zero **before** the common line search and checks that equality on all restricted finalists. It is an independent optimization of the restricted subfamily, not a rescaling of the unrestricted answer.

## Records

The saved [ordinary](finalists.dat) and [restricted](extra/finalists.dat) parameter rows contain ID, M, ambient dimension, r, number of sites, then consecutive coordinate five-tuples in the order contacts, positive chord ends, negative chord ends. [observations.tsv](observations.tsv) identifies the first-draw winning finalist by ID. The three resolution scores in each row are **maxima over the finalist set**, not necessarily achieved by that same ID. The SAT history uses thousandths and U/S/? for UNSAT/SAT/unknown. The displayed stress range in [VERDICT.md](VERDICT.md) also subtracts .017 from the raw lower stress value to reflect overprediction on the calibration controls. The gate uses the upper value, unchanged.

Across both runs, 641 initial or mutated parameter trials, 41 nested finalists and 21 independent repeats were examined. The same seed prefix makes the three mesh sizes nested for a fixed choice; the audit verifies the 4,608-site prefix of each 13,824-site draw. Contact weights, norms, endpoint constraints and support checks use 10⁻¹⁰ tolerance. The small shrink before rounding provides a placement buffer. The reported graph comparisons are exact for the stored integer coordinates but are not independently certified real-coordinate interval bounds.
