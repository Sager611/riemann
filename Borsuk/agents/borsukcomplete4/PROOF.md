# Endpoint completions with three contacts

**Result.** [Transfer and explicit margin passed review](review/R1_2026-12-29.md). The new [adaptive rule](RULES.md#2-finite-inequality-system-for-c-at-9485) reaches .93986460 on the worst of 30 finite samples. The unrestricted search reached .91556762 on its worst sample. No claim that every completion achieves .9485 follows from the samples.

1. [Transfer](TRANSFER.md) centres the new contact triangle by interpolating shifts at the three extreme gap patterns. Its exact loss 2−√(4−1/r) gives the .322 threshold .94852586… rather than .94132412….
2. [Explicit band](EXPLICIT.md) extracts T₀=√(1−h_*/3) with h_*>0 defined by a finite algebraic recursion. It uses the closed OSI result of the [half-circle proof](../borsukhalf4/CLOSED.md), not any numerical optimiser. It gives [1/3−h_*/100,1/3]. This is a specification by integer and real-algebraic operations, not a practical decimal estimate.

## Finite completion samples

Use √3 as diameter and the three contacts p=(1,0), (−1/2,±√3/2) in the first two coordinates, with zero transverse component. Every archived prefix below has these contacts, norm ≤1 and diameter √3. Thus there exists an **actual completion containing all its points**, by adjoining the concentric ball of radius √3−1 before maximal extension. Its circumcentre and circumradius are forced by the contacts. This avoids applying an upper or lower result on a body too large to occur. We are sampling a completion, not certifying a continuous cover of it.

[core.py](core.py) specifies the compatible seeds:
- Random: contacts only. Balanced adds ±(√3/2)e₃.
- Nine: add all (−p/2,(√3/2)q) for p,q among the three planar directions. Same p or q gives squared distance ≤9/4 between added points; changing both gives 3. Squared distances to contacts are ≤3.
- Lens: embed the [13-point and earlier 19-point constructions](../borsuklens4/PROOF.md) by using e=e₂, f=e₁ and subtracting f/2. Keep the apex and add (1,0,0,0) to make an exact contact triangle. For u=10⁻⁶, a=√3/2 the new rings have first coordinate t−1/2, t=√(3au), axial coordinate ±(a−u) and transverse radius b=√(au−u²). Squared norms are 1+2au−t and squared distances to the new apex are 3+2au−3t, both admissible. Opposite endpoints give squared distance 3, opposite rings at most 4(a−u)²+4b²=3−4au, and the old apex is on the segment from the origin to the new one. There are 14 or 20 seed points after augmentation.
- Revolution: sample the radial graph of the rotated Reuleaux triangle, before inward rounding; this body really does have constant width √3 by the meridian support argument of [the lens analysis](../borsuklens4/PROOF.md). The worst of the three disk constraints on a ray of first component h has dot product min(h,−h/2−√3√(1−h²)/2).
- Star: rotate and rescale the [46-point lower certificate](../cex4/out/tstar_r333_cert.json) retaining its exact quadratic coordinates. The trial combining the nine sites with this core added none.

**Construction (numerical).** [grow.cpp](grow.cpp) samples unit rays, with extra rays in the contact and transverse planes. Except in the prescribed revolution it takes the largest feasible radius up to 1, using the positive quadratic root against each earlier point. Each ray is saturated when added and remains so: later points cannot invalidate it or increase its permissible radius. Saturation is relative to the sampled rays. Even a very dense sample is not the whole body. The archived samples shrink the non-core points by a factor 1−48·10⁻⁸ and round to the lattice before exact checks. Nested prefixes use the same eventual completion.

**Search (numerical).** [map.py](map.py) runs [level.cpp](level.cpp) on four nested prefixes. From an initial angular assignment, or nearest earlier labels, it repairs conflicts only on the active set plus low-slack neighbours. The next trial reuses the best feasible labels; the last failed threshold is *not* a lower bound. We report the largest actual same-label distance divided by √3, rounded up with proof allowances. These are attained bounds, not asserted optima.

## Sampling gap and decision

Stopped at 30 different [seeds](seeds.txt) below .925. Sampling was adversarial, not an IID survey: after the first nine trials the upper estimate was highest on Star46. We therefore tried eleven more independent fills of that exact core and ten controls, retaining all trials. In [verified.tsv](verified.tsv), columns 3–6 are the attained upper ratios times 10⁸.

|Points|Mean upper|Maximum upper|
|---:|---:|---:|
|1,536|.877843|.90337740|
|4,096|.883001|.90298396|
|8,192|.887284|.90427382|
|16,384|.891786|.91556762|

The last doubling increased the reported upper by .004502 on average and at most .01129380 (star-61887). Achieved scores need not be monotone because the search is incomplete. On star-61887 the empirical interval [.90279296,.91556762] concerns that sample only. No discretisation error for the continuous body follows from these increments. Prefer the finite six-parameter exclusion system of [RULES.md](RULES.md) to another free search. It has a sub-.94 rule on the identical samples; its simpler phase-only restriction fails.

## Certificate replay

Run in this directory:

    mkdir -p work
    c++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror audit.cpp -o work/audit
    c++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror replayfit.cpp -o work/replayfit
    python3 -O certify.py >work/results
    cmp work/results verified.tsv
    python3 -O arccheck.py >work/arcs.out
    cmp work/arcs.out ratios.tsv

Each compressed file in [data](data/) contains four decimal integers per line, scale S=10⁸, and each label file is a string in 0…4. The first k grid points represent their exact seeds, not replacements. Each exact seed differs from the listed grid point by ≤1 per coordinate, hence ≤2 in norm. [certify.py](certify.py) checks this with rational squaring in ℚ(√3); for the two small rings it encloses the nested radicals by rational intervals with integer square roots. The rings' internal compatibility follows from the formulas above.

[audit.cpp](audit.cpp) rechecks every pair. Non-core points are exact integers, with norm squared ≤S². When one or both points are core, replacing a grid distance by an exact one increases its square by at most 8d+16 for grid distance d; the checked bound d≤2S makes 20S sufficient. For compatibility of a mixed pair the margin is added before comparison with 3S². For two seed points use their direct proof; the grid error bound still applies for equal-label tests. Raw coordinate differences are ≤2S so all squared sums and allowances fit signed 64-bit. Each reported numerator is 1+floor(√(w/3)) for the checked upper squared distance w; divide by S.

[lower.tsv](lower.tsv) gives six distinct non-core indices among the first 1,536 and the floor of their minimum separation ratio times S. Their five-colour lower obstruction is pigeonhole. These are exact lower bounds even on the eventual completion. For the star core, [certify.py](certify.py) separately builds edges of squared distance at least 3·809852312469181/993640971203096 and checks that no five-colouring exists by exhaustive branching, skipping only permutable unused colours. This gives the stronger bound ≥.90279296. No labels, thresholds or graph from the search are trusted for this check.

## Search reproduction (not needed for replay)

The replay above uses only the archived witnesses and Python's standard library. To regenerate the numerical experiments in a separate clean copy, install NumPy, provide the sibling Star46 and band files linked above and in [RULES.md](RULES.md), and run these commands from this directory. The regenerated solutions may depend on platform arithmetic. The arc proposals are selected separately; `normals.py` makes the final integer proposals using the two stored parameter tables, including the per-contact star-540 gates. Do not mix newly trained labels with old polytope fits.

    bash batch.sh
    for f in rules arcs phase support; do c++ -O3 -std=c++17 -ffp-contract=off "$f.cpp" -o "work/$f"; done
    while read -r s; do
      work/rules "$s"
      work/arcs "$s"
      work/phase "$s" 2 >"work/$s.choices"
      work/support "work/$s.grid" "data/$s-16384.col" "work/$s.fit"
    done <seeds.txt
    python3 choose.py
    python3 normals.py
    python3 rule.py

For the common-template grid in [common.py](common.py), run `work/phase NAME 9485 >work/NAME.9485` for each seed and then `python3 common.py 9485`. Mode 0 searches a common radial gate and mode 1 three gates on one sample. The archived exact replays do not depend on these numerical searches.

