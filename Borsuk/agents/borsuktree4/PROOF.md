# Open3: the interval [0.32, 0.322]

**Statement for review.** Let X ⊂ ℝ⁴ be compact of diameter one. Suppose its smallest enclosing ball has squared radius r ∈ [0.32, 0.322] and three contacts whose convex hull contains its centre. Then X is covered by five compact sets of diameter at most **0.999984**. The rule only uses the contacts. Removing overlaps gives a partition. This is a computer-assisted claim, not a formal proof.

## Reduction

Use [the contact fan lemmas](../borsukband4/PROOF.md), §§1–7, with the **new** boxes and profiles in [fans.txt](fans.txt). Here are the details needed to check the change of range.

Centre and scale by √3. Write ρ = 3r ∈ [.96,.966], so the diameter is √3. The contacts p₀,p₁,p₂ have norm √ρ. There is no antipodal pair since 4ρ > 3. Thus they span a plane W and surround 0. Their three successive angles sum to 360° and each is at most θ = arccos(1 − 3/(2ρ)), since the squared chord is at most 3. Take p₀ opposite a longest side. In order around W the directions are 0,t₁,360°−t₂, with t₁ ≥ t₂. Then

> σ = t₁+t₂ ∈ [360°−θ,240°],   δ = t₁−t₂ ∈ [0,720°−3σ].

Indeed 360°−σ is largest. Here θ < 124.23°: cos θ ≥ −9/16, while cos 55.77° > 9/16 by the degree-ten lower Taylor sum at 55.77·(355/113)/180 (π < 355/113). Thus all contact angles exceed 111°. The gaps α between consecutive contact and negative contact rays are 180° minus contact angles; in particular 45° < α < 90°. These inequalities and 0 < 3/(2ρ)−1 < 1 are the range conditions in the patch argument. The angular boxes also keep 45° < α < 90° even at corners outside the contact region.

We cover the entire body Ω cut out by |x|² ≤ ρ and |x−pᵢ|² ≤ 3. For nonzero x = (u,b) ∈ W ⊕ W⊥ write n = (u,|b|)/|x| in the upper hemisphere. Use bearing β of b (all bearings if b = 0). Between consecutive rays −p̂ᵢ and p̂ⱼ, coordinates are
n = −p̂ᵢ cos η + sin η (e cos ζ + z sin ζ),
where e is the unit vector of W orthogonal to pᵢ toward pⱼ, z the pole, 0 ≤ ζ ≤ 90°. At the far side η = 90°−arctan(cos ζ cot α). This is at least α, itself at least η₀ = arccos(3/(2ρ)−1). Split at η₀:

- Cap 0 ≤ η ≤ η₀: use the positive solution R of R²+2√ρ R cos η+ρ = 3 as radial bound.
- Sphere from η₀ to the far side: R = √ρ.

Use 36 linear cap steps, 42 sphere steps graded by (exp(2s)−1)/(exp(2)−1), 0 ≤ s ≤ 1, and 72 equal ζ steps: 6·78·72 = 33,696 closed cells, including seams. Boxes b033 and b035 double both η counts (67,392 cells), keeping the same arcs on both halves to reduce interpolation error. The same formulas are enclosed even at out-of-region parameters where a step would reverse.

Each cell has f,g ∈ {−1,0,…,90}, positive parts summing to at most 90. Use two colours on the bearing arcs of half-width f about 0° and 180°, and two on the arcs of half-width g about ±90° (−1 means absent). For a = max(f,0), d = 90−max(g,0), if a < d use a fifth colour wherever the distance from β to {0°,180°} lies in [a,d]. These closed arcs cover the circle even when a = d. Use the union over cells, putting 0 into all five sets. Restricted to Ω the sets are compact by continuous parametrisation on closed bounded radial and angular ranges. Intersect each with X.

For cells sharing a colour the bearing separation is at most Φ = f+f′, g+g′, or 180°−max(0,a−d′,a′−d), respectively. The last bound folds both bearings into [0°,90°]; their separation cannot exceed 180° minus the difference of the folded bearings in absolute value. With Y = Rn, Y′ = R′n′, put

> D = |Y|² + |Y′|² − 2(Y₁Y′₁ + Y₂Y′₂ + Y₃Y′₃ cos Φ).

Squared distance increases with bearing separation and is separately convex in each radius. Its upper bound is max(ρ,D), using the four corners of the radial rectangle. Thus it suffices to bound D for all same-colour cell pairs, including each cell with itself.

## Checks

**Coverage.** Every box has ρ centre .963 and half-width .003. The exact [contact grid check](../borsukband4/cover_check.py) finds 247 cells covered, 201 outside the contact region and no gap. Independently, [cover.py](cover.py) checks the syntax and the larger triangle σ ≥ 235.77°, 0 ≤ δ ≤ 720°−3σ. On each of 13 closed σ slabs [l,h], it merges δ intervals from boxes spanning that slab and covers [0,720°−3l]. Closed boxes include all equality cases.

**Diameter.** The two checks use independent bounds from [§§6–7](../borsukband4/PROOF.md), with the same floating-point assumptions as in the [prior review](../borsukband4/review/R2_2026-12-27.md). [cert.c](../borsukband4/cert.c) uses interval derivatives through order two with shared contact parameters and contact subdivision. [verify2.rs](../borsukband4/verify2.rs) uses multilinear interpolation, bounding √D as a seminorm by its largest corner value plus separate second-derivative errors for the two positions. It uses series for elementary functions other than square root. Both take the **squared** limit 2.9999. The profiles were obtained by adjusting arcs on cells involved in failed pair bounds, starting from the previous band. Neither check relies on the search.

**Certified under those rounding assumptions.** [Both checks](CHECKS.txt) pass 17 boxes and 10,517,515,706 cell-pair/colour-family tests each. The largest reported upper bounds are 2.999650 and 2.999893 (rounded; the checks use unrounded values). Hence D ≤ 2.9999, giving √(2.9999/3) < 0.999984 in original units, without a finite-set transfer.

**Scaling corollary.** For any r ≥ .322, scale the centred unit-diameter configuration, contacts included, by √(.322/r). The scaled set belongs to the contact body at .322, since every distance to a contact decreases. Thus its original diameter bound after partition is √((2.9999/3)r/.322), strictly less than one for r < 9660/29999. This uses a cover of Ω, not just of sets of diameter exactly one. It gives no uniform slack at that rational endpoint.

**Controls.** Deleting b019 opens a coverage gap. On b019, prescribing only the fifth colour in one cell of cap 0 or the f pair in one cell of cap 1 produces a well-formed file rejected by both diameter checks ([mutate.py](mutate.py)).

## Replay

From this directory, with Python 3.12+:

    d=../borsukband4
    python3 "$d/cover_check.py" fans.txt .32 .322
    python3 cover.py
    clang -O3 -std=c11 -ffp-contract=off -o cert "$d/cert.c" -lm
    rustc -O -o verify2 "$d/verify2.rs"
    ./cert fans.txt 2.9999
    ./verify2 fans.txt 2.9999
    python3 mutate.py

## Upper gap: a smaller search space (not a closure)

The following separate first step works up to ρ = 1. It does not depend on the certificate. If a counterexample exists, **for every plane** V through 0 it has a diameter x,y such that, writing x = (u,b), y = (v,c) in V ⊕ V⊥,

> u·v ≥ cos(72°)|u||v|,   b·c ≤ −1/2 − cos(72°)|u||v|,   max(|b|²,|c|²) ≥ (√5−1)/2.

Indeed, use the five closed sectors of 72° in V, assigning zero projection to all. If none contains a diameter we are done by compactness. The first two inequalities follow by the sector angle and the norm bounds. For the third put B = max(|b|,|c|), k = cos(72°). With transverse norms p,q fixed, squared distance is at most

> U² + V₀² − 2k U V₀ + (p+q)²,   U = |u| ≤ √(1−p²),   V₀ = |v| ≤ √(1−q²).

At the corners of this rectangle (separate convexity) the bound is at most max(1+3B², 2−2k+2(1+k)B²): one zero gives the first term, both upper endpoints the second. The latter dominates by (1−2k)(1−B²) ≥ 0 and reaches 3 exactly at B² = (√5−1)/2, since k = (√5−1)/4.

For a **0.99** target, the same computation forces max(|b|,|c|) > .77 and b·c ≤ −.47015 whenever |x−y|² ≥ 3·.99² in one sector. Thus a second partition using cuts about that pair need never deal with two tiny transverse components. This changes the first partition; it does not assert that the original reserve conflicts obey these bounds or that the remaining cuts suffice.
