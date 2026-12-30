# Endpoint samples and rules — independent review requested

This is a new review, not a repeat of [the published transfer and explicit band review](review/R1_2026-12-29.md). The proofs, system and exact comparison are reproduced below. Please try to falsify:

1. All 30 snapped sets are compatible and contain the required exact contact seeds. Check the quadratic-field rotation, rational enclosures for the rings, mixed-pair allowance and exhaustive Star46 lower check.
2. The six-parameter adaptive arc system attains ≤.93986460 on all samples. Check lens eligibility, nearest ties on the nine sites, axial ties, arc inclusions and exact determinant signs. Verify support fits without trusting their training labels. Rebuild both C++ checkers and execute the two Python replays with assertions disabled.
3. The two-circle argument excludes the three fixed templates but does not disprove adaptive C. The finite-to-compact step is conditional on a uniform proof for all finite inputs, not inferred from these samples.

Search scores A, B and coarse C are only mesh results. No general .9485 endpoint theorem is claimed. [SHA256SUMS](SHA256SUMS) covers the packet and witnesses.

---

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


---

# Three-contact endpoint: which assignment to test?

**Candidate for review: adaptive adjacent arcs (C).** Six continuous parameters and a finite tie choice. On the same 30 samples used for the free search the worst certified upper was .93986460. This is a finite-sample certificate, not a theorem about the unsampled boundary. In fact restricting C to a particularly successful three-template catalogue already fails on a tiny compatible configuration (§4).

## 1. Direct comparison

All rows use the full 16,384 points of each of the 30 sets, contacts and near-contact points included. The middle column is the *same* hardest free sample throughout. Numerical values are mesh results, not optimality claims. Certified upper bounds include all rounding allowances.

|Assignment|star-61887|Maximum over 30|Where|Scope|
|---|---:|---:|---|---|
|Free multilevel|.91556762|.91556762|star-61887|certified|
|A. Half-circle path|.98675336|.98685734|star-3344|numerical|
|B. Fixed fan + rotation|.94431203|.95625784|random-73|numerical|
|C. Two free arcs, coarse|.94312011|.94394116|star-540|numerical|
|C. Three-template catalogue|.94687764|.94848815|revolve-389|certified|
|C. Adaptive adjacent arcs|.93957850|.93986460|star-127|certified|
|D. Ordered support cuts|.93659597|.93798017|random-73|certified|

Full tables: [unrestricted and support](verified.tsv), [mesh scores and winning parameters](rules.tsv), [catalogue and adaptive](ratios.tsv), [prefix test](heldout.tsv). In verified.tsv the second field is the six-clique bound and the next four are prefix upper bounds; the final two fields are facet count and support upper. Use .90279296 instead of the six-clique bound on every star sample. Certified ratios are stored in units of 10⁻⁸.

## 2. Finite inequality system for C at .9485

Use diameter √3, the three contacts p₀,p₁,p₂ of [PROOF](PROOF.md), and write x=(a,b) with planar a and transverse b. Define k(x) by maximising a·pᵢ, using smallest index on ties, except that a=0 can use a fixed index κ. Choose
- three thresholds 0<gᵢ≤1;
- three unit transverse rays u₀,u₁,u₂, with det(u₀,u₁)>0 and det(u₁,u₂)>0.

Each ray is one degree of freedom. Arc j=0,1 is directed counterclockwise, left closed and right open. Define the following predicates:

> E(x): b·b≥g_{k(x)}².  
> Aⱼ(x): E(x) ∧ det(uⱼ,b)≥0 ∧ det(uⱼ₊₁,b)<0.  
> Cᵢ(x): k(x)=i ∧ ¬A₀(x) ∧ ¬A₁(x).

They partition the input because both widths are <π and their sum is <2π. At T₀=1897/2000 the precise feasibility system is, **for every** pair x,y in X with
> 4,000,000 |x−y|² > 3·1897²,

impose
> ¬(Aⱼ(x) ∧ Aⱼ(y)) for j=0,1;  
> ¬(Cᵢ(x) ∧ Cᵢ(y)) for i=0,1,2.

This is five Boolean exclusions per long edge. Include x or y equal to a contact. For the subfamily with one common g there are four continuous parameters; the six-parameter form permits a different transverse threshold for each nearest contact. The target theorem is **for every compatible finite X with the three contacts, there exist parameters satisfying all exclusions**. Its validity is open here.

A direct phase search is possible for fixed gates. Starting at a proposed ray, extend the first arc until the first long pair with both ends eligible would enter. Extend the second from that boundary by the same rule. In a finite cyclic list, the latest admissible end of an arc cannot move earlier when its start moves forward, since taking a suffix cannot introduce a forbidden pair. Thus this greedy pair of arcs maximises the reserved interval at that start (allow a width cap). Removing more points from the contact classes only helps. This is the principle behind [arcs.cpp](arcs.cpp) and [phase.cpp](phase.cpp). The mesh searches propose witnesses only; the strict test uses the actual integer rays, not degrees rounded for printing.

## 3. Exact arc replay

[angles.tsv](angles.tsv) associates width *names* in quarter-degree units with integer vectors (c,s), s>0. A width acts by (x,y)↦(cx−sy,sx+cy); normalisation is irrelevant to determinant signs. [witnesses.tsv](witnesses.tsv) gives two seven-integer blocks after the name: g₀,g₁,g₂ in thousandths, two width names and a starting ray. Use κ=0 for the catalogue and κ=1 for the adaptive rule except star-540 (κ=0). On star-540 the adaptive gates are .500,.525,.475; all other adaptive winners use a common g. Both rule families therefore have genuine per-sample witnesses, not choices made per pair.

[arccheck.py](arccheck.py) uses rational squaring in ℚ(√3) on the star seed, exact comparisons on the lattice and the known midpoint ties of the nine seed. For two-dimensional a=(x,y), nearest is 0 when x≥0 and 3x²≥y², otherwise 1 if y≥0 and 2 otherwise (except κ). The lens ring points are ineligible by b<.001 and nearest to the endpoint with their axial sign. Balanced transverse core points require the same κ convention as other points on a=0. Distances are independently rechecked with [audit.cpp](audit.cpp). Run after [the sample replay](PROOF.md#certificate-replay):

    python3 -O arccheck.py

## 4. Why the phase-only simplification is not enough

The catalogue uses (g,left width name,right width name) = (.510,420,412), (.430,432,436) or (.510,400,400), plus a single starting ray. The 30 successes do **not** make this a universal rule.

Take two transverse circles of radius 3/4 with planar centres −p₁/2 and −p₂/2, plus all three contacts. Every pair of circle points has squared distance ≤3/4+9/4=3; the largest contact-to-circle squared distance is 9/4+9/16<3. Translate both circles by p₀/1000 so all their points have unique nearest contact p₀. They still fit the unit ball (planar radius ≤.501) and the contact distances remain strict. Every catalogue entry leaves an unreserved interval longer than 140°: each of the five integer width vectors has positive y and −x/y<.345. Thus its angle is at most 90°+arctan(.345)<109.5° (tan z≥z+z³/3 on 0≤z<π/2 and z=19.5π/180> .34). Hence the complement has length >141°. In this interval pick two directions 140° apart, one on each circle. Both sites go to p₀ and have squared distance
> 3/4+(9/4)sin²70° > 3·.9485².

For instance sin 70°=cos(π/9)>1−(22/63)²/2>.939. Hence just these two chosen points per catalogue phase obstruct it on the compact set. A finite version follows by sampling both full circles every 1° (the unreserved interval has length >141°). Every such set has an actual diameter-√3 completion with the three contacts. This is **not** a counterexample to adaptive C: the width parameters can increase.

## 5. Learned convex rule D

For c=1,…,4 use a polytope H_c, the intersection of m_c affine halfspaces n·x≤h. Assign the first containing class, with 5 the remainder. For each of the 30 samples the learned classifier has Σm_c≤53. This is at most **212 continuous parameters** (three for a unit normal, one offset per cut), plus the four integer sizes. For a finite X impose the same five pair exclusions as §2 with the predicates
> B_c(x)=(x∈H_c) ∧ ⋀_{k<c}(x∉H_k),  H₅=ℝ⁴.

The [training procedure](support.cpp) orders the free classes by size, protects the remaining training sites of a class, and cuts the provisional cell along the current farthest pair direction at the support of those protected sites. At least one endpoint is removed when the pair exceeds the protected diameter with sufficient slack. This uses the free labels for fitting, not for classifying. The [witnesses](fits/) contain no point labels. [replayfit.cpp](replayfit.cpp) independently takes all possible branches on uncertain ties at irrational seed sites. A point satisfying the first c−1 rejections can belong to c if no defining cut is certainly violated; it cannot belong to a later class if all cuts at c are certainly satisfied. It tests all within-class pairs, so spurious branches are safe. There is no proof that 53 cuts suffice in general.

A separate [held-out rule](rule.py) uses only the first m labels from the corresponding m-point free solution. Assign each unseen point independently to the class minimising the maximum distance to that class's frozen prefix sites. No repair is permitted. This checks extrapolation rather than compression. Its parameter count is high: m sites and their labels. [Results](heldout.tsv) are numerical, not continuous bounds.

## 6. Controls and search domains

[rules.cpp](rules.cpp) takes the exact same grid files, with no deletion or reassignment after applying the rule. A running cache contains actual rejecting pairs; breaking ties or declining a score equal to the incumbent is immaterial. A full direct maximum rechecks the winning partition.

- **A:** the path assignment of [CLOSED §3](../borsukhalf4/CLOSED.md), with all six orders i,j,k. Give each cap its contact colour. Outside, quadrant A₂ gets k unless blocked by its cap, then j. A₁ gets i unless blocked; if blocked use j, except give colour 5 if blocked also by the j cap or forced by an A₂ site displaced to j. Lower half-circle colours 4 and 5 split at 270° plus reserve shift relative to the starting phase s. For b=0 choose angle s. Mesh: 360 integral s, shifts 0, ±5, ±10, ±20, ±30 degrees, common cap radii .00001,.03,.08,.15,.25,.40,.55, blocking ratios .987,.995,.999,.9999,.999999. This is a finite variant, not the limiting proof.
- **B:** rotate all 47 [archived fans](../borsukband4/fans.txt) through 360 integral transverse phases. The spherical cells and table entries follow [band §2](../borsukband4/PROOF.md). This is best on that archive and mesh only.
- **C coarse:** nearest contact plus two disjoint free arcs, with gate either transverse radius or distance from the nearest contact. Threshold .05 or .10 through 1.10 in steps of .10; both lengths independently 50° through 140° in steps of 10°, gap a nonnegative multiple of 30°, phase step 5°. The adjacent refinement and exact replay are separate.

The mesh winner parameters in [rules.tsv](rules.tsv) are respectively i:k:s:shift:cap:blocking ratio, fan ID:rotation, and gate kind (0=transverse):threshold hundredths:lengths:gap:phase.

**Bridge.** A verified common T₀≤.9485 for all finite inputs by either exclusion system gives a T₀-colouring of every input by finite graph compactness, not necessarily by a single limiting classifier. Alternatively thicken a finite net colouring by its mesh to obtain a slightly weaker strict bound. A closed bounded input is compact; take closures for arbitrary bounded sets. The translated [transfer theorem](TRANSFER.md) would then cover .322≤r≤1/3 since .9485<.94852586. The 30 finite tests provide neither such a uniform theorem nor an error estimate for an entire completion.
