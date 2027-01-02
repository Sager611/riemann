# Two arcs on the direct three-contact band

Use diameter one and T=.9999. The supporting contacts p₀,p₁,p₂ of common squared radius r∈[.322,1/3] are in the first plane and their convex hull contains the origin. Write a site as (a,b), h=|b|. Its owner is a nearest contact (maximising a·pᵢ with consistent tie resolution). An edge is long when its squared length exceeds T². Use common gate g=.27. In [rule C](../borsukcomplete4/RULES.md#2-finite-inequality-system-for-c-at-9485), two adjacent half-open intervals in transverse bearing receive their own colours for sites of h≥g. All other sites get their owner colour. Each free width must lie in (0,π).

## Tier conclusion: rule C

The [sharp angles](ANGLES.md), finite winding test below and [maximal-gate
test](VARIANTS.md) do not give a ≤12-parameter inequality with margin .005.
The winding test retains the same-owner pair but has no proved bound on q.
Deleting that pair in the sector shortcut admits [24 simultaneous unit
pairs](STRESS.md) at r=.322, g=.30, for every mesh (margin −.0001), although
nearest-owner colours already work there. Even the separate active-gate
sector test has [witnesses](VARIANTS.md) limiting the margin to .0029.
Neither obstruction refutes C. For the scope of the exact results see
[review](review/R1_2027-01-01.md). The [cap test](RIM.md) is a different
rule under an additional transverse support hypothesis.

## Preliminary pair bounds

* If the owners agree, a long edge cannot have even one endpoint at h≤.27.
* A long edge of two eligible points has transverse angle >arccos(.422)>65°.
* With the same owner the bound is >arccos(−.439)>116°.

The integer checker [pair.cpp](pair.cpp) contains three tests in this order. It uses scale 10⁶, squared units 10¹². Here is why the searches enclose the entire feasible domain.

Rotate the designated owner to (R,0), R=√r. In the general edge test choose any contact as p₀. By the contact geometry in [the span proof](../borsukdirect4/PROOF.md#upper-certificate), the others have coordinates (−u,±√(r−u²)), .18≤u≤.33, with independent choices of u. Contact distance implies u≤1/(2R)−R. The upper bound is decreasing in R, hence the truncation in the checker using the lower endpoint of the R interval. Take .567450≤R≤.577351 and cap r at 1/3. Reflect if necessary so the first site's second planar coordinate is nonnegative. For common owner p₀ each planar first coordinate is nonnegative since a·p₀≥0 by convex combination.

Only seven scalar intervals are branched: the four projected coordinates and the three contact data. The owner checks use upper bounds for a·(p₀−pⱼ). At each projected site a the height satisfies
> h² ≤ min(r−|a|², minⱼ(1−|a−pⱼ|²)).

For upper bounds take minima of squared coordinate differences over their interval boxes, and round roots up. With planar distance squared D, squared length is D+h²+k²−2hk cos γ. For a common owner and h≤g use D+(h+k)². At cos γ≥c use D+h²+k²−2chk. It is separately convex in h,k; the maximum on [g,hmax]×[g,kmax] is at a corner. Here c=.422 or −.439. Thus the comparisons with T² are outward. Coordinates and roots remain integral, and the largest expressions are below 10¹⁶ in magnitude. A branch is rejected only by an outer test; a node cap, unresolved unit-width box or positive search result is not a certificate. In the three tests the visited counts were 16941, 553115 and 33165.

## The greedy chain

In this section and the winding argument the input is **finite**. The first long-pair end need not be attained on an infinite input, even a compact one, because the threshold is strict. See [the finite-subset bridge](FINITE.md) for what transfers.

On the lifted bearing line let F(s) end the longest free interval starting at s, with right endpoint excluded and width capped at W=179.5°. Its value is the minimum of s+W and the second bearing of a long pair of eligible sites with both bearings ≥s. Include all periodic lifts. F is nondecreasing: moving the start to the right only removes obstructions. If the two greedy intervals are used, every failure occurs in the suffix [F(F(s)),s+360°) by the mixed estimate. A failing suffix has a long common-owner pair, so it has length >116°. Each greedy step has length >65°, so no step can have reached W (179.5+65+116>360). In particular width caps and zero-width repairs never occur at a failure.

Consequently failure at s has three pairs, with ordered lifted bearings
> s ≤ a < b ≤ c < d ≤ e < f < s+360°,

where ab,cd are eligible long pairs and ef a same-owner long pair. Conversely such an ordered triple forces failure for that start, regardless of the precise greedy second seam: F(s)≤b, F(F(s))≤d by monotonicity. Each chain forbids the starts in the half-open interval (f−360°,a]. The left endpoint is excluded because f would leave the suffix there. Tied bearing events must be processed together. Even without the cap, an attempted first interval must end at or before b, so the second contains c if it passes d. Both default endpoints would remain in the suffix. For any successful start the lower angle bound guarantees both greedy widths are positive; narrower widths can also be chosen. In a general unconstrained cap test one must allow zero advances and repair by splitting the other arc, or by moving both to an empty gap.

Move s counterclockwise. While the earliest first-block obstruction still lives, b is unchanged; choose the latest possible a among pairs ending at b. Upon crossing a, all terminating events at b are lost. At the next failure b strictly increases; d is nondecreasing, and the first default obstruction's end f is nondecreasing. Ties in either later step permit its witness to persist until its first endpoint is lost. For a finite set one can equivalently take a minimal cyclic cover by the forbidden start intervals. When ordered by increasing right endpoint a, the left endpoints f−360° also increase (otherwise there is containment), and successive intervals must meet or touch. Thus for two successive chains (unprimed then primed) one must have f′−360°≤a<a′, and f<f′. All cross distances between their sites are ≤1.

## Winding formulation (proved reduction)

Work with the finite input. For each integer q≥4 take q triples of eligible directed long edges, with the third edge in each triple sharing a common owner. Sites can coincide across pairs. Require all distances between sites and to contacts ≤1 and all sites in the ball. Choose lifts in triple j satisfying
> aⱼ < bⱼ ≤ cⱼ < dⱼ ≤ eⱼ < fⱼ ≤ aⱼ₊₁ < aⱼ + 360°,
> a_q = a₀ + (q−1)360°.

Failure at every start for this gate **is equivalent** to feasibility for some such q. Indeed, take the minimal cyclic interval cover above, traverse it in **decreasing** order of right endpoints and add a turn after every step. Since the preceding right endpoint is at least the current left endpoint, each fⱼ≤aⱼ₊₁ as required. One negative traversal plus q added turns gives q−1. Conversely translate aⱼ by −360°j. These translated right endpoints run strictly downwards over one turn. Each forbidden interval covers the gap up to its right endpoint from the next translated endpoint, exclusive of the latter. The next interval includes the latter, handling equality. The angle bounds imply aⱼ₊₁−aⱼ>246°; summing forces q≥4, or generally q>360/(360−2φ−ψ) if the denominator is positive. This is a lower bound, not a cutoff.

For fixed q there are at most 6q sites plus the contacts and 24q+2 parameters: 4 per site plus r and two contact gaps minus global transverse rotation. Associate the appropriate deterministic owner to each suffix endpoint, not independently selectable incompatible tie marks. A positive proof can relax these to closed inequalities. A true feasible system would defeat the chosen gate, not necessarily every gate. The [winding pilot](../helpers/arcwinding/TABLE.md) is numerical only: 256 attempts in 32 cells at g=.27, best attained minimum .978491855367 at .322 extreme, q=5. The deficit .021408144633 is an observed shortfall, not a certified margin.


## Mixed threshold refinements (independent audit)

The [low-pair certificate](../helpers/arclow/PROOF.md) permits larger gates. A gate may be chosen separately for each owner up to a safe common upper limit. With eligibility h≥g, mixed safety only requires that no long same-owner pair have an endpoint at h<g. The certified slab estimates also exclude equality, unlike the maximal gate chosen from a finite input. In the regime with no mixed long same-owner pair this **cannot improve on taking all gates at the upper limit**: increasing a gate only removes eligible edges, while all long default edges remain eligible. The claim concerns caps known safe for the actual triangle and owners, not arbitrary increases past the mixed regime.

The obstruction to further increases is not a near-contact perturbation. For the equilateral triangle fix a contact on the positive first axis. Use sites (√(r−h²),0,h,0) and (δ,0,−√(r−δ²),0), δ>0 small. They uniquely share that owner. For δ→0 their squared distance tends to 2r+2h√r. Thus for g>(T²−2r)/(2√r), choose h<g making this limit strictly between T² and 1, then choose δ small. Both sites satisfy every contact constraint since the farthest contact gives squared distance ≤3r. Adjoin (√r−1,0,0,0) if needed to attain diameter one: its norm is 1−√r and it is opposite the first contact. The example forbids the blanket mixed estimate for this g, not the rule.

For planar dot product ≥0 the same formula 2r+2g√r is a direct upper bound. In the remaining case write the sites' planar coordinates as (x,y),(X,−Y) with all coordinates nonnegative. Write the other two contacts as (−u,±v), v=√(r−u²) with u chosen independently. The owner condition gives x≥my, X≥mY for any uniform lower bound m≤v/(√r+u). For a potentially positive w=yY−xX this implies y>mx, Y>mX, justifying the second narrowing as well as w≤(y−mx)Y and w≤(Y−mX)y. A negative upper estimate for one factor only discards the box via the nonnegative-dot test. The opposite-side contact gives squared norm ≤1−r−2(ux+vy); the loss is concave in u on an interval and minimized at an endpoint. This proves the five-variable outer-box reduction used in [low.cpp](../helpers/arclow/low.cpp).


## Why a fixed six-start certificate cannot work at g=.27

At both r=.322 (extreme) and 1/3 (equilateral) there are inputs blocking all six starts 0°,60°,…,300°. [six.tsv](six.tsv) has two blocks of 36 sites; first column 0 or 3, then the four coordinates in units of 10⁻¹¹. Add p₀=√r(1,0) and p₁,p₂=√r(c,±√(1−c²)), c=1−1/(2r). The two incident contact distances are exactly 1. In each six-site row group, successive sites in order give ab, cd, ef for the corresponding start. [cert.py](cert.py) tests every pair distance, gate and radius, strict common ownership of ef, and angular order by exact integer comparisons. Distance to the contact surrogates is bounded by 1 minus four grid units, more than the square-root rounding error. Score differences have the corresponding strict buffer. The ray test replaces √3 by its grid floor and checks the determinant sign with margin. The smallest designated distances exceed .99995567 and .99994359, respectively. All six fixed starts fail even with arbitrary widths, not all starts.

The example also gives a barrier for every choice of gates at most .27. Raising gates can break a first or second obstruction. This is not a counterexample to adaptive C.

