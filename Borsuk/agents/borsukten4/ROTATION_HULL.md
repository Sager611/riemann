# Weighted rotations without exact axial symmetry

**Theorem for review.** Let K⊂ℝ⁴ be centred at its minimum-ball centre, of constant width 1 and squared circumradius R²≥.314. If its support varies by at most **1/100000 on each latitude** about some axis, then for the [original weight C and actual bad count B](REVOLUTION.md),

    E[(B−1)w] < −.2454.

Equivalently, the hull of rotations fixing that axis has diameter at most D=1.00001. Indeed the maximum width of the hull is 1 plus the maximum latitude oscillation, by the width identity. In particular distance ≤1/200000 in uniform support norm from any function of latitude suffices. No smoothness or exact rings in K are assumed. The class is larger than in [the uniform-shift calculation](DEFECT.md#5-stronger-rotation-hull-bound-by-charging-near-ties-locally). This does **not** give a sign on all centred bodies.

The gain is that any competitor almost tying on one endpoint must lose by a definite amount on the other. We keep the ratio of the two transverse radii throughout the test. The resulting possible non-pole labels lie in a window **linear** in D−1 rather than proportional to its square root.

## 1. Meridional constraints and chord correction

Use the sum-zero coordinates, two-ring parameters and integration measure of [the axial proof](REVOLUTION.md). Put d=D²−1 and R₀=.578. A transverse radius is at most D/2 by taking opposite azimuths. Since R>D/2, there must be contacts of both axial signs. Taking one on each side and applying the [ring argument](DEFECT.md#1-diameter-lines-control-azimuthal-variation) to the rotation hull gives

    R²/D² ∈ [.3138,1/3],     R≤D/√3<R₀.

The rotation hull need not have constant width. Nevertheless all its meridian points satisfy (2) in the axial proof with D² on the right of the ring constraints. Use those upper bounds for support values of K and its **actual** width 1 for lower bounds. These bounds are uniform over all twists of K about the axis.

Consider a unit chord x=a q+U, y=b q+V in a single cell, with U,V transverse. Denote the unit axis by q. Its line has distance H>.222 from the origin. Indeed write x=f+αl, y=f−βl with l=x−y, f⊥l, H=|f| and α+β=1. Both coefficients are positive since |x|,|y|<1. The [cone cosine floor −2/3](REVOLUTION.md#small-radius-elementary-endpoint) gives

    αβ≤H²+2H/√5,

using |x|²|y|²=(H²−αβ)²+H². If H≤.222, then α,β≤J=√(.584²−H²) and αβ≥J(1−J). This would give 2H/√5≥J−.584², impossible since J>.540 and 2(.222)/√5<.540−.584².

Let u=|U|, v=|V|. The sum u+v cannot vanish: the chord line would contain the origin. Put

    p=u/(u+v),     m=min(p,1−p),     k=|U−V|,
    ω=(1−p)U+pV,   E(p)=√(2d p(1−p)).

Free relative rotation gives (a−b)²+(u+v)²≤D². Hence |ω|²=p(1−p)((u+v)²−k²)≤d p(1−p). Subtracting ω from both ends produces a meridional unit chord, still at heights a,b, with opposite transverse vectors of lengths s=pk≤u and t=(1−p)k≤v. It satisfies the **unwidened** D-ring bounds because both radii only decrease. Its convex combination with weights 1−p,p lies at μq for μ=(1−p)a+pb. Change the pole sign to have μ>0, and swap endpoints if needed to have a≥b, updating p accordingly. Then

    μ²≥H²−d/4>.221²,     k>.24.

For the second inequality, the corrected line passes through μq and has unit direction with transverse length k. Its distance to zero is μk≤R₀k, so k≤.24 would force H≤.24R₀+√d/2<.222. In particular p=s/(s+t) is defined.

## 2. A definite joint loss to each rival

For i the original winning cell and j≠i, set A=xᵢ−xⱼ, B=yᵢ−yⱼ. We prove A+B≥h=.068. A [sharper independent lemma](RIVAL.md) is not needed for this proof.

First the common face Cᵢ∩Cⱼ has cosine floor −λ=−1/√6. Repeat the cone calculation in [§6 of the axial proof](REVOLUTION.md#small-radius-elementary-endpoint) with two zero coefficients instead of one: the exclusive support counts l,n satisfy l+n≤3 and λ²=ln/((l+2)(n+2))≤1/6. Set c=√(.3). Then xⱼ≤c|x|−A/2 by projecting (eᵢ+eⱼ)/2. Raise coordinate j to a tie and recenter: X=x+A Peⱼ, Y=y+B Peⱼ, with P subtracting the mean. These belong to the common face, |X|≤|x|+cA and |Y|≤|y|+cB. Expand X·Y≥−λ|X||Y|:

    x·y ≥ −λ|x||y|−(1+λ)c(|y|A+|x|B)+(1/5−λc²)AB.

The final term is nonnegative. Since |x−y|=1 and |x|,|y|≤D/√3, this gives

    A+B ≥ (√10/D)((6−√6)/10−D²/3) > .068.

## 3. Linear rival window and individual caps

Let δ=qᵢ−qⱼ denote the coordinate gap for the associated pole, not necessarily positive. Taking the balanced combination of the two endpoint gaps gives

    h m ≤ (1−p)A+pB ≤ μδ + E(p).                                    (1)

If i loses at the pole, (1) implies m<m₀=2d/(h²+2d). Also μ≥.422−1.057m in this case. Indeed the end with smaller transverse radius has norm ≥1−R>.422 and transverse radius ≤mD. Its axial distance from μq is at most m. Thus

    μ ≥ √(.422²−m²D²)−m ≥ .422−1.057m.

The latter follows by squaring at 0≤m≤m₀<.009. Therefore all possible nonwinning labels lie within

    τ = d/(2h(.422−1.057m₀)) ≤ .000356133

of the pole winner, using E(p)−hm≤√(2dm)−hm≤d/(2h). If the nearest rival might be inside this window, count all labels whose lower gaps are within it, including the winner. Do this for each pole separately and take a union, not the sum of repeated labels.

Otherwise i must be the pole winner, and every δ>0. For a lower bound g>0 on the particular gap, put

    Λ(g) = min(√(d/2)/g, (d+√(d²+2hd R₀ g))/(hg)).

Indeed E²≤2dm and (1) give hE²≤2d(R₀δ+E). Solving the quadratic, dividing by δ, and using monotonicity gives E/δ≤Λ(g). For the corrected chord write its transverse directions as ±z with |z|=1, z⊥q. It must pass the following two inequalities for **each** rival:

    −(a+Λ(g))δ ≤ s(zᵢ−zⱼ),     t(zᵢ−zⱼ) ≤ (b+Λ(g))δ.             (2)

The perturbation in each gap is bounded by √2|ω|≤E(p). The caps may be reduced further to E_hi/g when the p bin supplies a sharper E_hi. At s=0 or t=0 keep the undivided inequality.

## 4. Finite signed enclosure

Use [the parameter chart and pole exclusion tests](REVOLUTION.md#4-excluding-a-pole-on-a-whole-axis-tetrahedron) with r=R²/D², heights restored by multiplying ring coordinates by D. Use the actual unit-chord difference √(1−(s+t)²), not D, since only its position changed. Key refinements in the [rational generator](../helpers/rotlinrun/generate.py):

- Divide [0,D/2] into 512 equal outward height bands for the chord and 128 for the support. Skip radial boxes wholly below k=.24 or above k=1. For a radial grid pair indexed by l,n, the bounds on p are l/(l+n+1) and (l+1)/(l+n+1).
- Intersect these intervals with 128 equal p bins, using inclusive endpoints. In one bin bound m below and E above. Discard if the upper affine bound on (1−p)a+pb is <.221. By (1), every candidate must have nearest rival gap ≥(h m_lo−E_hi)/R₀. All lower thresholds are rounded down.
- For each remaining bin and each gap tier, take componentwise maxima of the relaxed ratios in (2), dividing by the lower radial endpoint for nonnegative numerators and the upper for negative ones. A nonnegative numerator at a zero lower height leaves that side unconstrained. Tier values are lower bounds on the actual gaps. Since the caps decrease with the tier, tests using just the nearest rival's tier are conservative. For speed, reject a group of bins only by testing enclosing caps and the smallest necessary gap.

The [fixed solver](../helpers/rotlinrun/integral.cpp) uses the interval tests, signed weight bound and Haar normalization of the axial proof, charging uncertain labels. For each axis box take the union of possible labels at the two poles and let N be its size. An upper bound on (B−1)w is −w⁻ if N=0, zero for N=1 and (N−1)w⁺ otherwise. This accounts for nonwinning competitors; **there is no additional tie charge**.

The original parameter tile 1 was inconclusive. Split its three parameters at their midpoints to form tiles 9–16. Use tiles 2–8 and 9–16, depth 19, except depth 21 on tile 9. These cover every parameter. For each body only its own tile's bound applies; do not average across bodies. The largest upper sum is tile 2:

    −10802499705311550586698596352 / 2⁹⁴ < −.54538.

The Haar multiplier exceeds 9/20, giving the stated sign. Replay `bash Borsuk/agents/helpers/rotlinrun/replay.sh weak`. [Integer aggregate](../helpers/rotlinrun/check.py) · [independent inspection](../helpers/rotlinqa/RESULT.md). The optional sharp-gap variant also passes at uniform depth 19, without the stronger depth-21 refinement; its weaker reported aggregate does not reverse the geometric improvement.
## 5. A contact-only consequence and the remaining barrier

Suppose K has two full contact rings on opposite sides of its equator for a common axis (one may degenerate to a point). No symmetry of K itself is required. Then the preceding theorem applies if

    R²≥.333331111071.

Indeed K lies in the rotationally symmetric envelope formed by the circumradius ball and unit balls about the two rings. The [sharp diameter calculation](../helpers/rotthreshold/PROOF.md) gives, with r=R², k=1−2√(1−1/(4r)),

    diam(envelope) ≤ 1+k−3k²+k³ ≤ 1+(9/2)(1/3−r).

The constant 9/2 is sharp to first order for the envelope, not necessarily for K. The sharper polynomial is increasing in k for 0≤k≤.1; k decreases as r increases. To reproduce the rounding of our threshold take z=1/100000 and t=z+3z²+17z³+120z⁴. Direct rational evaluation gives t−3t²+t³<z and 1/(3+2t−t²)<.333331111071. These inequalities imply that the entire rotation hull has diameter ≤D. [Independent threshold verification](../helpers/rotthqa/RESULT.md).

**What prevents the same argument over the rest of the two-ring range?** The envelope can actually have diameter larger than D. The two-ring lemma gives equality examples for the envelope, not counterexamples to W. A more direct pilot at r=.314 and φ=0, β=π−2θ tested all five cells in that envelope, without assuming opposed transverse chord directions. [Conditioning the weight on the candidate chord](../helpers/rotjoint/METHOD.md) moved the numerical signed upper estimate from −.00593±.00523 to −.02352±.00528 (nine stratified replicates of 2,300 frames). This was one parameter corner with floating-point geometry. Coarse boxes for the full range did not certify the sign. No broader contact-only result is claimed.
