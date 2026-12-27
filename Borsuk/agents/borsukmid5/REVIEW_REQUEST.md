# Review request · rotation in ℝ⁵ through r=.295

**Claim.** Every compact diameter-one X⊂ℝ⁵ of squared circumradius ≤.295 splits into six parts of diameter ≤.999999. The orientation may depend on X, not just its contacts. This is +.0017 above the reviewed .2933 endpoint. Please review the following paper proof, especially the asymmetric exclusion window and the complementary assignment of the two error spaces. [PROOF.md](PROOF.md) gives the full computations and replay commands; the geometric argument is not machine-formalized.

## Proof

Translate the centre to zero and put R²=.295, H=.999999, m=.69491, M=H²/(2R²)−1∈(m,.69492), c=1/√2. In the sum-zero hyperplane of ℝ⁶ (projector P), use cones selecting a maximal coordinate. If Rλx,Rλ′y are in cone i at distance ≥H with unit directions x,y and radii fractions ≤1, then −x·y≥M by separate convexity in the radii. Neither endpoint can be zero.

Write x=−Pp/|Pp|, p≥0,pᵢ=0. Project Pp onto the cone: it gives −Pq where qᵢ=0, qⱼ=(h−pⱼ)₊ off i and 6h=Σ(p+q). This has a unique positive root by slopes, and the residual is polar (nonnegative entries off i) and orthogonal to the projection (zero on supp q). Hence ν=|Pq|/|Pp|≥−x·y, λ²+1+2λν≥H²/R². Scale h to one. Write T=supp q, S the other off-i indices, s,t the respective sizes of S,T. Then Σ_S p=s+1, so s≥1, and ν>0 gives t≥1. Put A=(s+1)/s, B=|Pq|², V_S,V_T the within-block sums of squared deviations of p. By the residual norm |Pp|²=A+V_S+B. Thus B≥m²(A+V_S)/(1−m²)>.933(A+V_S). But B on [0,1]ᵗ is bounded by the maximum over its corners of j(6−j)/6 for j ones; divided by A this gives 2/3,1,1,3/4 for t=1,2,3,4. Hence ν≤c and {s,t}={2,3}. Also λ>.992 by the radial inequality.

Capping one T coordinate of q at .8 drops both maxima below .933A. Thus β=mean_T p<.2. Since B/A=(1−β)²+V_T/A≤1−2β+5β² (V_T≤t(t−1)β²), monotonicity gives β<.037. Let a,f be normalized −P1_S,−P1_T; a·f=−c. Use a and its in-plane perpendicular towards f as axes. The plane projection of x is (√2a+βf)/√Y, Y=|Pp|²/A≥1.933. Denote its coordinates by (C+z,z), and the norms of the within-block deviations of x on S,T by U,V. Then

> z=cβ/√Y≤.019, V²=V_T/(AY)≤κz², κ=8 for s=2 and 3 for s=3,
> C=√(2ν²−2V²)≥.979, U²=1−2ν²+V²−2z(C+z).

The projection −Pq/|Pq| is within .08 of f (off-plane norm V/ν and positive plane projection along f) and within .19 of y (dot ≥M/ν by polarity). The primary vector of y is within .21 of y by C≥.979 applied to y. Distinct normalized negative centred indicators of these sizes have distance >.76 from intersections, so y has primary block T. Order the pair so x has the 2-block. Thus κ=8 for x, κ′=3 for y.

For one label i,S, right-translate a frame by rotations in span(a,f) from a toward f fixing the two block deviation spaces. Compare an earlier x with a later y at phase difference φ. The y plane coordinates before rotation are (−cC′,c(C′+2z′)). Their negative dot is at least

> J = k(CC′−2zz′)+d(Cz′+C′z+2zz′)−UV′−VU′,

where k=c(cos φ+sin φ), d=√2 sin φ. This is concave in φ on [.0349,1.545] since both trigonometric multipliers are positive and concave there. The respective endpoint lower pairs (k,d) are (.7313,.0493) and (.725,1.4) by alternating series.

For κ=8 or 3 let C₀=√(2m²−2κz²)>.979. Then C≥C₀+√2(ν−m) by differentiation. Since .725·.979√2>1, replacing C,C′ by C₀,C₀′ loses at least the gain (ν−m)+(ν′−m). To bound the remaining expression use

| κ | z ≤ | C₀ ≥ | U ≤ | V ≤ |
|---|---:|---:|---:|---:|
| 8 | .01852 | .98275−.152z | .185−4.98z | 2.829z |
| 3 | .01765 | .98275−.055z | .185−5.2z | 1.733z |

Indeed U²≤1−2m²+(κ−2)z²−1.958z decreases as a bound and the bound is negative at the cutoffs. Rationalize √2m−C₀ and use these cutoffs for the C₀ bounds. Replace z² by .019z in the upper bound for U² and compare with the squared table entries. After substitution the lower bound is separately affine in z,z′. All eight corners exceed .6954. Thus J>.6954+(ν−m)+(ν′−m) throughout the phase interval.

The squared cross distance divided by R² is at least λ²+λ′²+2λλ′J. Using both original radial inequalities, the actual distance exceeds one if

> J > ν/λ′ + ν′/λ − M/(λλ′) + (1−H²)/(2R²λλ′).

Since 1/λ+1/λ′−1/(λλ′)≤1 and .992<λ,λ′≤1, the right side minus (ν−m)+(ν′−m) is ≤.69492+2(.70711−m)(1/.992−1)+(1−H²)/(2R²·.992²)<.6952. Hence two occurrences are impossible at these phase differences.

For each of 60 labels (i,2-block), use closed enclosures of the indicated endpoints, radial inequalities and component bounds. They give a compact frame event by projection. On each circle of right translates its phases avoid every circular distance in [h,b]=[.0349,1.545]. Distances <h form equivalence classes since 2h<b. Each class fits in an arc of length ≤h (lift around one member and compare extremes); interclass gaps exceed b. At most four classes fit since 5b>2π. At most three have total length ≤3h; four have total ≤2π−4b. Both bounds are <2π/60. Haar averaging over frames and the respective circle subgroups gives probability <1/60 per event. Some frame avoids all 60, proving the claim with arbitrary tie-breaking.

## Checks and scope

[check.py](check.py) certifies the tabulated bounds and eight corners exactly. [verify.py](verify.py) independently verifies the cross test in 25 nonlinear boxes by concavity in projection lengths, without the linear error bounds. The six controls must fail. [Envelope.lean](Envelope.lean) covers scalar steps only.

Please also check the [one-bend minimax and sector inequalities](PROOF.md#pilot-three-contact-fans). The fan minimum is only for the stated split at a∈[0,M] on the equilateral lens. Reflection symmetry on the opposite fibres and closed axial caps are essential to the broader obstruction. Neither the pilot nor the necessary conditions for forced pairs rule out another contact-only partition.
