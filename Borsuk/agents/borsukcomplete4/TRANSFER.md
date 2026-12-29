# Endpoint transfer with a movable centre

Use unit diameter and squared radius r. The [existing Lean transfer](../leantr/Transfer.lean) keeps the old centre, contracts the old points and adds an equilateral triangle. The loss is at most 1+(11/2)(1/3−r). Here the centre moves. No regularity or finiteness of the input is needed.

**Theorem.** Suppose .322≤r≤1/3 and the ball of radius s=√r about 0 contains X, of diameter ≤1, with a surrounding triangle of contacts. Set

> L=√(4−1/r),   w=1−L,   g=1+w.

There is a translated copy of X/g which together with three unit-side equilateral contacts fits inside the ball of radius R=1/√3 and has diameter one. This works even if the old contacts are not discarded. Consequently an endpoint bound T₀ gives a five-part bound gT₀ on X. At r=.322 the required strict threshold rises from 1/(1+11·.034/6) to **1/(2−√(4−500/161)) ≈ .94852586**.

## Proof

In the contact plane, the three circular gaps are at most α=arccos(1−1/(2r))=120°+M because they do not exceed π. They sum to 360°. Thus the smallest possible chord is 2s sin(60°−M)=2s sin α=L, attained with gaps 120°−2M,120°+M,120°+M. If M=0 we are done. Otherwise 0<M<π/6 and 0<w<.06.

Let qᵢ be three unit vectors 120° apart labelled in order. Write the actual contacts pᵢ as s times qᵢ rotated through δᵢ, choosing a common rotation so Σδᵢ=0. The feasible δ are the triangle with three vertices given by cyclic permutations of (0,M,−M). Indeed the three nonnegative gap deficits α−gap sum to 3M, and each extreme puts all deficit into one gap. Label the extremes by the index j of the zero rotation. Denote the barycentric weights by λⱼ and the corresponding actual contacts at extreme j by pᵢʲ.

We exhibit a shift c such that

> |c|≤E=gR−s,     |pᵢ−c−gR qᵢ|≤w.                 (1)

Then (X−c)/g is inside the R-ball, and every new contact Rqᵢ is at distance ≤(1+w)/g=1 from every transformed old point by (1). The old distances scale exactly by 1/g.

At extreme j the other two vertices form a chord of length L parallel to the corresponding new edge of length g. Align the two edge midpoints by cⱼ=−x qⱼ with
> x=s cos(60°−M)−gR/2,   A=E−x=(√3g−1/s)/2.

Here s cos(60°−M)=1/(2s)−s. Since 1/s=√(3+2w−w²) is between √3 and √3+w/√3, we have
> w/√3≤A≤√3w/2,  0≤x≤E.

For the sign of x, use 2−L²=1+2w−w²≥(1+w)(1+w/3)≥g/(s√3), equivalent to x≥0. In radial and tangent coordinates at qᵢ the errors pᵢʲ−cⱼ−gR qᵢ are (−A,0) for i=j and (−√3w/2,±w/2) for the other two, by the midpoint alignment and (g−L)/2=w.

Set c=Σλⱼcⱼ. Then |c|≤E. Fix i and put t=δᵢ/M. The weighted mean of the three errors has radial coordinate in [−√3w/2,−w/√3] and tangent coordinate of magnitude |t|w/2 (the two nonzero rotations have opposite signs). To get the actual error, add
> s(cos(tM)−λᵢ−(1−λᵢ)cos M, sin(tM)−t sin M).

The radial correction lies between 0 and s(1−cos M) by concavity. Since
> w=1−√3s+√3s(1−cos M)+s sin M,

it is at most w/√3. The tangent correction has magnitude at most s(1−|t|)M(1−cos M), by integrating from |t| to 1 and using M cos M≤sin M≤M (angles in radians). This is at most (1−|t|)w/2 since M≤π/6<√3/2. Thus the actual radial and tangent magnitudes are ≤√3w/2 and w/2, proving (1). ∎

**Scope of sharpness.** In the extreme triangle the short chord has length L. Any matching of old and new contacts obeying the second inequality of (1) must have g≤L+2(g−1), hence g≥2−L. This is optimal for the matched-contact triangle-inequality proof, not necessarily for unrestricted transfer.

**Band inversion.** For T₀∈(1/2,1) the strict conclusion gT₀<1 holds for
> r>1/(4−(2−1/T₀)²).

If the endpoint hypothesis is given only for complete bodies, extend the transformed input by first adjoining the concentric ball of radius 1−R, then taking a maximal diameter-one extension. It lies inside the R-ball by the inner ball, and remains supported by the equilateral triangle. This is the [completion argument](../borsuksector4/PROOF.md). If the endpoint result is stated only for finite inputs with a uniform ≤T₀, compactness of graph colouring gives the same bound on arbitrary inputs. Strict <T₀ for every finite subset alone yields ≤T₀, so the strict inequality in the band inversion matters.

## Thresholds for three requested cutoffs

Use strict inequality at each cutoff. The two exact thresholds are 1/(1+11(1/3−r)/2) and 1/(2−√(4−1/r)).

|r|Previous|Movable centre|
|--:|--:|--:|
|.322|.941324129|.948525861|
|.3277|.969947784|.974538152|
|.330|.981996727|.984961536|

The new loss divided by 1/3−r is 3/(r(1+√(4−1/r))), at most 4.789 on this band and tending to 9/2.

