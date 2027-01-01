# A geometric transfer without prescribed contact rings

**Theorem for review, finite enclosure below.** In ℝ⁴ let K be centred of width one, R²≥.314. Suppose every diameter line comes within Δ=1/30000 of the same axis ℝq through the circumcentre. Then W holds for K. No rotational symmetry or assumption that the closest points on the lines lie on the chords is needed.

Write ε=1/10000, τ=5ε and D=1.000105. The numerical choice Δ=ε/3 is conservative. We use [the two-pole proof](REVOLUTION.md) with two changes: first enlarge the contact constraints using widths of approximate rings; then pay explicitly for labels not on the axis.

## 1. Diameter lines control azimuthal variation

The opposite support points in a unit direction d have difference d and are unique. Write d=cq+k u with k=√(1−c²)>0, u a transverse unit vector. The support points are

    x=a q+s u+v,       x′=b q−t u+v,       v⊥q,u,       s+t=k.

Here s,t need not be nonnegative. Minimizing distance between the line of d through x and the axis gives |v|, so |v|≤Δ. Along a unit-speed great circle of transverse u the support derivative is k x·u′=k v·u′. Thus h(cq+k u) changes by at most πkΔ over each latitude. In particular any rotation around q moves K by at most πΔ in Hausdorff distance, and **any two points placed at arbitrary azimuths have distance ≤1+πΔ<D**. This follows by rotating just one relative to the other, not paying twice.

All transverse radii are ≤D/2. If R>D/2 then contacts cannot be equatorial and straddle the axis height zero. Choose any two in opposite hemispheres. With the larger unsigned angle named β we again have

    0≤φ≤β≤θ=arcsin(D/(2R)),         β−φ≥π−2θ.

In particular R²/D²∈[.3138,1/3], and R<.58. These are constraints on two contacts, not assertions about exact contact rings. The actual meridian pairs (a,s), now using s as nonnegative transverse **norm** only in the enclosing bands, satisfy the ring inequalities with diameter D because their azimuth can be changed.

## 2. Clamp projected pairs to a meridian

By the support property applied at cq−ku, h(cq−ku)≥h(cq+ku)−2ks. The latitude oscillation gives s≥−πΔ/2; likewise t≥−πΔ/2 using −d. Replace s by S=clip(s,0,k), t by T=k−S and remove v. The resulting points

    X=a q+S u,       X′=b q−T u

undergo the same translation, of length ≤Δ√(1+π²/4)<ε/√2. Their difference is still d. In the parallel case k=0, remove the common transverse offset, of norm ≤Δ by the line hypothesis, and put S=T=0 with any u. Each corrected point lies in the enlarged ball R+ε, has transverse norm ≤D/2+ε, and lies within D+ε of either contact at any azimuth. Support bounds for **actual** K are valid using these same outer bands. No approximation to its width is made.

Orient d to have c≥0. Then a−b=√(1−(S+T)²). Suppose the original chord lies in a single cell. Its distance from zero as a line exceeds .21. Indeed write x=n+αd and x′=n−βd, n⊥d, α+β=1. Because the norms are <.58, α,β∈(.42,.58). If |n|≤.21 then A=αβ−|n|²>.42·.58−.21² and 5A²>4|n|². The normalized dot product −A/√(A²+|n|²) is then less than −2/3, contrary to the [cone angle lemma](REVOLUTION.md#small-radius-elementary-endpoint).

A convex combination of the corrected endpoints lies on the axis at μq with |μ|>.21−ε/√2>.20. Every winner gap shifted by at most ε in the common translation. Therefore the original label is within ε/|μ|<τ of winning at the pole sign(μ)q. At a pole with minimum gap g≥τ the winner must be exact; use the enlarged caps (a+ε/g)/S and (b+ε/g)/T where g can be any valid lower bound, as in [the stability argument](STABILITY.md). True label count B is bounded by the summed surviving pole flags plus twice the total number of near competitors. Since all support bounds are for K itself there is no separate weight drift.

## 3. Signed integral criterion

For any certified upper S₀ on the eight enlarged tile integrals before Haar scaling, S₀<0 implies

    E[(B−1)w] ≤ .45 S₀ + 152τ.

Indeed the angular frame about the axis need not be uniform after conditioning on azimuth-dependent support values. The pole and support bounds above hold for **every** such angle. Only the marginal Haar law of q enters the integration. Thus the same dyadic pushforward and tie estimates apply. It suffices to check S₀<−.169.

The [enlarged strip generator](../helpers/rotfree/generate.py) partitions (R/D)²∈[.3138,1/3] and the same two ring-angle parameters into 8 boxes and restores the physical scale D. Use R+ε for the containing radius in both tests. For true support use diameter D and transverse cap D/2; for the chord test use D+ε and D/2+ε. The true diameter equation and width identity remain at 1. The [integral checker](../helpers/rotfree/integral.cpp) uses the tiered minimum gaps and outward signed sum. At depth 18 the budget is inconclusive. At depth 19, 524,288 leaves per tile, the largest upper numerator is −6931581474806958538247634944 over 2⁹⁴. Hence the final signed upper bound is <−.0814.

[Integer final check](../helpers/rotfree/check.py) · [replay](../helpers/rotfree/replay.sh) with arguments `1/10000 1/2000 19` · [non-axial example](ASYMMETRIC.md).
## 4. A criterion using support values alone

A separate consequence of the **same checked tiles** is that W holds when R²≥.314 and the supporting heights on each latitude have oscillation ≤ξ=1/100000001. No derivative hypothesis is needed. Equivalently, the convex hull of all rotations of K about the axis has diameter ≤1+ξ: in any direction its width is 1 plus the difference between the maximum and minimum support on that latitude.

To prove this, take a true unit chord with axial heights a,b and transverse vectors U,V. Its length squared is (a−b)²+|U−V|²=1, while free relative rotation gives (a−b)²+(|U|+|V|)²≤(1+ξ)². If both transverse norms vanish there is nothing to correct. Otherwise translate the chord by the negative of the following point on its transverse segment:

    v=(|V|U+|U|V)/(|U|+|V|).

Then

    |v|² = |U||V| ((|U|+|V|)²−|U−V|²)/(|U|+|V|)²
         ≤ (2ξ+ξ²)/4 < ε²/2.

The new transverse endpoints straddle zero, and their radii sum to |U−V|. The arguments in §§2–3 now apply verbatim, using the same D since 1+ξ<D. In particular any centred K in the original band within **1/200000002** in support norm of a support depending only on latitude satisfies W, whether or not that comparison support has the same radius. This doubles the radius from [the direct perturbation estimate](STABILITY.md) when both apply.

## 5. Stronger rotation-hull bound by charging near ties locally

The same argument permits

    ξ=1/4000001,     D=1.00001,     ε=1/2000,     τ=1/400.

Indeed 1+ξ<D, (2ξ+ξ²)/4<ε²/2 and .314/D²>.3138. The corrected chord argument in §2 remains valid since R≤D/√3<.58 and .21−ε/√2>.20. Consequently points within **1/8000002** of any function depending only on the axis latitude in uniform support norm also suffice, for R²≥.314. No new radius bound for the comparison function is required.

Here τ exceeds the range used for the 152τ tie charge. Instead assign a set of possible labels at each pole over a whole chart tetrahedron:

- If the gap lower bound is ≥τ, include only the pole's maximizing label, and only if the enlarged strip test does not exclude it.
- Otherwise include **every** label whose gap lower bound is ≤τ. This includes the maximizing label even if the leaf also contains regular axes.

The union over both poles contains all captured labels. Let N be its cardinality. Use (N−1)w⁺ for N≥2, zero for N=1 and −w⁻ for N=0. This needs no separate exceptional probability estimate. Projection errors, support enclosures, width and angle formulas are as in §4 with these new constants.

[Generator](../helpers/rotgap/generate.py) · [interval masks](../helpers/rotgap/integral.cpp) · [exact sum calculation](../helpers/rotgap/check.py). Fixed depth 18 passed tiles 2–8, not tile 1. Tile 1 was still inconclusive at depth 22, then passed at depth 24, giving the worst signed upper sum −4587621989362253323560812544/2⁹⁴. After scaling this yields **E[(B−1)w]<−.1042**. The mixed-depth input uses the same strip data for all tiles; no inference is drawn from the failed shallower tile-1 attempts.
