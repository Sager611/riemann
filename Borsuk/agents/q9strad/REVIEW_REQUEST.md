# Q9 — two-sided extension inside the expanded simplex prism

**Status:** proof submitted for fresh review; explicit examples certified by `check.py`. This removes a two-sided class, not all of Q9.

## Statement

Let V be a unit regular 7-simplex in ℝ⁸. Let X have diameter 1 and be within distance 1 of every vertex of V (in particular, this holds if V ⊂ X). Write (μ,s) for the barycentrics of the orthogonal projection onto aff V (Σμᵢ=1) and signed height. Choose either unit normal for which s≥−1/2 on X; at least one exists because the height range has length ≤1. Put ℓ=min μᵢ. Suppose

- s<1/4 ⇒ ℓ≥−1/32;
- s≥1/4 ⇒ ℓ≥−s/3.

Then X splits into nine parts of diameter at most **√(1783/1792)**. In particular the hypothesis holds whenever ℓ≥−1/32 throughout X. No extra height bound on the taller side or depth beyond either apex is imposed.

**Partition.** Colour 0 covers s≥1/4. Colour j covers s≤1/4, ℓ≥−1/32, μⱼ=max μᵢ. These nine closed regions cover X; give overlaps to any one colour. The bound is on the whole region traces, even at ties and at the cut. It holds directly for bounded sets and their closures; no inference from finite unit-graph colouring is used.

## Proof

In these coordinates d(x,y)²=‖μ−ν‖²/2+(s−t)². The eight unit-ball conditions are equivalent to ‖μ‖²+2s²≤1+2ℓ. In particular |s|≤3/4 by ‖μ‖²≥1/8 and ℓ≤1/8. Also m=max μᵢ satisfies m≤1: use ‖μ‖²≥m²+(1−m)²/7 and ℓ≤(1−m)/7 to obtain 8m²+14s²≤8.

**Tail.** If s,t≥1/4 and the minima are ℓ,k, then ⟨μ,ν⟩≥ℓ+k−8ℓk (expand the dot product after subtracting the minima). Thus d²≤1+8ℓk−2st. If both minima are negative, ℓk≤st/9, so d²≤67/72. If the product is nonpositive the bound is ≤7/8. If both minima are nonnegative and at least one is ≤1/16, then ℓk≤1/128 and d²≤15/16. Otherwise subtract 1/16 from all entries: each remainder vector has nonnegative entries summing to 1/2, which gives ‖μ‖²,‖ν‖²≤11/32. The dot product is nonnegative and |s−t|≤1/2, giving d²≤19/32. Hence the tail has squared diameter ≤15/16.

**Base cells.** Take two points in colour j and set ξ=μ+𝟙/32, η=ν+𝟙/32, S=5/4, M=ξⱼ, N=ηⱼ. Both shifted vectors are nonnegative of sum S, and M,N∈[S/8,33/32] are their maxima. The squared distance is unchanged by this common shift of the barycentrics. For heights of the same sign, ‖ξ‖²≤SM, ‖η‖²≤SN, ⟨ξ,η⟩≥MN and |s−t|≤1/2. The bilinear expression S(M+N)/2−MN is ≤595/1024 by checking the four corners, so d²≤851/1024.

For opposite heights label the points so that 0≤s≤1/4 and t=−u, 0≤u≤1/2. Use the moment bound of the simplex-cell proof (Theorem A, `../simplex8/proof.md`), here in shifted, nonnegative coordinates. From ℓ≤(1−m)/7 and the unit-ball constraints,

‖ξ‖² ≤ B−2M/7−2s²,  B=1223/896.

Also ‖ξ‖²≤SM and ‖ξ‖²≤M²+(S−M)² (keep coordinate j and bound the sum of squares of the remaining nonnegative mass). The bounds hold for η with N,u. The combination s²+‖ξ‖²/2 is bounded by the minimum of two increasing functions of s² and one constant, so the bound can be evaluated at s=1/4. The η bound is evaluated at u=1/2. Also 2su≤1/4. Consequently

    d² ≤ 9/16 + (F(M)+G(N)−2⟨ξ,η⟩)/2,
    F(M)=min(SM, M²+(S−M)², 1111/896−2M/7),
    G(N)=min(SN, 775/896−2N/7).

Every η coordinate is at least L=max(0,S−7N). Hence ⟨ξ,η⟩≥MN+(S−M)L. For fixed M the resulting upper bound on F+G−2⟨ξ,η⟩ is piecewise affine in N, decreasing past N₀=775/1376, the breakpoint of G. It suffices to check S/8, S/7 and N₀ (in this order in [S/8,33/32]). Write M₀=1111/1376, the intersection of SM and 1111/896−2M/7.

| N | Upper bound on F+G−2⟨ξ,η⟩ |
|---|---|
| S/8 | F−S²/8 ≤ SM₀−S²/8 ≤105/128, since M₀<13/16. |
| S/7 | F+S²/7−(2S/7)M ≤775/896: use SM below S/2 (increasing bound), M²+(S−M)² on [S/2,15/16] (convex bound), and 1111/896−2M/7 above 15/16 (decreasing bound). The three endpoint values needed are 25/32, 775/896, 771/896. |
| N₀ | F+(S−2M)N₀ ≤ SN₀+(S−2N₀)M₀ by the increasing and decreasing linear bounds on either side of M₀. As 9/16≤N₀≤S/2 and M₀<1, this is at most S−(2−S)(9/16)=53/64. |

Thus d²≤9/16+775/1792=1783/1792. None of the bounds uses an interior-only assumption on heights, extremality or barycentric weights. ∎

## Exact discriminating tests

`check.py` checks every squared distance in ℚ(√5), verifies colours directly on the coordinates, and checks the one UNSAT formula with DRAT-trim. It also checks that each configuration breaks both one-apex depth tests at its displayed V: on each side some point lies deeper than 87/800 and farther than 1 from the opposite apex. This does not claim to rule out all rotated completions.

- **Pentagonal join (11 points, 50 edges).** Let g=(√5−1)/2. Off V the three points have projected barycentrics (ℓ repeated six times, ℓ+a,ℓ+b), ℓ=(1−a−b)/8, with (a,b)=(g,g),(g,0),(0,g). Their heights are h,−(1+g)h,−(1+g)h, h²=g/2−3/16. The distances give K₆ joined to a 5-cycle (the two remaining vertices of V are a diameter edge in the pentagon); χ=6+3=9, no K₉. Min μ=(2−√5)/8>−1/32. The theorem's orientation puts the two lower points in the tail and the third in a base colour. The rule applies to all compatible augmentations in its region. E.g. add the whole ball of radius 1/16 around V's centroid: W lies within radius 3/4 there by the moment inequality, and that small ball projects into V's simplex (each barycentric deviation is at most √2/16). This gives a compact, infinite, still nine-chromatic example.
- **Rigid rational blocker (16 points, 48 edges).** The exact same-prism pair at heights 42/172 and −31/172 is unit (d²=(55/64)(42/43)²+(73/172)²=1), has a strict common maximum and lies in the two fold bands. Axial points at ±1/2 form a unit pair in the two fold caps. On each side a separate unit pair at height ±1/4 is strictly higher (in that orientation) than either endpoint of the same-prism unit pair. Therefore **no oriented horizontal tail cut + frozen eight prisms** works on this set, for any cut height or boundary convention. The set itself is 8-colourable; this is a rule barrier, not a Borsuk counterexample. Coordinates: `rigid()`.

**Transfer (nonnegative projections, d=4–7).** With d vertices in ℝᵈ, the same cut and d prisms work if μᵢ≥0. For the base pairs S=1 and M,N∈[1/d,1], so the same corner bound gives d(x,y)²≤9/16+(1−1/d)/2<1. For two tail points use d(x,y)²≤1+dℓk−2st. If either minimum is ≤1/(4d), this is ≤15/16. Otherwise subtract 1/(4d): the remaining nonnegative mass is 3/4, hence ‖μ‖²,‖ν‖²≤9/16+7/(16d)≤43/64. The heights lie in [1/4,√((d+1)/(2d))]⊂[1/4,4/5], so d(x,y)²≤43/64+(11/20)²=1559/1600. No lower-dimensional claim for negative coordinates.

**Review targets:** tail sign cases; cancellation of height squares and monotone replacement by the two extreme heights; all three N breakpoints; rigid witness's threshold obstruction; compact bridge and scope. The residual Q9 obstruction has a point outside the expanded prism (or violates the stated tail condition) in every eligible orientation; the rational blocker shows that changing only the cut height cannot handle it.
