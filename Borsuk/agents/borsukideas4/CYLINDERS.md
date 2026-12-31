# 5 · Repairing a projection by one independent class

**Proof for review.** A sufficient condition for a compact diameter-one body: choose a direction and a compact fifth part of diameter <1 hitting every unit pair of projected length ≤T. Use a four-cover of the projection of diameter ≤T. To ensure strict margins, enlarge the fifth part to a relatively open neighbourhood of diameter <1 and work with the compact remainder in the four closed cylinders.

For **T=.9905**, no such direction and fifth part exist on the following 45 points, hence also on any completion. This is a barrier for the uniform rule, not at T=.99 or inside the remaining radius gap: the example contains a unit regular 4-simplex. The rule unnecessarily repairs all short projections, rather than only monochromatic ones.

In the sum-zero space of ℝ⁵ take the five contacts pᵢ=Peᵢ/√2, vᵢ=pᵢ/√.4. Include

- ten qᵢⱼ=−c(pᵢ+pⱼ), c=(√5−1)/2;
- for each i and every ±1 vector of two pluses and two minuses on the other coordinates (zero at i), include
  y=−pᵢ/4+h vᵢ+σ/4, h=(1−1/√2)/2.

Each qᵢⱼ is at distance one from pᵢ,pⱼ (use c²+c=1), and closer to the others; |q|=c√.6<.48. For fixed i, opposite signs give a unit y-pair. Relative to the tetrahedral base centre −pᵢ/4 the four base vectors have norm √(3/8) and dot ±1/(2√2) with the unit direction σ/2. Hence y is at distance one from the two negative-sign base vertices, closer to the others and to pᵢ. For different i the y-distance squared is ≤3·.5²+2·.264²<1: the special coordinate lies between −.011 and −.010, the other values between .252 and .253 or −.248 and −.247. The two negative q coordinates lie between −.263 and −.262, others between .174 and .175. Opposite sorting maximizes squared distance, giving a q–y bound 2·.516²+2·.423²+.186²<1. All decimal comparisons follow by squaring.

Fix a unit axis u. Every unit pair whose heights differ by ≥a=.138 projects to distance ≤√(1−a²)<.9905. A fifth part hitting those pairs contains at most one simplex vertex, say i (choose a dummy i if none). The other four heights have range <a, hence sum of squared deviations from their mean ≤a². Orient u so w=u·vᵢ≥0 and put dⱼ=u·(pⱼ+pᵢ/4) for j≠i. Since Σpⱼpⱼᵀ=I/2,

    Σ dⱼ=0,    Σ dⱼ²=(1−w²)/2≤a²,    w>.98.

The i-height differs by >a from every other contact height, forcing pᵢ into the fifth part. Thus every qᵢⱼ and every other contact is excluded from it. In particular

    u·(pⱼ−qᵢⱼ)=(3c−1)√.4 w/4+(1+c)dⱼ < a.

As the coefficient of w exceeds .135, this gives dⱼ<.0036. Four zero-sum numbers bounded above by t have sum of squares ≤12t² (apply Σ(t−dⱼ)²≤(4t)²). So w>.9998, then dⱼ<.0019 by substitution.

Now |u·(σ/2)|=√2 |Σ_{σⱼ=1}dⱼ| ≤2√2·.0019. Each y at this i has a unit neighbour pⱼ outside the fifth part with height difference ≥h w−(√2+1)·.0019>.138. Thus **both** opposite y must be in the fifth part, impossible.