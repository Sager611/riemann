# Sharp order at the simplex-cone radius

**Reviewed: [accepted](review/R1_2027-01-02.md), no corrections.** See [prior work and limitations](LITERATURE.md). Fix n≥4, k=⌊n/2⌋, l=n−k, and put

    ρ=√(kl/((k+1)(l+1))),    L=√((1+ρ)/(1−ρ)),    r₀=1/(2+2ρ)=(1+L⁻²)/4.

Use a Haar-rotated regular simplex fan in ℝⁿ, centred at the minimum-ball centre of a width-one body. Let B count its closed cells containing a diameter. Then as ε↓0,

    sup_{K: R²≤r₀+ε} E[B] = Θₙ(ε^(n/2)).                               (9)

The lower bound holds with R²=r₀+ε. The same order holds for the probability of at least one bad cell and for E[wB]/E[w] with any possibly body-dependent weight bounded above and below by fixed positive constants (constants in Θ may then depend on these bounds). In particular the power in the [four-dimensional estimate](BALANCED.md) cannot increase. This concerns a fixed fan under random rotation, not optimal partitions.

## Upper bound: two small events from one fixed chord

Use unit vertices pᵢ with off-diagonal dot products −1/n. In cell i set gⱼ=−pⱼ, qⱼ=(pᵢ−pⱼ)/√(2+2/n) and rⱼ=gⱼ/√((n+1)/(2n)), for j≠i. The q and r bases are dual and C=cone{gⱼ}. As in [the chord inequalities](SETUP.md), z(v)=x(v)+x(−v) is 1-Lipschitz. A witness v satisfies

    |z|²+2|v·z| ≤ L⁻²+4ε,     qⱼ·z≥|qⱼ·v|,     z=z(v).

For sⱼ=sign(rⱼ·v) (ties arbitrary ±1), let Srⱼ=sⱼrⱼ. Then Δ=z−Sv∈C and 1=Σ(rⱼ·v)(qⱼ·v)≤v·Sz. Constant signs are impossible for sufficiently small ε.

For a split of sizes m,n−m let U,V be the unit vectors along the sums of generators with positive and negative signs, respectively. Their dot product is −ρₘ, where ρₘ²=m(n−m)/((m+1)(n−m+1)) by the Gram matrix. Write d,e for the normalized sum and difference of U,V. Then Sd=Lₘ e, Se=d/Lₘ with Lₘ²=(1+ρₘ)/(1−ρₘ); S is isometric on the orthogonal complement (the orthogonal within-group difference spaces). Also gⱼ·d>0 and |gⱼ·e|=Lₘ gⱼ·d: in the positive group gⱼ·U=√((n−m+1)/(nm)) and gⱼ·V=−ρₘ gⱼ·U, and similarly in the other group.

Since ρₘ²=m(n−m)/(m(n−m)+n+1), the maximal norm L occurs only for sizes k,l. Therefore 1≤Lₘ|z| forces such a split for all sufficiently small ε. For any one of these finitely many labels put

    v=t e+a d+u,     z=b d+c e+y,     u,y ⟂ span{d,e}.

Here t>0 by the signs defining e, and b≥t/L since Δ∈C. From

    1 ≤ |Sᵀv|² |z|² ≤ (1+(L²−1)t²)(L⁻²+4ε),     1 ≤ L²|z|²

we get 1−t=O(ε), b=L⁻¹+O(ε), |u|+|y|=O(√ε), |v·z|≤2ε. The first-order cancellation is essential:

    |c−La| ≤ Lb−t = O(ε)       by Δ∈C,
    tc+ab = v·z−u·y = O(ε),     hence a,c=O(ε).

At the fixed direction e we have |2h(e)−1−c|≤1−t by testing the two endpoints against ±e, and |z(e)−d/L|=O(√ε) by the Lipschitz bound. Thus

    |h(e)−1/2|=O(ε),    |∇ₛ h(e)|≥1/(4L),    |d−Lz(e)|=O(√ε)

for sufficiently small ε, since 2∇ₛ h(e) is the tangent projection of z(e). All constants are uniform in the body.

For uniform e the first two conditions have probability O(ε): the great-circle integration by parts in [BALANCED.md](BALANCED.md) gives E[|∇ₛ h|² 1{|h−1/2|≤s}]≤(n−1)Rs, since the random tangent now has dimension n−1. Given e, d is uniform on the unit sphere S^(n−2) in e⊥, so the final condition costs another O(ε^((n−2)/2)) by cap area. Sum over labels and cells.

## Matching family: an equatorial ring and a pole

Fix an axis ξ, let R²=r₀+ε, β=√(4R²−1)=√(L⁻²+4ε), and include in the body

    (βξ+v)/2 for every unit v⊥ξ,      −Rξ,      (1−R) times the unit ball.

These sets together have diameter one. For the ring and pole use (R+β/2)²+1/4≤1, which holds for R²≤1/3 and thus for sufficiently small ε since r₀≤.3. All points lie in the R-ball. A standard Euclidean constant-width completion still lies there: any point outside is more than one from a point of the inner ball. The ring and pole are radius-R contacts with zero in their convex hull, fixing the minimum-ball centre and radius.

Take just one balanced label. In its moving coordinates consider axes

    ξ=√(1−a²−|u|²) d+a e+u,      u⊥d,e,    |a|≤γ ε,    |u|≤γ√ε

with γ>0 a sufficiently small fixed constant. Here qⱼ·ξ>0 for small ε because d is a strictly positive combination of all generators. Put η=ξ·Sξ and N=|Sξ−ηξ|. Uniformly for 0<γ≤1,

    |η| ≤ (L+1/L)γ ε + γ² ε,     N² ≥ L²(1−a²−|u|²)−η²,
    βN ≥ 1+2L² ε−Oₙ(γ² ε+ε²).

Choose γ small and then ε small; this gives βN≥1+|η|. For v=(Sξ−ηξ)/N, a unit vector orthogonal to ξ,

    |qⱼ·v| = |sⱼ−η| (qⱼ·ξ)/N ≤ β qⱼ·ξ.

So both ring endpoints (βξ±v)/2 are in this closed cell. In the random frame ξ is uniform on S^(n−1); the displayed patch has area comparable to ε·(√ε)^(n−2) by the graph chart at d. This proves the matching order. Finally 1{B>0}≤B≤(n+1)1{B>0}, and bounded weights change the ratio only by bounded factors.
