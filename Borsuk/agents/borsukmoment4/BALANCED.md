# A one-chord estimate for W at the lower endpoint

**Reviewed: [accepted](review/R1_2027-01-02.md), no corrections.** Use the [setup](SETUP.md), with no symmetry hypothesis on the centred width-one body. For 0<τ≤1,

    R² ≤ .300 + .0004 τ²   ⇒   E[wB]/E[w] ≤ .78 τ⁴.                    (7)

In particular W holds up to .3004, with zero ratio up to .300 by letting τ decrease. This is a weighted estimate, **not** a new radius range for Borsuk partitions. The two factors of τ² come from a cap on S² and a thin band of steep support on S³. Only one fixed chord per label is tested.

## Seven possible signs, then three

Fix a cell i, write p=pᵢ, gⱼ=−pⱼ, rⱼ=gⱼ/√(5/8) for j≠i. The rⱼ are dual to qⱼ. Suppose v witnesses the cell. Write z(u)=2m(u), z=z(v), K₀=1/5+.0016 τ². Then

    |z|²+2|v·z| ≤ K₀,      qⱼ·z ≥ |qⱼ·v|,      |z(u)−z(v)| ≤ |u−v|.

These follow from |z±v|≤2R, the cone and the cross distances respectively. Choose sⱼ=sign(rⱼ·v), arbitrarily ±1 at ties, and define the involution S by Srⱼ=sⱼrⱼ. Then

    1 = Σ(rⱼ·v)(qⱼ·v) ≤ v·Sz,         Δ := z−Sv ∈ C.

If all signs agree the first inequality is impossible. Otherwise let k and l count the signs. On the span of the two unit vectors along the sums of the gⱼ in each group, their dot product is −ρ with ρ=√(kl/((5−k)(5−l))) by the simplex Gram matrix. S preserves the first vector and negates the second (positive group first). Thus S takes their normalized sum to L times their normalized difference and the latter to 1/L times the former, L²=(1+ρ)/(1−ρ). On the orthogonal complement S is an isometry: it acts by the corresponding signs on the two orthogonal within-group difference spaces.

Consequently 1≤L√K₀. A 1:3 split has ρ=√(3/8) and L²<4.2, impossible here. For 2:2, L=√5, the normalized sum is p and the normalized difference e=Σsⱼrⱼ/√8. In particular e·v>0. There are three such axes per cell up to sign.

## Localization

Write v=t e+a p+u and z=b p+c e+y, with u,y orthogonal to e,p. We have b≥t/L from Δ∈C. Since |Sᵀv|²≤1+4t² and |Sz|²≤|z|²+4b², the inequality v·Sz≥1 implies

    1−t² ≤ (5−1/K₀)/4 ≤ .01 τ²,      b² ≥ (1−K₀)/4 ≥ .1996,
    |y|²+c² ≤ .002 τ²,       |v·z| ≤ .0008 τ².

For the last bound use |z|²≥1/5. Every generator gⱼ has p·gⱼ=1/4 and |e·gⱼ|=L/4, so

    |c−La| ≤ Lb−t ≤ √(1+.008 τ²)−t ≤ .0091 τ².

Here t≥√.99 and 1−t=(1−t²)/(1+t). Now

    (Lt+b)|a| ≤ |v·z| + |u||y| + t |c−La|,

giving |a|≤.006 τ². This puts Sv=(t/L)p+La e+Su in the dual cone: each gⱼ has orthogonal projection to {p,e}⊥ of length √(5/8), hence

    gⱼ·Sv ≥ t/(4L) − 5|a|/4 − √(5/8)|u| > 0.

Thus |z|²=|Sv+Δ|²≥|Sv|²≥t²/5+1−t². Feeding this back gives

    1−t² ≤ .002 τ²,    1−t ≤ .00101 τ²,    |c−La| ≤ .00501 τ²,
    (t+b/L)|c| ≤ |v·z| + |u||y| + (b/L)|c−La| ≤ (.0008+.002+.45·.00501/L) τ².

In particular |c|≤.0033 τ². The fixed chord at e therefore satisfies all three conditions

    |h(e)−1/2| ≤ .0022 τ²,     |∇ₛ h(e)| ≥ .20,     |z(e)−p/L| ≤ .09 τ.    (8)

Indeed e·x(v)≤h(e)≤1+e·x(−v), so |2h(e)−1−c|≤1−t. Also |z(e)−z|≤√(2−2t)≤.045 τ, while |z−p/L|²≤K₀+1/5−2t/5≤.002004 τ². Finally 2∇ₛ h(e) is the projection of z(e) to e⊥, of length at least b−.045 τ>.40. The conditions do not depend on the sign of e by constant width and evenness of z.

## Haar average

For each label e is uniform on S³ and conditionally p is uniform on S² in e⊥. The last condition of (8), projecting to e⊥, puts p within Euclidean distance .09 L τ of a fixed vector. A ball of radius d<1 about any vector cuts out at most a cap of angular radius asin d on the unit sphere, by the distance to a ray from the origin. Its probability here is at most

    (1−√(1−.0405 τ²))/2 ≤ .0103 τ².

To bound the other two conditions let s=.0022 τ². On any unit-speed great circle write H for h restricted to that circle. Its derivative is the supporting point dotted with the unit tangent, by uniqueness and continuity of support points. It is Lipschitz since x is Lipschitz. Almost everywhere −H≤H″≤1−H: the supporting point gives H(θ+t)≥H(θ)cos t+H′(θ)sin t, and the same lower bound applies to 1−H on the opposite circle. Hence |H″|≤R. Integrating by parts with clip(H−1/2,−s,s) on the circle yields

    avg (H′)² 1{|H−1/2|≤s} ≤ Rs.

Boundary levels cause no term since H′ vanishes almost everywhere on each level. Average over random circles: conditionally on position the tangent is uniform in dimension three, giving one third of the squared spherical gradient. Thus the probability of the first two conditions is at most 3·.549·s/.20² < .091 τ².

A union bound over the 15 labels yields E[wB]≤20·15·.0103·.091 τ⁴. To lower-bound E[w], pair the frame with its negative, also Haar in SO(4). The mean of their unclipped log weights is 1−20(max h(pⱼ)−min h(pⱼ)) ≥ 1−20(2R−1)>−1. If either hits the upper clip the mean weight is at least 10; otherwise AM–GM and the lower clip give at least exp(−1)>4/11. This proves (7).
