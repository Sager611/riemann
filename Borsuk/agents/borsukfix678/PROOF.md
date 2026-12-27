# Borsuk bands in dimensions six to eight

Normalize compact X to diameter 1 and centre of its minimum ball 0. Write r for its **squared** radius and N=n+1. A minimal support is a minimal set of contacts on that sphere whose convex hull contains 0. For m support points with positive barycentric weights λ, r=Σ_{i<j}λᵢλⱼ|pᵢ−pⱼ|²≤(m−1)/(2m); m≤N by minimality. At equality the support is regular of edge 1.

Baseline: [ledger](../../LEDGER.md), dimensions [6](../../dims/n6.md), [7](../../dims/n7.md), [8](../../dims/n8.md), [Lean sources](../lean58/src/). Lean covers r **strictly below** 2/7, (5−√15)/4, 5/18 respectively, and the Jung point 3/7, 7/16, 4/9 via the unit-simplex theorems. Compactness gives a paper neighbourhood of each Jung point without an explicit radius. In dimension eight the full closed maximum-coordinate cells already attain diameter one at Jung: a tie rule alone does not bound their suprema. The two arguments below extend [the five-dimensional method](../borsukfix5/PROOF.md).

## A. Small radius · paper claim

A single rotation, **chosen from X**, of the N simplex cones gives N parts of diameter ≤H=.999999 when r≤R² in this table. Entries other than n, split and L are **millionths**. These are sufficient endpoints for this packing, not an optimality assertion.

| n | split | L | R² | E | w | v | d | ℓ | δ (radians) | μ |
|---|---|---|---|---|---|---|---|---|---|---|
| 6 | 3+3 | 70 | 286000 | 10602 | 68700 | 10170 | 2745 | 998990 | 20358 | 763308 |
| 7 | 3+4 | 280 | 281820 | 2694 | 32910 | 2661 | 687 | 999760 | 4873 | 777669 |
| 8 | 4+4 | 315 | 277830 | 2371 | 29280 | 2419 | 593 | 999809 | 4072 | 802436 |

### Projection and stability

Work on the sum-zero hyperplane of ℝᴺ with orthogonal projector P. The ith cone is where coordinate i is maximal. Write C=⌊n²/4⌋/N, c=√(C/(1+C)). If a pair in one cone has distance ≥H, the negative dot of its unit directions x,y is at least M=H²/(2R²)−1 by separate convexity in the radii (only corner R,R can attain H). Neither point is zero.

Write x=−Pp/|Pp|, p≥0, pᵢ=0. Project Pp onto the cone: the projection is −Pq with qᵢ=0 and qⱼ=(h−pⱼ)₊ off i, Nh=Σ(p+q). The equation has a unique positive root by slopes, and the residual P(p+q) has nonnegative entries off i and vanishes on the support of q. Thus it is polar and orthogonal to the projection. So −x·y≤|Pq|/|Pp|.

Rescale to h=1. Write T=supp q, S the other off-i indices, s=|S|, t=|T|. Since Σ_S p=s+1, s≥1, and t≥1 by the dot bound. Put A=(s+1)/s, B=|Pq|², and V_S,V_T the sums of squared deviations of p from its respective block means. Squaring the residual gives |Pp|²=A+V_S+B. Hence

> B ≥ M²/(1−M²)·(A+V_S) ≥ C(1−E)(A+V_S).

The box maximum of B on [0,1]ᵗ is max_{0≤j≤t} j(N−j)/N by convexity. Dividing by A gives at most C, and at least C(1−E) only for the tabulated balanced split in either order. Thus −x·y≤c for **all** unit directions in a common cone (when −x·y<M this is automatic since M<c). On this split W=|P1_T|²=t(s+1)/N=CA. Restricting one coordinate of T to [0,.9] lowers the box maximum below W(1−E), by checking the corners again. Hence b=mean_T p<.1. Now
B/W=(1−b)²+V_T/W≤1−2b+7b²
since V_T≤t(t−1)b²≤6Wb². On [0,.1] the right side decreases and at .52E it is below 1−E, so b<.52E. Also V_S/A≤E/(1−E).

Let a,f be normalized −P1_S,−P1_T so a·f=−c. Within their plane x has component
(√(1+C) a + b√C f)/√Y, with Y=|Pp|²/A≥Y₀=1+C(1−E).
Its component orthogonal to a in the plane has length ≤c·.52E/√Y₀≤d. Its other components are in the mutually orthogonal spaces of within-block zero-sum deviations; their lengths are at most

> √(E/((1−E)Y₀))≤w on S,  √(6C(.52E)²/Y₀)≤v on T.

Consequently x·a≥√G, G=1−w²−v²−d² (sign positive from the formula), and |x−a|<.07. Apply the same decomposition to y. Its primary block must be T: for noncomplementary primary blocks of balanced sizes among the n indices, the dot of the corresponding normalized vectors is ≥−.6. Indeed for sizes j,k and intersection h it equals (Nh−jk)/√(j(N−j)k(N−k)). The two .07 errors would give negative dot ≤.74<M. Finally both radii exceed ℓR since R²(1+ℓ²+2cℓ)<H².

### Labels and phases

A label is i and an **unordered** split. For n=6 and 8 there are L=N·binom(n,n/2)/2 labels; choose as S the block containing the smallest available index. For n=7 there are L=N·binom(7,3) labels; take S the smaller block. Swap endpoints to match. For each label use the closed enclosure above (radii ≥ℓR, primary projections ≥√G and all three component norm bounds, with roles reversed for the second endpoint). Use closed radius bounds [ℓR,R] in this enclosure. The frames admitting such a pair in X form a compact event by projection from the compact space of frames and pairs with these bounds.

In this label's plane rotate a toward f, fixing the two deviation spaces. Among L+1 right translates of any frame by jδ, 0≤j≤L, at most one can have the event. Indeed (L+1)δ≤2 arccos c. At separation θ∈[δ,Lδ] the earlier first and later second primary vectors have negative dot cos(arccos c−θ)≥c cos δ+√(1−c²) sin δ≥μ. For the actual directions subtract the two in-plane errors, their product and the **swapped** block errors. Their negative dot is ≥μG−2d−d²−2wv>0. Hence the squared cross distance is at least
2R²ℓ²(1+μG−2d−d²−2wv)>1, impossible.

By right invariance of Haar probability, each label event has probability ≤1/(L+1). The union has probability ≤L/(L+1)<1. Thus there is a good frame. Use any tie rule. The exact checks use cos z≥1−z²/2+z⁴/24−z⁶/720 at z=(L+1)δ/2 and the quadratic/cubic lower bounds at δ.

## B. Large radius · paper claim

A single partition depending only on the support works on the **whole outer body** (the minimum ball intersected with all closed unit balls about the support). In particular no pairwise distance condition on the rest of X is used. Each r-range includes both endpoints and ends at Jung. D₀ is a squared-distance bound in a **scaled regular model**, K a permitted dilation. Actual squared part diameters are ≤K²D₀/2<1. Thus even a single bound T=1−10⁻²⁹ on diameter works across both theorems and all three dimensions.

| n | all supports from r | regular N-supports from r | K | D₀ | defect d₀ |
|---|---|---|---|---|---|
| 6 | 77/180 | .412 | 1.05 | 1.81 | .04 |
| 7 | 355/812 | .43 | 1.023 | 1.91 | .02 |
| 8 | 4/9 − 9·10⁻³² | 4/9 − 3·10⁻³⁰ | 1+10⁻²⁹ | 2−10⁻²⁸ | 8·10⁻³⁰ |

The eighth-dimensional interval is tiny. The key distinction from the [unit-simplex argument](../simplex8/proof.md) is a fixed partition even there: the critical ties are resolved by thresholds that do not ask which points of X are present.

### B1. Frame test and reduction

Scale by √2 and write zᵢ=√2 pᵢ for the contacts, qᵢ=Peᵢ, Γ=1+1/N. The frame test requires m=N and an orthonormal identification with the sum-zero space under which, for some 0<a≤1 and e≥0,

> |zᵢ−a qᵢ|≤e for every i, 2−2r+2e≤aKΓ.

Then each scaled point x in the outer body has |x|²≤2r≤1−1/N and 2a xᵢ≥|x|²+2r−2−2e. For y=x/K this gives
2yᵢ ≥ |y|²−Γ since K≥a. Thus y is in the model

> ℳ = { y : Σ yᵢ=0, u=|y|²≤1−1/N, yᵢ≥−b(u) for all i }, b(u)=(Γ−u)/2.

This is the regular outer body at scale √2, since the last inequalities say |y−qᵢ|²≤2. For regular supports take e=0, a=√(2Nr/n). The frame test follows at the stated left endpoints by squaring and hence for larger r.

For the all-support column, the indicated r is strictly above (n−1)/(2n), forcing N support points. Write Δ for the zero-diagonal matrix with Δᵢⱼ=1−|pᵢ−pⱼ|² off the diagonal, d=Σ_{i<j}Δᵢⱼ, g=1−2r. The Gram matrix of z is I+Δ−gJ (all-ones J). Hence

> (I+Δ)λ=g1, λᵢ≤g, Ng−1=Σ_{i<j}Δᵢⱼ(λᵢ+λⱼ).

The all-support column gives g≤(1+d₀)/(N+(N−2)d₀); using λᵢ+λⱼ≥1−(N−2)g yields d≤d₀. In fact **d≤d₀ alone suffices** for N contacts. Then g≤1/(N−2d)≤.15 and g−1/N≤.044d. Since ‖Δ‖≤d by summing single edges, A=√(I+PΔP) on the sum-zero space is positive definite. The vectors A(eᵢ−λ) have the required Gram matrix, so use them as zᵢ. From Pλ=−PΔλ and A−I=(I+A)⁻¹PΔP,

> zᵢ−qᵢ = PΔ(eᵢ+λ)/2 + ((I+A)⁻¹−I/2)PΔ(eᵢ−λ).

Here |eᵢ−λ|²≤1−2(1−d)g+g≤1 by the weight equations. The inverse difference has norm at most 1/(1+√.96)−.5<.006. For the first term an edge not incident to i contributes before halving at most 2g times its weight; for an incident edge the vector per unit weight is s qⱼ+t qᵢ with s=1+λᵢ,t=λⱼ. Its squared norm is ((N−1)(s²+t²)−2st)/N≤s² since (N−1)t≤2s. Thus |zᵢ−qᵢ|≤(.575+.006)d≤.59d. Take a=1,e=.59d: (2−2r+2e)/Γ≤1+1.125d≤K.

### B2. Model diameter bounds

For y,z∈ℳ write u=|y|²,v=|z|²,q=u+v,D=|y−z|². Put

> Xⱼ=yⱼ+b(u), Yⱼ=zⱼ+b(v), B=b(u)b(v), ρ(u)=b(u)+u/(Nb(u)).

These nonnegative coordinates obey ΣX=Nb(u), ΣX²=ρ(u)ΣX, similarly for Y. In particular max X≥ρ(u), and ρ(u)≤1 by convexity and the endpoint values. Let i be the common label, required to be within η of the maximum coordinate at both points. Use η=0 for n=6,7 and η=10⁻⁵ for n=8. Put c̄=.75,.775,.8 respectively (upper bounds on c from A).

1. Adding η qᵢ to both y,z puts them in the same simplex cone and preserves distance. The cone estimate in A gives
   D≤q+2c̄√(uv)+8η+4η²
   by bounding the increased norms by √u+η, √v+η.
2. Write L=ρ(u)−η, L′=ρ(v)−η, positive. Then Xᵢ≥L, Yᵢ≥L′ and
   D=q+2NB−2Σ XⱼYⱼ. Expanding ρ(u)ρ(v) and using
   u b(v)/b(u)+v b(u)/b(v)≥u+v (multiply through and use that b decreases) yields

   > D + 2(Σ XⱼYⱼ−LL′) ≤ (1−2/N)q+2(N−1)B−2uv/(N²B)+4η.

Assume D≥D₀. Then q≤2−2/N<τ, with τ in the table below. The first bound implies q≥τ/(1+c̄), uv≥((τ−q)/(2c̄))². Since B≤Z² with Z=(Γ−q/2)/2, the second gives

> D + 2(Σ XⱼYⱼ−LL′) ≤ F(q)+4η, F(q)=(1−2/N)q+2(N−1)Z²−(τ−q)²/(2c̄²N²Z²).

The exact certificates below check these four one-variable bounds on **closed** intervals [q₀,2−2/N].

| N | τ | q₀ | F strictly below |
|---|---|---|---|
| 7 | 1.81 | 1.034 | 1.81 |
| 8 | 1.91 | 1.076 | 1.91 |
| 9 | 1.9999 | 1.1113 | 1.9998 |
| 9 | 1.9999 | 1.111 | 2.0002 |

Thus for n=6,7, just label by any largest coordinate: D≥D₀ is impossible by the first two rows. For n=8 the last two rows force

> 1.111≤q<1.1113, 0≤Σ XⱼYⱼ−LL′<.000125. (★)

### B3. Where an almost diametral pair must lie (N=9)

From (★) and the lower bound on uv,
|u−v|²≤1.1113²−4((1.9999−1.1113)/1.6)²<.035².
Thus .538≤u,v≤.574. On this interval .49<ρ<.51 and ρ is increasing (derivative −1/2+Γ/(18b²)>0), and 2.4<9b<2.6. Writing M=max X, we have
(M−ρ(u))L′≤(Xᵢ−L)L′≤Σ XⱼYⱼ−LL′,
so 0≤M−ρ(u)<.0003.

Put S={j:Xⱼ≥M/2}. Then

> Σ|Xⱼ−M1_S(j)| ≤ (2/M)ΣXⱼ(M−Xⱼ) = (2/M)·9b(u)(M−ρ(u)) < .0032.

Since .49<M<.511 and 2.4<ΣX<2.6, there are exactly five indices in S, including i. Also |5ρ(u)−9b(u)|<.0032+5·.0003=.0047. This difference vanishes at u=5/9 and its derivative is ≥4.5, so |u−5/9|<.0011. Define θ=3(b(u)−1/9) and w=X/θ. Thus .498<θ<.502,

> .95≤wⱼ≤1.05 on S, K_S:=Σ_{j∉S}wⱼ≤.01. (Patch S)

Similarly z belongs to a patch T, with θ′ and w′. Since Xⱼ,Yⱼ>.48 on their respective high blocks, (★) forbids a second shared index: S∩T={i}.

### B4. Threshold rule on the patches

For each five-subset S and i∈S use numbers t_{Si} with

> |t_{Si}−1|≤4·10⁻⁶, t_{Si}t_{Ti}≥1+10⁻²⁷ if S∩T={i}, Φ(t_S)<0,
>
> Φ(v)=(Σ v−3)²+1−Σ v².

Construction follows below. Outside patches label by a maximum. To detect a patch, require .498<θ<.502 and the inequalities (Patch S); S is then unique. On it choose any i∈S with

> wᵢ ≥ t_{Si}−.7K_S

that has largest wᵢ among eligible indices. This stays within η of the maximum coordinate in y: a missed maximum failed the same test and thresholds differ by at most 8·10⁻⁶.

**Coverage.** With m=1/9−b(u)=−θ/3, the coordinates y+(1/9)1 have sum 1, squared norm 1+2m and equal X+m. Hence Σ X²=1+9m² and ΣX=1−9m, giving Φ(w)=0 on all nine coordinates. Restricting to S gives
Φ(w_S)=−2(Σ_S w−3)K_S−K_S²+Σ_{j∉S}wⱼ²≥−4.51K_S.
If no index were eligible, t_{Sj}>wⱼ+.7K_S for every j∈S. Throughout this coordinatewise increase each partial derivative of Φ on five coordinates is at least 2(4·.95−3)=1.6, giving Φ(t_S)>Φ(w_S)+5.6K_S≥0, a contradiction.

**Separation.** If D≥D₀ for a pair assigned i, B3 puts it in patches S,T intersecting only in i. The product at i is ≥t_{Si}t_{Ti}−.7(1+4·10⁻⁶)(K_S+K_T). All low coordinates of either patch are high in the other, giving at least .95(K_S+K_T) more in the dot product. Thus w·w′≥1+10⁻²⁷. But exactly

> D=2+2θθ′(1−w·w′),

by the distance identity in B2. This gives D<2−10⁻²⁸, a contradiction.

### B5. Constructing the thresholds

Make a graph on the 126 five-subsets of nine indices. For each i∈S the edge labelled i joins S to Sᶜ∪{i}. It is connected: two steps can swap any one element of S for any element outside it. Each incidence is identified with (S,i).

First put an antisymmetric, divergence-free integer flow c on these edges. Send 3 from A={0,1,2,3,4} to B={0,5,6,7,8} on the direct edge. Return 1 along each of three internally disjoint paths. Listed **from A to B** (so the return flows are reversed), for a=1,2,3 and b=a+4 these are

> A, Aᶜ∪{a}, A−a+b, B−b+a, Bᶜ∪{b}, B.

Every consecutive intersection is a singleton. Let cᵢ denote outgoing flow at the vertex in question. Thus rows up to permutation and sign are (3,−1,−1,−1,0) at A,B, (1,−1,0,0,0) internally, or zero. The fourth-order expression
J=(Σ cᵢ²)²/4−Σ cᵢ⁴/2
is −6 at A,B and 0 elsewhere. This strict gain at two vertices is what allows positive margins everywhere.

Define another incidence vector s. Start each entry at 1/210. Add an antisymmetric flow with divergence 3·1_{A,B}−1/21 at each vertex. The sum required is zero, so send the two surpluses along any spanning tree to the deficits. No absolute edge flow exceeds total surplus <6. Hence |sᵢ|<7, opposite s entries sum to 1/105 and 2Σsᵢ+J=−1/21 at each vertex.

For h=10⁻⁶ set

> t_{Si}=1+cᵢh+cᵢ²h²/2+cᵢ³h³/2+(3cᵢ⁴/8+sᵢ)h⁴.

The absolute nonconstant coefficients are bounded by (3,4.5,13.5,38), so |t−1|<4·10⁻⁶. Through degree four the product across an edge is 1+h⁴/105 by antisymmetry of c. Also Φ(1+y)=2Σyᵢ+Σ_{i≠j}yᵢyⱼ on five coordinates. Using Σ cᵢ=0, substitution through degree four gives (2Σsᵢ+J)h⁴=−h⁴/21. The omitted terms per product have absolute sum ≤351h⁵ by multiplying the coefficient bounds. Even 20 such tails cannot cancel the negative term; the edge gain exceeds 10⁻²⁷. This proves all threshold requirements.

Finally undo the factor √2/K. Suprema of pairwise distances still satisfy the stated non-strict bounds, so no closure of the individual colour classes is needed. For bounded nonclosed sets take contacts on the closure and restrict the partition.

## Certificates

- [check.py](check.py): exact rational checks on A (box maxima, both orientations, projection errors, labels, endpoint radii, phase bounds), B1, B3 and B5. In B2 it recursively bisects each closed q interval, substituting the right endpoint in positive q and in τ−q and the left endpoint in Z². This gives an upper bound because τ>q and F increases in Z². Both closed halves must pass. Leaf counts 10, 11, 15, 16.
- [verify.py](verify.py): independently enumerates the blocks, encloses square roots by integer truncation and checks **each** phase difference directly with alternating series. It builds integer thresholds on denominator 840·10²⁴ by a spanning tree and checks the three threshold inequalities directly on every row and every intersecting pair, without relying on the series proof in B5.
- [Envelope.lean](Envelope.lean): independently checks the B1 endpoint arithmetic and four B2 bounds via positivity of 128 c̄² N⁴ Z² times the gap. It uses no subdivision. Only scalar statements, not the underlying geometry, are formalized.
- Negative controls must fail: wrong label count, enlarged small radius, excessive defect, tightened scalar bound, zero or excessive common threshold shift; then deletion, flattening, decrease or increase of a threshold incidence. These refute those checks, not better possible partitions.

Replay from repository root:

```sh
python3 Borsuk/agents/borsukfix678/check.py
python3 Borsuk/agents/borsukfix678/verify.py
lake env lean Borsuk/agents/borsukfix678/Envelope.lean
(cd Borsuk/agents/borsukfix678 && shasum -a 256 -c SHA256SUMS)
```
