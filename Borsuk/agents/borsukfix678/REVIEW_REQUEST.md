# Review request · small and large radii in dimensions 6–8

Please check the following paper proofs, in particular the **fixed** rule at the critical regular 8-simplex. [PROOF.md](PROOF.md) is the expanded proof with constants and replay instructions. No assumption on which critical points are present is allowed in B. Only the scalar checks so far are certified.

Let X⊂ℝⁿ be compact of diameter 1 and squared circumradius r, centred at 0. Put N=n+1. Claim: N parts of diameter ≤1−10⁻²⁹ in the following closed ranges. A uses a rotation depending on X, with stronger common bound .999999; B works on the entire intersection of the circum-ball and the unit balls about a minimal support.

| n | A: r≤ | B: r≥ | B: regular N-support from |
|---|---|---|---|
| 6 | .286 | 77/180 | .412 |
| 7 | .28182 | 355/812 | .43 |
| 8 | .27783 | 4/9−9·10⁻³² | 4/9−3·10⁻³⁰ |

## Proof A

Use the constants table in [§A](PROOF.md#projection-and-stability) (entries in millionths except n, split and L). P denotes sum-zero projection, cones select any largest coordinate. If two points at distance ≥H=.999999 in one cone have unit directions x,y, then −x·y≥M=H²/(2R²)−1 by maximizing separately in the radii up to the stated R.

In cone i write x=−Pp/|Pp|, p≥0,pᵢ=0. Project Pp onto that cone: it gives −Pq with qᵢ=0,qⱼ=(h−pⱼ)₊ off i, Nh=Σ(p+q). Indeed the equation has a unique positive root by slopes; the residual is polar (nonnegative entries off i) and orthogonal to the projection (zero on supp q). Normalize h=1. Put T=supp q, S the other off-i indices, s=|S|,t=|T|. Then Σ_S p=s+1, so s≥1, and t≥1 by the dot bound. Write A=(s+1)/s, B=|Pq|², V the within-block sum of squared deviations of p, C=⌊n²/4⌋/N, c²=C/(1+C). By projection and residual norms

> M²≤B/(A+V_S+B), so B≥C(1−E)(A+V_S).

On [0,1]ᵗ convexity bounds B by max_{0≤j≤t} j(N−j)/N. This is ≤AC, hence −x·y≤c, also valid for smaller negative dots. Only balanced sizes attain the required lower bound; a cap .9 on any qⱼ in T fails by checking corners again. Thus b=mean_T p<.1. Now |P1_T|²=AC, V_T≤t(t−1)b²≤6ACb², so 1−E≤B/(AC)≤1−2b+7b² forces b<.52E. Also V_S/A≤E/(1−E).

For a,f the unit negative centred indicators of S,T, a·f=−c. Within their plane x has projection (√(1+C)a+b√C f)/√Y where Y=|Pp|²/A≥1+C(1−E). Its in-plane error perpendicular to a is cb/√Y≤d, and its orthogonal within-block errors are √(V_S/(AY))≤w and √(V_T/(AY))≤v. Thus x·a≥√G, G=1−d²−w²−v² and |x−a|<.07. Apply the same to y. Noncomplementary primary blocks have normalized dot ≥−.6 by counting intersections; .14 error cannot reach −M<−.74. Hence y has primary block T. Both radii exceed ℓR since R²(1+ℓ²+2cℓ)<H².

Labels are i and an unordered split, orienting S by smaller size or, for equal sizes, membership of the first available index. Thus L=70,280,315 respectively. For one label rotate a toward f, fixing the deviation spaces. Among L+1 right translates of any frame by jδ (0≤j≤L), two occurrences of the closed endpoint bounds are impossible. Separation θ lies in [δ,2 arccos c−δ]; comparing the earlier first and later second endpoint, the primary negative dot is ≥μ by the angle formula cos(arccos c−θ). Actual negative dot is ≥μG−2d−d²−2wv (swapped deviations). Thus cross distance squared is ≥2R²ℓ²(1+μG−2d−d²−2wv)>1. Compact endpoint enclosures give measurable frame events. Right invariance bounds each by 1/(L+1), leaving a good frame. Assign ties arbitrarily.

## Proof B

Use the table of K,D₀,d₀ in [§B](PROOF.md#b-large-radius--paper-claim). With qᵢ=Peᵢ and Γ=1+1/N, it suffices to have N support points pᵢ satisfying in some frame |√2pᵢ−a qᵢ|≤e, 0<a≤1, 2−2r+2e≤aKΓ. Indeed, for x in the outer body scaled by √2, |x|²≤2r≤1−1/N and 2a xᵢ≥|x|²+2r−2−2e. Thus y=x/K belongs to the sum-zero model with u=|y|²≤1−1/N and yᵢ≥−b(u), b(u)=(Γ−u)/2. Regular supports use a=√(2Nr/n), e=0.

For arbitrary supports, the variance bound r≤(m−1)/(2m) forces m=N in the indicated high ranges. Write Δ for off-diagonal squared-edge deficits with zero diagonal, d their sum over unordered pairs, g=1−2r. The scaled Gram matrix is I+Δ−gJ. Hence barycentrics satisfy (I+Δ)λ=g1, λᵢ≤g, Ng−1=Σ_{i<j}Δᵢⱼ(λᵢ+λⱼ). Since λᵢ+λⱼ≥1−(N−2)g the high range gives d≤d₀. Under that defect bound alone, g≤1/(N−2d)≤.15 and g−1/N≤.044d.

The points A(eᵢ−λ), A=√(I+PΔP) on the sum-zero space, have the same Gram matrix; ‖Δ‖≤d by summing single edges. Their difference from qᵢ is
PΔ(eᵢ+λ)/2+((I+A)⁻¹−I/2)PΔ(eᵢ−λ)
by Pλ=−PΔλ and the square-root identity. The second term has norm ≤.006d by the spectral range and |eᵢ−λ|²≤1−2(1−d)g+g≤1. For the first term before halving, each unit edge contributes norm ≤2g if nonincident or |s qⱼ+t qᵢ|≤s with s=1+λᵢ,t=λⱼ since (N−1)t≤2s. Hence a=1,e=.59d satisfy the test by 1+1.125d≤K.

**Model.** For y,z write v=|z|²,q=u+v,D=|y−z|²,X=y+b(u)1,Y=z+b(v)1,B=b(u)b(v),ρ(u)=b(u)+u/(Nb(u)). We have ΣX²=ρ(u)ΣX, so max X≥ρ(u); ρ≤1 by convexity. Require shared label i within η of both maxima, η=0 for n<8, 10⁻⁵ otherwise. Adding η qᵢ to each puts both in cone i. Thus D≤q+2c̄√(uv)+8η+4η², c̄=.75,.775,.8. Put L=ρ(u)−η,L′=ρ(v)−η. From D=q+2NB−2ΣXY and u b(v)/b(u)+v b(u)/b(v)≥q,

> D+2(ΣXY−LL′)≤(1−2/N)q+2(N−1)B−2uv/(N²B)+4η.

If D≥D₀ then q≥τ/(1+c̄), uv≥((τ−q)/(2c̄))² with τ=1.81,1.91,1.9999. Substituting these bounds and B≤b(q/2)² yields §B2's scalar F(q)+4η. The four certified inequalities there exclude n=6,7 (assign a maximum), and force 1.111≤q<1.1113, ΣXY−LL′<.000125 in n=8.

**Eight.** Thus |u−v|<.035 from uv, .538≤u,v≤.574, .49<ρ<.51 increasing and 2.4<ΣX<2.6. For M=max X we have (M−ρ(u))L′≤ΣXY−LL′ so M−ρ(u)<.0003. Set S={j:Xⱼ≥M/2}. Then Σ|X−M1_S|≤(2/M)ΣX(M−X)<.0032 by the second moment. Thus |S|=5, i∈S, |5ρ(u)−9b(u)|<.0047 and |u−5/9|<.0011 by the derivative ≥4.5. With θ=3(b(u)−1/9), w=X/θ we get .498<θ<.502, .95≤wⱼ≤1.05 on S and K_S=Σ_{j∉S}wⱼ≤.01. Call these conditions patch S. The other point lies in patch T, and no second high coordinate may coincide since ΣXY−LL′<.000125.

On the graph of five-subsets joined when their intersection is a singleton i, construct incidence thresholds t with |t−1|≤4·10⁻⁶, t_{Si}t_{Ti}≥1+10⁻²⁷ and Φ(t_S)<0 for Φ(v)=(Σv−3)²+1−Σv². **Finite certificate:** [verify.py](verify.py) constructs all 630 rational entries on denominator 840·10²⁴, then directly checks the full incidence set, every row and all edge products independently of construction. [§B5](PROOF.md#b5-constructing-the-thresholds) gives the analytic construction via a circulation of three units returned on disjoint paths plus a fourth-order correction distributed along a spanning tree.

Outside patches use a maximum. In patch S choose the largest wᵢ among i∈S with wᵢ≥t_{Si}−.7K_S. This stays within η of the maximum by the threshold spread. Such an i exists: Φ(w)=0 follows from ΣX=1+3θ, ΣX²=1+θ², so Φ(w_S)≥−4.51K_S by removing the low entries. If all five tests failed, raising w_S to t_S increases Φ by more than 5·1.6·.7K_S (partial derivatives ≥1.6), impossible. For a putative bad pair in patches S,T sharing i, the product at i loses at most .7(1+4·10⁻⁶)(K_S+K_T) from the threshold product. All low entries face high ones worth ≥.95(K_S+K_T). Hence w·w′≥1+10⁻²⁷, contradicting D=2+2θθ′(1−w·w′)≥2−10⁻²⁸. This completes the model proof.

Undoing the scaling gives squared part diameters ≤K²D₀/2. All estimates are uniform; restriction from the closure handles nonclosed sets. Intermediate radii outside the additional support tests stay open.
