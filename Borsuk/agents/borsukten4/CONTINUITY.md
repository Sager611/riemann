# A uniform continuity estimate for the true fan functional

**Claim for review.** For every n≥3, the closed and strict diameter-capture events in a Haar simplex cell differ by a null set. In fact there is a uniform, polynomial estimate over all centred width-one bodies. It yields two-sided convergence from a common support net, independently of any sign conjecture.

Let H be the sum-zero space in ℝⁿ⁺¹, P the orthogonal projection, and G=SO(H), of dimension d=n(n−1)/2. Rotate the body by Q∈G while keeping the fan fixed. Its ith cone has inequalities Xᵢ−Xⱼ≥0. Write x(u), y(u)=x(u)−u for the two support points of a unit-width body K in opposite unit directions, and X,Y for their separately normalized images under Q. Define

    Fᵢ(K,Q)=max_{u∈Sⁿ⁻¹} min_{j≠i} {Xᵢ−Xⱼ, Yᵢ−Yⱼ}.

Closed capture means Fᵢ≥0 and strict capture means Fᵢ>0. Here K has circumcentre 0. Uniformly in K,i and 0<δ<1/2,

    Pr_Q ( |Fᵢ(K,Q)|≤δ ) = Oₙ(rₙ(δ)),                                (1)

where r₃(δ)=√δ, r₄(δ)=δ log(2/δ), and rₙ(δ)=δ for n≥5. No numerical value for the implied constant or practical size for a decision net is claimed.

## 1. Uniform bounds and critical configurations

The two support points are unique and differ by u: their projected distance is 1 and the diameter is 1. The endpoint map is 1-Lipschitz. For e=x(u)−x(v), |e+v|,|e−u|≤1 give |e|²≤e·(u−v). The same holds for y. By Jung's inequality R≤√(n/(2n+2)); all endpoint lengths lie between 1−R and R. Thus the maximum defining Fᵢ is attained and all normalized endpoint maps are uniformly Lipschitz. Their inner product c satisfies c≤−1/n by the cosine rule. If all winner gaps are ≥−δ, then c≥−1+bₙ for some fixed bₙ>0 and sufficiently small δ: otherwise compactness gives antipodal unit vectors in a pointed cone.

Fix a near-winning pair (all gaps ≥−δ), with 0<δ≤τ², τ small. Put A={j:Xᵢ−Xⱼ≥τ} and B={j:Yᵢ−Yⱼ≥τ}. The following dichotomy has constants depending only on n:

- Some j∈A has |Yⱼ−cXⱼ|≥τ, or some j∈B has |Xⱼ−cYⱼ|≥τ; **or**
- (X,Y) lies within Oₙ(τ) of one of finitely many ordered pairs determined solely by n,i.

Indeed, in the second case write α=Xᵢ, β=Yᵢ. These are bounded below (the maximum coordinate of any unit sum-zero vector is ≥1/√(n(n+1))). Up to Oₙ(τ), coordinates on positions outside A∪B are (α,β); common positions are (0,0) since 1−c² is bounded below. On A only they are (β/c,β) and on B only (α,α/c). With p=|A∖B|, q=|B∖A|, k=n+1−|A∪B|≥1, summing gives

    (q+k)α+pβ/c=Oₙ(τ),         (p+k)β+qα/c=Oₙ(τ).

Thus p,q are positive for sufficiently small τ, and c=−√(pq/((p+k)(q+k)))+Oₙ(τ). The two sums determine the ratio β/α to this accuracy, and the unit norm determines the positive scale. There are finitely many patterns. This includes common support positions; an assumption that all stationary pairs are disjoint would not be justified here.

**Probability of the finite-pattern alternative.** Cover u-space by Oₙ(τ⁻⁽ⁿ⁻¹⁾) balls of radius τ. By Lipschitz continuity a witnessing pair is still Oₙ(τ) from the same pattern at a net direction. At each direction the first image is uniform on Sⁿ⁻¹, and conditionally the second is uniform on the sphere of dimension n−2 at cosine c. On the relevant interval its radius is bounded below, so the probability is Oₙ(τⁿ⁻¹ τⁿ⁻²). The union costs Oₙ(τⁿ⁻²). This applies even when the witnessing chord is not a near-winner: the finitely many template cosines are strictly between −1 and 0, so their small tubes also have latitude radius bounded below. For radii bounded away from zero the estimate is trivial. The sphere argument needs n≥3.

## 2. A cone of improving rotations

In the first alternative assume j∈A with |Yⱼ−cXⱼ|≥τ (exchange X,Y otherwise). Use tangent vectors V₀=P_{X⊥}Peᵢ and W₀=P_{Y⊥}Peᵢ. Their effects on the respective winner gaps are 1−α(Xᵢ−Xₗ) and 1−β(Yᵢ−Yₗ), in particular ≥1−τ for every gap below τ. The correction V₁=P_{X⊥}Peⱼ has inner product Yⱼ−cXⱼ with Y. Its effect on an X-gap below τ is exactly −Xⱼ(Xᵢ−Xₗ) since l≠j, of magnitude ≤τ.

For gaps below bτ with 0<b<1/8 and δ≤bτ, the correction has magnitude ≤bτ. Take

    V=τ V₀ + z V₁,   W=τ W₀,
    z=−τ(V₀·Y+X·W₀)/(Yⱼ−cXⱼ).

Then |z|≤2, V·Y+X·W=0, and every gap below bτ improves at speed ≥τ/2. Gaps ≥bτ have uniform slack. The pair (V,W) is the derivative of (X,Y) under some skew operator T with ‖T‖≤Cₙ: on their span send X↦V, Y↦W; the in-span block is skew by the three Gram derivatives, and the off-diagonal block extends by negative transpose. The inverse basis map is bounded since 1−c² is bounded below.

**Uniformity on a pair-space box.** Keep T fixed. The same speed bound with τ/4 in place of τ/2 holds at any other normalized pair within γₙτ, for all gaps now below bτ/2. Indeed the gaps and their first derivatives for this fixed operator are Lipschitz, with constants bounded in terms of n. Choose γₙ small enough that these gaps lay below bτ at the representative and the speed loss is ≤τ/4. The other pair need not have the same dot product or the same active positions.

The path exp(tT)Q has uniformly bounded second derivatives on the endpoint sphere. For every such nearby pair with gaps ≥−δ, and all times

    Cₙ δ/τ ≤ t ≤ cₙ τ,                                               (2)

all its winner gaps are >δ. For small gaps, take cₙ small to retain speed ≥τ/8 and then Cₙ>16. For the other gaps reduce cₙ further using the uniform speed bound. We use (2) only for δ≤c′ₙτ² with c′ₙ small enough both for the estimates and to make the interval nonempty.

## 3. Haar slicing

Let Σ be the finite set of patterns in §1. Split maximizing pairs into dyadic distance annuli [s,2s] around Σ, down to s comparable to Aₙ√δ for a sufficiently large Aₙ. The remaining centre tube costs Oₙ(δ^((n−2)/2)) by §1. In each annulus take τ=c″ₙs with c″ₙ small enough that the finite-pattern alternative in §1 is impossible there. Choose Aₙ only after fixing c″ₙ, so that δ≤c′ₙτ².

Cover the annulus by Oₙ(1) closed balls of diameter γₙτ: at each scale the annulus is inside the union of finitely many balls of radius 2s, and τ/s is fixed. For one covering ball let E be the set of frames with |Fᵢ|≤δ admitting a maximizing pair in the ball and annulus. This is compact by projection of a closed set with compact direction parameter. If nonempty choose one representative pair there. Its T in §2 works for **every** frame in E, even if different diameter directions realize their maxima.

On any flow segment exp(tT)Q, 0≤t≤cₙτ, two times visiting E cannot differ by Cₙδ/τ or more: the witness at the first time forces Fᵢ>δ at the second by (2). Thus the time spent in E is at most Cₙδ/τ. Moreover if such a visit occurs, the **starting frame** has a pair within Oₙ(s) of Σ: transport that visit's witness back by at most Oₙ(τ). By §1 the set of these starting frames has Haar measure Oₙ(s^(n−2)). This estimate needs only some chord, not a maximizing one. Fubini and Haar invariance give

    cₙ τ Pr(E) ≤ (Cₙ δ/τ) Oₙ(s^(n−2)),      Pr(E) = Oₙ(δ s^(n−4)).

Summing over the bounded number of balls per annulus, then over dyadic s, proves (1), including exact ties by passage to the limit. No union bound over an uncountable set of chords is used.

## 4. Consequences for W and finite testing

For width-one bodies K,L at Hausdorff distance η in common centred coordinates, the matched support endpoints differ by ≤√(2η+η²), as in [STABILITY.md](STABILITY.md). Thus |Fᵢ(K,Q)−Fᵢ(L,Q)|=Oₙ(√η), and the measure on which the closed-cell counts differ is Oₙ(rₙ(√η)). Every fixed positive Lipschitz weight of the support tuple has upper and lower bounds on the compact domain. Therefore E[Bw] and the normalized ratio have modulus O(rₙ(√η)) with a constant depending on n and the weight, in particular **O(√η log(2/η)) in dimension four**. The weight mean alone is Lipschitz.

For a chordal δ-net Λ on the direction sphere record X={x(u),y(u):u∈Λ}. Test the lower count by these unit pairs. If Fᵢ exceeds Cₙδ the corresponding net pair still wins. For the upper count test individual diameters in D_X=B(0,R)∩⋂_{x∈X}B(x,1). As in [the outer reduction](../borsukweight4/PROOF.md), h_{D_X}−h_K≤δ²/2 in every direction: a recorded chord has projection length ≥1−δ²/2 in any test direction within δ of its normal. If v,w∈D_X are at distance ≥1, let u=(v−w)/|v−w|. Then u·v≥h_K(u)−δ²/2. Choose p∈K within δ²/2 of v. From |p−(x(u)−u)|≤1 we get |p−x(u)|²≤2δ². Similarly w is O(δ) from y(u). Thus upper capture implies Fᵢ≥−Cₙδ, regardless of cross-compatibility with witnesses for other labels.

The difference in integrated upper and lower counts is Oₙ(rₙ(δ)) uniformly in K, including bounded weights. The additional support-weight error from the net is O(δ²) for fixed Lipschitz weights. Replacing frames by boxes of operator-norm diameter δ with existential upper and universal lower flags leaves the same Oₙ(rₙ(δ)) rate, since all normalized winner gaps are Lipschitz in the frame and the support-weight interval then widens by only O(δ). This gives a rate for the limiting argument but no certified practical mesh size.