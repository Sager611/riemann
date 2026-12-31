# A joint support–diameter test for W

**Reduction proved below, pending review. Uniform sign unproved.** Let K be a body of constant width 1 in ℝ⁴ whose minimum ball is B(0,R) with .314≤R²≤.366. Write h for its homogeneous support function. Let v₁,…,v₅ be the unit vertices of a centred regular simplex, Q Haar in SO(4), pᵢ=Qvᵢ, Cᵢ={x:pᵢ·x≥pⱼ·x for all j}. Define

    S=Σh(pᵢ)−5/2,       m=min h(pᵢ),
    W_c(Q)=clip(exp(20S+40(m−.45)−1), 1/20, 20).

The notation W_c refers to one fixed function of the five support values, not a choice depending on the empirical worst example. Support values are taken at unit vectors, about the circumcentre. B counts closed cells of diameter 1. The target W is E[BW_c]<E[W_c], not merely a low mean on a grid.

### Exact one-cell formula

A width-one body has diameter 1. The supporting points x(u),x(−u) in opposite directions differ by u: their projected distance is 1 and their distance ≤1. Both are unique. Consequently x(u)=∇h(u) for u≠0 of unit length. The map is 1-Lipschitz on the sphere: with d=x(u)−x(v), the inequalities |d+v|,|d−u|≤1 imply |d|²≤d·(u−v).

For a marked cell define its margin

    Fᵢ(Q)=max_{|u|=1} min_{j≠i} [(pᵢ−pⱼ)·x(u) − max(0,(pᵢ−pⱼ)·u)].

The cell captures a diameter iff Fᵢ≥0. Indeed every unit chord has endpoints x(u),x(u)−u, and the same u must work for all four competing labels. The maximization is attained. Thus the exact, sharp inequality sought is

    E[BW_c] = 5 E[ W_c · 1{F₁≥0} ] < E[W_c].                    (1)

Here even permutations act transitively. If (1) holds, a good rotation exists, since B is integer and W_c positive; compactness gives strict part diameters. Conditional on p₁, the other four vertices are −p₁/4+√15 tⱼ/4 for a Haar tetrahedral frame in p₁⊥. In computing (1) the **same frame** enters the chord inequalities 5p₁·x≥√15 tⱼ·x and the four support values. Dropping that dependence loses the relevant information.

### Sharp finite envelope

Record a finite X⊂K including a minimal set of contacts spanning the centre, and for each direction u in a net Λ record both endpoints x(u),x(u)−u. Define

    D_X = B(0,R) ∩ ⋂_{x∈X} B(x,1),     Uᵢ(Q)=1{diam(Cᵢ∩D_X)≥1},     U=Σ Uᵢ.

This is **optimal for one cell given X and R**. Every completion in the outer ball is contained in D_X. Conversely if two points in that intersection are at distance ≥1, move one along the segment to make the distance exactly 1. The resulting pair, X and B(0,1−R) have diameter ≤1. A Euclidean completion stays in the outer ball (compare to the inner ball), has width 1, and retains the centre and the recorded support pairs. Thus this very cell can be bad for some completion. Simultaneous realizability of different bad cells is **not** claimed.

One may further condition on the support points in directions ±pᵢ for this Q. The same test with these ten extra points is then individually sharp even for known W_c. A still tighter simultaneous test maximizes the number of cells having one such chord each with *every* cross-distance ≤1; the completion proof gives exactness again. We use the cheaper separate-cell test, with no invented independence.

For v on the unit sphere put

    l(v)=max(1−R,h_X(v)),    a(v)=min(R,1−h_X(−v)).

Width gives l≤h≤a. If Λ is a δ-net in chordal distance then a−l≤δ²/2: a recorded pair separated in direction u gives width ≥u·v≥1−δ²/2 in direction v. This is quadratic, unlike a generic support Lipschitz bound. Denote by w₋ and w₊ the weights substituting l or a for all five h values. Both coefficients in W_c are nonnegative, so w₋≤W_c≤w₊. For a proposed threshold ρ in (0,1] the sufficient test is

    E[(U−ρ)₊ w₊] < E[(ρ−U)₊ w₋].                                (2)

The positive part uses all possible bad cells while the reward for good frames uses the *smallest* possible weight. It is the strongest scalar bound from just the pointwise intervals B≤U and w₋≤W_c≤w₊, since each integrand is maximized at the stated endpoint. Equivalently, test 5 E[U₁w₊]−ρE[w₊]+ρE[1{U=0}(w₊−w₋)]<0. We test (2) numerically, not a normalized count for one ad hoc completion.

### Why the relaxation can be made lossless in the limit

For any positive continuous symmetric weight increasing in the five support values, the strict universal inequality (1) is equivalent to (2) with ρ=1 on **some** finite net, uniformly over all compatible X consisting of the required unit pairs and contacts. This is a compactness reduction, not a practical size bound.

To see necessity, take nets of mesh tending to zero. If (2) fails on each, choose offending Xₖ and completions Kₖ. By Blaschke selection and compactness of the contact constraints there is a subsequence converging in Hausdorff distance to a width-one K with the same radius restrictions and centre (pass to limits of ≤5 contacts and nonnegative balancing weights). Also D_{Xₖ} converges to K: in every unit direction v its support lies between h_{Kₖ}(v) and aₖ(v) since projection onto v cannot exceed the minimum recorded projection plus 1. Thus the support error is ≤δₖ²/2, and both weight bounds converge uniformly. For fixed Q any diametral witnesses for infinitely many k have a limit in K and the *closed* cone, so limsup Uₖ≤B_K. Reverse Fatou for the uniformly bounded integrands of (2) contradicts (1). Sufficiency was proved above.

One can also replace the integral by a finite upper sum over frame boxes: count any cell possible for **some** Q in each box, with extreme weights on that box. These upper sums need not be nested but the same subsequence proof works as the mesh tends to zero, since witnessing frames then converge to the frame being integrated. For an exact proof one would need a uniform strict sign on the finite test, including all compatible net endpoints, all contact systems and ties. Exponential weights can be bounded by uniform polynomial approximants with directed errors. No such certificate is given here.

### Known barriers

- [Single chords and midpoint caps](../ub/MACHINERY.md): (2) does not sum chord probabilities. It counts a whole cell at most once. The entire landmark set constrains both witnesses in every cell.
- [Capacity / Hopf](../cap2/BARRIER2.md): a packing of chord labels or directions need not fit any width-one support. The relaxed cap fails the four-distance test explicitly; see [method](METHOD.md).
- [Circle blockers and pair tests](../borsukrot4/REVIEW_REQUEST.md): (2) integrates all SO(4), not one torus. It does not choose a fresh landmark set for each phase pair. The individual-cell relaxation *does* allow a different completion per query, so the common dense net and the uniform limiting argument are essential.
- [Support-maximizing failure](../borsukideas4/WEIGHTS.md): the weight is clipped, not concentrated on the best frames. The proof still has to balance bad frames against a positive mass of good ones. The old squared radius .3136 lies just outside this band; the experiment includes it and two variants inside the band.