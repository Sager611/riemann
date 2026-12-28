# Balanced diameters in ℝⁿ

**Lemma.** Let n≥2 and let a compact set X of diameter D>0 be contained in the closed ball B(0,R) with D/2≤R<D. Write s=D/2 and h=√(R²−s²). There is **one** compact convex K of the same diameter between X and that ball such that for every linear two-plane U there are a unit e∈U and a midpoint m∈ℝⁿ with

> m·e=0, ‖m‖≤h, m±se∈K.

This extends the [reviewed four-dimensional argument](../borsuksector4/PROOF.md). The hypothesis R<D holds in particular at the minimum enclosing ball by Jung's bound.

**Proof.** Adjoin B(0,D−R) to X. The distance between two new points is at most 2(D−R)≤D and a mixed distance is at most D. Extend to an inclusion-maximal set K of diameter D by Zorn's lemma: a union of a chain works because any two points in the union already lie together in a member. By maximality K=⋂_{y∈K} B(y,D), hence it is closed, convex and bounded. The adjoined ball implies ‖z‖≤R for every z∈K by using its point farthest from z.

For any unit e let x maximize e·x over K. The active unit vectors w=(x−y)/D with y∈K at distance D form a nonempty compact set: without equality compactness gives uniform slack and x would be interior. They satisfy w·x≥(D²−R²)/(2D)>0. Their positive cone is closed because the convex hull is compact and bounded away from zero. If it did not contain e, separation would give v with v·e>0 and v·w≤0 for every active w. Subtract a sufficiently small positive multiple of x from v. Then v·e stays positive and v·w is uniformly negative. For small t>0, x+tv still lies in every defining ball: the derivative of ‖x+tv−y‖² at zero is uniformly negative near the active centres, with uniform slack on the remaining compact set. This contradicts the support maximum.

Thus e=Σaᵢwᵢ with aᵢ≥0 and Σaᵢ≥1. For z∈K, expanding the ball inequality at each active centre gives 2D wᵢ·(z−x)≤−‖z−x‖². Therefore 2D e·(z−x)≤−‖z−x‖². This gives both uniqueness of x=x(e) and ‖z−(x−De)‖≤D for all z, so x−De∈K. By the diameter bound it is x(−e). Compactness and uniqueness imply continuity of x(e) by passage to subsequences.

Now m(e)=x(e)−se is continuous and even, so m(e)·e is continuous and odd. On the unit circle of any prescribed U it vanishes somewhere. There both endpoints have squared norm ‖m(e)‖²+s²≤R². All choices use the same K. ∎

## Parameters and outer bodies

Take D=1, R=√r. Write M for the number of contacts in a minimal support, W their span of dimension d=M−1, ℓ=n−d. In W⊥ choose up to ℓ−1 balanced diameters successively: after j choices take any plane perpendicular in W⊥ to all previous axes if ℓ−j≥2. The lemma does not promise a zero on a prescribed line. Rotate the chosen axes to the first k coordinate axes in W⊥. Every midpoint has d coordinates along W and k−1 along the other chosen axes. The remaining k vectors in dimension ℓ−k are determined up to orthogonal transformations by their Gram matrix. At maximal rank p=min(k,ℓ−k) this costs kp−p(p−1)/2 parameters, by triangular coordinates with p independent vectors. Lower rank costs no more. Thus the chord cost is

> k(d+k−1)+kp−p(p−1)/2.

Signs and permutations are discrete. For a fixed r the generic support has M(M−1)/2−1 shape parameters: M points on a (d−1)-sphere modulo O(d), i.e. M(d−1)−d(d−1)/2. Positive enclosing weights and strict pair constraints are open. At the row top r=(M−1)/(2M), the variance identity r=Σ_{i<j}λᵢλⱼ‖pᵢ−pⱼ‖² forces the regular unit simplex, so there are none. No r coordinate is counted at a fixed radius.

| ℝ⁵ support | ℓ | k | explicit midpoints after W | chord cost | total at fixed r |
|---|---:|---:|---|---:|---:|
| 3 | 3 | 1 | (0,c,0), c≥0 | 3 | 5; 3 at 1/3 |
| 3 | 3 | 2 | (0,a,b), (c,0,f) | 8 | 10; 8 at 1/3 |
| 4 | 2 | 1 | (0,a), a≥0 | 4 | 9 |
| 5 | 1 | 0 | — | 0 | 9 |

The table shows only transverse coordinates; each midpoint also has its free W component. For k=2 one may still choose signs, but one cannot in general rotate the first transverse midpoint onto a single axis once both chord axes are fixed. See the stronger selection below.

Given contacts pᵢ and endpoints mⱼ±eⱼ/2, let F contain all these sites. Valid data must satisfy

> ‖mⱼ‖²≤r−1/4, ‖mⱼ−pᵢ‖²≤3/4,
>
> ‖mⱼ−mₗ‖²+|mⱼ·eₗ|+|mₗ·eⱼ|≤1/2 (j≠l).

These are exactly the endpoint radius and pairwise diameter conditions, by expanding and maximizing over signs. Conversely, for a valid support and these conditions the finite F has diameter one when a chord is present and lies in the prescribed ball. Completing it preserves the chosen endpoints, so the data really can occur. The contact weights force the centre and radius by averaging squared distances. Each original X in the lemma lies in

> Ω(F)=B(0,√r)∩⋂_{z∈F} B(z,1).

A uniform strict six-part cover of these enlarged bodies would suffice; inability to split one would not refute Borsuk because Ω(F) can have diameter greater than one. These are compact bodies, with no density assumption. The numerical study is separate.

### Why no transverse balanced chord is promised for five contacts

At r=.38 take five regular contacts in a 4-space W and, along the unit normal e, adjoin .55e and −.45e. All squared norms are ≤r, all mixed squared distances are ≤.38+.55²<1, and the new pair has distance 1. Its nonzero midpoint projection .05 cannot be changed in any extension of diameter 1. Indeed any other unit chord parallel to e must have the same extreme projections, and comparing opposite ends forces its orthogonal displacement to vanish. Thus even when a transverse diameter already exists, balancing it may be impossible in dimension one.

## One more constraint for two chords

When dim W⊥=3, one can **choose** the two balanced chords so the first midpoint also satisfies m₁·e₂=0. This is not a rotation of arbitrary chord data. In particular it reduces the free two-chord count by one: **9 at a generic three-contact radius and 7 at r=1/3**.

Orient W⊥, let π be its orthogonal projection, and on its unit sphere set f(e)=e·m(e). Extend f to W⊥ by F(v)=‖v‖ f(v/‖v‖) for v≠0 and F(0)=0. This is continuous, odd and homogeneous. On S² use the map

> e ↦ ( f(e), F(e × πm(e)) ).

Since m is even, both coordinates are continuous and odd. The Borsuk–Ulam theorem gives a common zero e₁. If the cross product is nonzero, its normalization gives e₂ with f(e₂)=0, e₂⊥e₁ and e₂⊥m(e₁). If it vanishes, πm(e₁)=0 by balance, so any balanced e₂ in the orthogonal plane works. The chosen **same completion** therefore realizes the restricted pattern (0,0,b), (c,0,f) after W. This selection requires only the classical S²→ℝ² case: otherwise normalizing an odd map with no zero would give S²→S¹, odd on the equator. Its equatorial degree is odd (lift the angle over half a turn, where the increment is an odd multiple of π); extension over a hemisphere forces degree zero.
