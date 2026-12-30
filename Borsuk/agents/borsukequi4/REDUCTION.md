# Equal diameter cells: the precise alternative

**Proved here, pending review.** This is a sufficient test for Borsuk, not an equivalence with failure. Assume K is a full-dimensional compact convex set of diameter 1. Completeness is not needed. Take a nonnegative, finite, absolutely continuous measure μ with μ(K)>0. Write m for the number of cells.

### Inputs

[Karasev–Hubard–Aronov, Theorem 1.3](https://arxiv.org/pdf/1306.2741), notation typeset:

> Given an absolutely continuous finite measure μ on Mᵈ(κ), a convex body K ∈ 𝒦ᵈ(κ), a family of d − 1 continuous functionals φ₁, φ₂, …, φ_{d−1} : 𝒦ᵈ(κ) → ℝ, a prime number p, and a positive integer k, there is a partition of K into n = pᵏ convex bodies K₁, K₂ … Kₙ, such that μ(Kᵢ) = μ(K)/n and φⱼ(K₁) = φⱼ(K₂) = … = φⱼ(Kₙ), for all 1 ≤ i ≤ n and 1 ≤ j ≤ d − 1.

Use κ=0. The proof, not just the statement, uses **closed maximum cells of distinct affine functions**, see §3, Definition 3.1 and the proof of 1.3. Write sᵢ(x)=aᵢ·x+bᵢ. Positive equal masses rule out equal slopes. This is a power diagram with sites aᵢ/2 and weights bᵢ+|aᵢ|²/4, clipped to K. No connected-support hypothesis is required here. The proof restricts to the closed locus with all masses equal before extending the functional tests; the clipped cells have interior there, and no continuity at empty cells is needed. Absolute continuity gives continuity of masses by dominated convergence off the null walls. Hausdorff continuity of these nondegenerate intersections follows by approximating boundary points by points satisfying all inequalities strictly. In particular |diam A−diam B|≤2d_H(A,B), even for nonempty degenerate sets. [Hubard–Aronov](https://arxiv.org/pdf/1010.4611) already mention diameter explicitly. Ordinary volume centroids are continuous on convex bodies with interior. Atomic approximations need not give equal closed-cell masses in the limit (Remark 1.2); a shared atom can count in every cell.

[Blagojević–Ziegler, Theorem 1.3](https://arxiv.org/pdf/1202.5504) assumes an absolutely continuous probability with convex support; 1.4 also considers continuous permutation-equivariant tests of entire equal-mass partitions. Its transport parametrization should not be read as uniqueness of power weights on disconnected supports: a wall can slide across a massless gap. The affine-maximum proof above avoids that issue.

[Akopyan–Avvakumov–Karasev, Theorem 7.1](https://arxiv.org/pdf/1804.03057), notation typeset:

> Let d ≥ 2. Assume d − 1 finite nonzero Borel measures μ₁, …, μ_{d−1} with nonnegative density (that is absolutely continuous with respect to the Lebesgue measure) are given in a convex body K ⊂ ℝᵈ and f is a continuous function of a convex body. If m ≥ 2 is an integer then it is possible to partition K into m convex parts V₁, …, Vₘ so that for every i
> μᵢ(V₁) = μᵢ(V₂) = ··· = μᵢ(Vₘ)
> and f(V₁) = f(V₂) = ··· = f(Vₘ).

This permits arbitrary m but only one general functional; all d−1 mass constraints remain available. Hierarchical subdivisions need not form a single power diagram.

### Exact reduction and converse

Fix d=4, m=5, μ and two continuous tests f,g. Normalize μ(K)=1. Let Cᵢ=K∩{sᵢ≥sⱼ for all j}. Define the admissible diagrams by μ(Cᵢ)=1/5, f(Cᵢ) constant and g(Cᵢ) constant. By the theorem some such diagram also has equal diameters.

* If K cannot be split into five sets of diameter <1, **every** equal-diameter admissible diagram has common diameter 1. Otherwise assign each shared point to its least-index cell; each remaining set has diameter <1.
* An admissible diagram with common diameter 1 exists **iff** there are ten not necessarily distinct entries xᵢ⁺,xᵢ⁻∈K and five distinct-slope scores satisfying the three sets of equalities above, |xᵢ⁺−xᵢ⁻|=1, and sᵢ(xᵢᵉ)≥sⱼ(xᵢᵉ) for every i,j and e=±. Compactness gives attainment; the reverse direction follows by containment and diameter ≤1. For a fixed K this is an exact feasibility test, including all boundary ties. Pairwise distances ≤1 alone cannot substitute for membership in K or for the integral conditions.
* With only μ prescribed, **every K** as above has such a maximal diagram, even with one prescribed diametral chord repeated five times; see [fan construction](PROOF.md). In particular existence is not the converse to Borsuk failure. For example a regular fan partitions the 4-ball with strict margin and a planar fan shares a diameter.
* For m=d+1 and d+1 affinely independent sites, all scores tie at a unique apex. Every cell is a translate of a pointed cone. Without independence, all cells are invariant before clipping along the orthogonal complement of the slope differences, but the full tie locus can be empty. Neither full rank nor strict separation follows from the theorem.

In a compact family bounded away from slope coincidences, absence of the bad system gives a strict uniform margin by continuity. In general it gives a strict split separately for each K by the existence theorem; a numerical margin does not automatically pass to degenerating diagrams.