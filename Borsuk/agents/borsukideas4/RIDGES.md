# 9 · Opposite singular points must be extreme

**Proof for review.** On a diameter xy of a width-one body, set u=x−y. If y has at least two outward unit normals, then u generates an extreme ray of the positive hull of N(x). More strongly, this ray is exposed. Indeed take w∈−N(y) distinct from u. By [the opposite-end inequality](NORMALS.md), each v∈N(x) satisfies

    v·(w−u) ≤ u·(w−u) < 0.

If u=Σλᵢvᵢ with λᵢ≥0 then 1≤Σλᵢ by triangle inequality and Σλᵢ≤1 by the displayed bound. Equality forces all positively weighted vᵢ=u. For exposedness let a=(w−u)−u[u·(w−u)]. Then v·a≤(1−v·u)u·(w−u)<0 for every v≠u, and u·a=0. Thus a singular–singular chord uses exposed rays at both ends.

**Rank-two consequence.** If the span of N(x) is a plane, the positive hull is a pointed planar cone, hence x has at most two singular diameter neighbours. A single exposed ray cannot hit two distinct points. This concerns the *actual* singular set, not its closure.

**Failure at the next rank.** For any r∈(1/4,3/8] take arcs

    A={(cos t,sin t,0,0)/√2 : |t|≤α},
    B={(0,0,cos t,sin t)/√2 : |t|≤α},      sin²α=4r−1.

Every cross distance is one; within each arc all distances are ≤1. The four arc endpoints average to o=(cos α,0,cos α,0)/(2√2); each has squared distance r from o and all intermediate points have smaller distance. Thus this is the minimum ball. Adjoin the concentric radius-(1−√r) ball and take a maximal diameter-one extension; it stays inside the same ball. Each interior point of A has a continuum of singular partners on B, and conversely. Its normal span is exactly three: the directions to B span three dimensions, while the tangent to A is perpendicular to every supporting normal. All the exposed rays persist in one completion.

This refutes bounded degree, bounded clique-cover by matchings, and sparsity even on the mutual exposed-ray graph throughout the live radius range. It does not refute compression by complete bipartite pieces, or show that they require many colours.