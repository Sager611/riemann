# Kupavskii–Polyanskii, arXiv:1402.3694

Source: https://arxiv.org/abs/1402.3694 ; full text: https://arxiv.org/html/1402.3694 (v4, 3 Mar 2016). Quotes below are verbatim (HTML rendering loses some TeX spacing).

## Main statements
- Abstract: “any diameter graph G in the Euclidean space R^d on n vertices may have at most n cliques of size d.” URL above.
- Abstract: “given two unit regular simplices Δ1,Δ2 on d vertices in R^d, either they share d−2 vertices, or there are vertices v1∈Δ1,v2∈Δ2 such that ||v1−v2||>1.” The same holds on a d-sphere of radius >1/√2. URL above.
- Theorem 2: “Given a diameter graph G on n vertices in R^d, the number of d-cliques in G does not exceed n, provided that any two d-cliques share at least d−2 vertices.” (Theorem 1 of Morić–Pach.)
- Theorem 5: “Schur’s conjecture holds 1. In the space R^d, 2. On the sphere S^d_r of radius r>1/√2.”
- Conjecture 6 (Morić–Pach): “Any two unit regular simplices on d vertices in R^d must share at least d−2 vertices, provided the diameter of their union is 1.” The paper says it confirms this and the spherical version.
- Theorem 17: “Given a diameter graph G 1. In the space R^d, d≥3; 2. On the sphere S^d_r of radius r>1/√2, d≥3, any two d-cliques in G must share a vertex.”

## Structural/geometric lemmas (the paper’s numbered statements)
- Definition 1: “A Reuleaux simplex Δ in R^d is a set formed by the intersection of the balls B_i=B^d_1(v_i) of unit radius with centers in v_i, i=1,…,d+1, where v_i’s are the vertices of a unit simplex in R^d.”
- Lemma 15: “the boundary may be split into relatively open connected spherical regions (faces), each of which corresponds to an intersection of several spheres out of S_1,…,S_{d+1}.” The face corresponding to S_{i+1},…,S_{d+1} lies on the sphere centered at the centerpoint of {v_{i+1},…,v_{d+1}}; its flat is perpendicular to the corresponding face flat of the simplex.
- Lemma 16: with Δ a Reuleaux simplex on v_1,…,v_{d+1}, rugby ball Θ on v_1,…,v_d, π their hyperplane, and v_{d+1}∈π^+: “Δ^+:=Δ∩π^+=Θ∩π^+.”
- Lemma 19: “Take a Reuleaux simplex Δ in R^d and the hyperplane π containing the vertices v_1,…,v_d of Δ. Consider the body Δ^+. Suppose v,w∈Δ^+, and suppose that the projection v′ of v on π lies inside the convex hull T of v_1,…,v_d. Then ||v−w||≤1,” with equality only if (1) one of v,w is one of v_1,…,v_d, or (2) w lies in π on the border of the Reuleaux simplex on v_1,…,v_d and v′ lies on ∂T.
- Observation 20: “whenever a point lies in Θ\int B, its projection on π falls inside the convex hull T”; if it lies in Θ\B, the projection falls in int T.
- Observation 25 (spherical): if K_2 lies in the minimal-diameter ball B containing K_1, and their circumscribed balls differ, then the same containment/projection argument forces a common vertex; this is the spherical analogue of the Euclidean circumscribed-ball step.
- Lemma 26: “Consider a unit Reuleaux simplex Δ_π in R^{d−1} (or S^{d−1}_r, r>1/√2) with the set of vertices v_1,…,v_d and two points v′,w∈Δ_π, different from the vertices of Δ_π… Then there exists i so that ρ(v_i,v′)≥ρ(w′,v′), with the equality possible only in case if v′ lies on the boundary of T.”
- Proposition 27: used repeatedly to prove Lemma 26; it moves Y to Y′ on the boundary sphere so distance from X increases strictly unless X is the center. Exact opening setup is not a d-clique-family lemma.

## d−1 / d−2 cases and limits of the paper
- The paper explicitly proves only the dichotomy “share at least d−2 vertices” versus a cross-distance >1 (Conjecture 6 / Abstract). Sharing d−1 vertices is therefore allowed and is a stronger overlap case; no separate numbered theorem treating d−1 was found.
- The proof’s geometric cases split vertices of K_2 by the hyperplane π of K_1: at least two on each side (or all one side), versus exactly one on one side and the rest on the other. In the first case, the minimal enclosing ball argument puts all K_2 vertices on the same circumsphere; Observation 20 then gives projections in T. In the second, perturbation/rotation plus Lemma 19 yields a common vertex.
- For a common d−2 face, the remaining vertices are constrained by unit-distance spheres; in the proof this appears as intersections of the boundary spheres S_i and as Reuleaux-simplex faces, not as a standalone “private vertex” lemma.
- NOT FOUND in this paper: a theorem that all d-cliques contain one common (d−2)-clique; a bound on the union of such a family; “private vertex” lemmas; a full classification of all d-clique families. Theorem 17 only gives pairwise nonempty intersection.

## Follow-up search
- One arXiv search for “diameter graph d-cliques structure Schur Kupavskii Polyanskii” returned the original paper and unrelated papers; no follow-up giving a full structure of all d-cliques was found (NOT FOUND).
