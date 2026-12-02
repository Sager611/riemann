# cex4 — exact barriers for construction classes (n = 4)

Notation: X ⊂ ℝᵈ finite, diam X = 1, G(X) its diameter graph (pairs at distance exactly 1). r = squared radius of the
smallest enclosing ball B(c, √r) of X. Counterexample (d = 4): χ(G(X)) ≥ 6. Inputs marked [lit] are literature.

## B1. Clique–radius lemma
**Lemma C.** If G(X) ⊇ K_k then r ≥ (k − 1)/(2k). For d = 4: K₃ ⇒ r ≥ 1/3, K₄ ⇒ r ≥ 3/8, K₅ ⇒ r = 2/5.
*Proof.* A K_k is a regular (k − 1)-simplex S ⊂ X with unit edges. Its smallest enclosing ball is its circumball:
the circumcentre is the centroid g, which lies in S, and a ball containing S with centre z ≠ g has radius
≥ max_i |s_i − z| > |s_i − g| for some i, because Σ_i (s_i − g) = 0 gives Σ_i |s_i − z|² = Σ_i |s_i − g|² + k|z − g|².
The circumradius² is (k − 1)/(2k). Any ball containing X contains S. K₅: r ≤ 2/5 by Jung's theorem. ∎
**Corollary C′.** r < 1/3 ⇒ G(X) triangle-free; r < 3/8 ⇒ G(X) K₄-free. With [lit] minimum orders (triangle-free
6-chromatic graphs have ≥ 32 vertices, Goedgebeur, arXiv:1707.07581, JGT 93 (2020); K₄-free 6-chromatic graphs have
≥ 16 vertices, F_v(2,2,2,2,2;4) = 16, Lathrop–Radziszowski, JCMCC 78 (2011)): a counterexample with r < 1/3 has ≥ 32
points, with r < 3/8 ≥ 16 points. (With the proved simplex-cone bound r ≥ 3/10 and the K₅ lemma of agent p7cert.)

## B2. Topological homomorphism barrier (L5 of R001, restated for homomorphisms, any d)
**Lemma V (variance).** Let A, B ⊆ X be nonempty with |a − b| = 1 for all a ∈ A, b ∈ B, and p, q probability vectors on
A, B with centroids ā = Σ p_a a, b̄ = Σ q_b b. Then |ā − b̄|² ≥ (Σ p_a² + Σ q_b²)/2 > 0.
*Proof.* 1 = Σ_{a,b} p_a q_b |a − b|² = Σ_a p_a |a − ā|² + Σ_b q_b |b − b̄|² + |ā − b̄|² (expand around ā, b̄).
Σ_a p_a |a − ā|² = ½ Σ_{a,a′} p_a p_{a′} |a − a′|² ≤ ½ (1 − Σ p_a²) since |a − a′| ≤ 1 and diagonal terms vanish;
likewise for B. Rearranging gives the claim. ∎
**Lemma H.** Let Hom(K₂, G) be the poset of pairs (A, B) of nonempty vertex sets with every a ∈ A adjacent to every
b ∈ B (so A ∩ B = ∅), ordered componentwise by inclusion, with the free involution (A, B) ↦ (B, A). For every finite
X ⊂ ℝᵈ of diameter 1 there is a Z₂-map from (the order complex of) Hom(K₂, G(X)) to S^{d−1}. Consequently every graph
H with a homomorphism H → G(X) satisfies ind_{Z₂} Hom(K₂, H) ≤ d − 1.
*Proof.* Send a vertex (A, B) to cent(A) − cent(B) (arithmetic means) and extend affinely over each chain
(A₀, B₀) < … < (A_k, B_k). A point Σ t_i (A_i, B_i) goes to Σ t_i cent(A_i) − Σ t_i cent(B_i) = ā − b̄ with
probability weights p_a = Σ_{i: a ∈ A_i} t_i/|A_i| on A_k and q likewise on B_k (all A_i ⊆ A_k, B_i ⊆ B_k). A_k × B_k
are all diametral pairs, so Lemma V gives ā − b̄ ≠ 0; normalising gives a continuous map to S^{d−1}, and swapping
(A, B) negates the image. A homomorphism f: H → G induces the Z₂-map (A, B) ↦ (f(A), f(B)) (f(A) × f(B) ⊆ E(G) and
f(A) ∩ f(B) = ∅ because G has no loops); composing gives a Z₂-map Hom(K₂, H) → S^{d−1}. ∎
**Consequence.** The Hom-complex lower bound χ(H) ≥ ind Hom(K₂, H) + 2 [lit: Lovász 1978; Matoušek–Ziegler,
Jahresber. DMV 106 (2004); Babson–Kozlov] never exceeds d + 1 on subgraphs, or homomorphic preimages, of diameter graphs
in ℝᵈ. Every graph whose chromatic number is certified this way to be ≥ d + 2 maps into no diameter graph in ℝᵈ:
Kneser KG(m, k) and Schrijver SG(m, k) with m − 2k ≥ d (ind = coind = m − 2k [lit: Lovász 1978, Schrijver 1978]),
generalised Mycielskians obtained from an odd cycle by ≥ d − 1 generalised Mycielski steps [lit: Stiebitz 1985,
coindex +1 per step], Borsuk graphs of S^m, m ≥ d. For d = 4: no 6-chromatic topological graph is a homomorphic
preimage of an ℝ⁴ diameter graph; a counterexample must satisfy χ(G(X)) ≥ ind Hom(K₂, G(X)) + 3.

## B3. Graph-first realisability is trivial in dimension χ − 1
**Lemma T.** Every graph H with χ(H) ≤ d + 1 admits a homomorphism onto a subgraph of K_{d+1} = G(regular unit
d-simplex in ℝᵈ). So the penalty of code/gf_realize.py (coincident vertices allowed) has minimum value 0 in every
dimension d ≥ χ(H) − 1 (attained; a local optimiser need not find it). Conversely, the minimum is 0 in a dimension
d ≤ χ(H) − 2 iff some finite X ⊂ ℝᵈ of diameter 1 receives a homomorphism H → G(X), which then has
χ(G(X)) ≥ χ(H) ≥ d + 2: a Borsuk counterexample in ℝᵈ.
*Proof.* Map each colour class of a proper (d + 1)-colouring to one simplex vertex: edges go to distinct vertices
(distance 1), all pairs to distance ≤ 1. For the converse, the image of a zero-penalty map is such an X (edges at
distance 1, all pairs ≤ 1), and a homomorphism H → G gives χ(G) ≥ χ(H). ∎
**Correction to R069.** The minimal realisation dimension of every graph H is ≤ χ(H) − 1 (Lemma T); it is < χ(H) − 1
only through a Borsuk counterexample in dimension ≤ χ(H) − 2. This is impossible for χ(H) ≤ 5 (Borsuk holds for finite
sets in ℝ² and ℝ³) and happens for some graphs of large χ (finite counterexamples exist in dimension ≥ 64). For Kneser
and Schrijver graphs with χ − 2 = m − 2k ≥ d the failure in dimension d is proved by Lemma H together with the [lit]
index bound ind Hom(K₂, H) ≥ m − 2k = χ(H) − 2 for these graphs (Lovász 1978, Schrijver 1978; equivariant Hom-index formulation: Schultz 2011). So the R069 table
carries no information beyond Lemmas H and T. Also KG(8, 2) (χ = 6) is realisable in ℝ⁵
and ℝ⁶ (gf_realize.py, penalty 6·10⁻¹⁶ and 10⁻¹⁴, 20 starts, this agent), not "only in ℝ⁷".

## B4. Fractional (counting) barrier
**Lemma F.** Let X ⊂ ℝ⁴ (d = 4) and φ = arccos(1 − 1/(2r)) ∈ (π/2, π] (r ∈ [1/4, 2/5]; for r < 1/4 there are no
edges). Then χ_f(G(X)) ≤ 2π/(φ − sin φ). In
particular χ_f(G(X)) ≤ 5 whenever r ≤ r_F := 0.329784… (φ − sin φ = 2π/5, φ = 121.07°).
*Proof.* Put c = 0. For an edge xy with |x| = a, |y| = b ≤ √r: cos∠(x, y) = (a² + b² − 1)/(2ab), increasing in a and
in b on (0, √r] (∂/∂a has the sign of a² − b² + 1 > 0), so cos∠(x, y) ≤ 1 − 1/(2r): ∠(x, y) ≥ φ (and x, y ≠ 0;
the point 0 is isolated since √r < 1). For u ∈ S³ let I(u) = {0} ∩ X ∪ {x ≠ 0 : ∠(x, u) < φ/2}: two of its nonzero
points make an angle < φ, so I(u) is independent. For u uniform on S³, Pr[x ∈ I(u)] = σ(cap of angular radius φ/2) =
(φ − sin φ)/(2π) =: p for every x ≠ 0 (normalised volume of a cap of angular radius β on S³ is (2β − sin 2β)/(2π)).
For every fractional clique w (w ≥ 0, w(I) ≤ 1 for all independent I): Σ_x w(x) ≤ (1/p) E_u[w(I(u))] ≤ 1/p. LP
duality gives χ_f ≤ 1/p. Numerically: r = 0.3: 4.040; 0.32: 4.684; 1/3: 5.115; 3/8: 6.492; 0.384: 6.797. ∎
**Consequence.** For r ≤ r_F every lower bound on χ that is itself ≤ χ_f is ≤ 5: counting bounds Σw / max_I w(I)
(Frankl–Wilson / Kahn–Kalai type) and the Lovász theta bound ϑ(Ḡ) ≤ χ_f. (Not excluded: other SDP hierarchies or
certificates not bounded by χ_f.) With Lemma H: a counterexample with r ∈ [0.3, r_F] has χ ≥ 6 > 5 ≥ χ_f and
χ ≥ ind Hom(K₂, G) + 3, so neither the Hom-complex topological bound nor a fractional/ϑ bound can certify it.

## B6. Vector-colouring barrier (generalises B1)
**Lemma S.** For finite X ⊂ ℝᵈ of diameter 1 with smallest enclosing ball B(c, √r), the vector chromatic number
(Karger–Motwani–Sudan; = Schrijver's ϑ′(Ḡ)) satisfies χ_v(G(X)) ≤ 1/(1 − 2r) ≤ d + 1. In ℝ⁴: χ_v ≤ 2.5 (r = 0.3),
3 (r = 1/3), 4 (r = 3/8), ≈ 4.3103 (r = 0.384), 5 (r = 2/5).
*Proof.* Every point y has |y − c| ≤ √r, so an endpoint x of an edge has |x − c| ≥ 1 − √r > 0; give isolated
vertices any unit vector and put v_x = (x − c)/|x − c| otherwise. By the monotonicity in the proof of B4, an edge xy has
⟨v_x, v_y⟩ ≤ 1 − 1/(2r) = −(1 − 2r)/(2r) = −1/(k − 1) with k = 1/(1 − 2r). Jung: r ≤ d/(2(d + 1)) gives k ≤ d + 1. ∎
**Consequences.** ω(G) ≤ χ_v(G) gives B1 again (K_k needs r ≥ (k − 1)/(2k)). The vector-colouring SDP lower bound never
exceeds d + 1 for diameter graphs in ℝᵈ, and in ℝ⁴ it is < 5 for r < 2/5 and ≤ 4 for r ≤ 3/8.

## B7. Twin lemma (common neighbourhoods) and Mycielskians
**Lemma TW.** For distinct points u ≠ v of X ⊂ ℝ⁴ (diam X = 1), the graph G(X)[N(u) ∩ N(v)] is a straight-line
thrackle: it has at most one cycle, and that cycle is odd. Hence the same holds for H[N_H(u) ∩ N_H(v)] whenever H is
a subgraph of G(X) (injective).
*Proof.* N(u) ∩ N(v) ⊂ S(u, 1) ∩ S(v, 1), a 2-sphere of radius ρ = √(1 − |u − v|²/4) ≥ √3/2 in the bisector
hyperplane. Its points are pairwise ≤ 1 apart, i.e. at angular distance ≤ 2 arcsin(1/(2ρ)) ≤ 2 arcsin(1/√3) < 90° on
that sphere, and their diametral pairs (distance 1) are exactly the edges of G(X) among them. This is the situation of
R001 L2 (there for adjacent u, v, ρ = √3/2): spherical Hopf–Pannwitz (any two diametral arcs of a spherical set of
angular diameter < 90° intersect) and gnomonic projection make the graph a straight-line thrackle, which has at most
one cycle, and an odd one [lit: Woodall 1971; Erdős–Perles]. Subgraphs of such graphs are again such. ∎
**Corollary TW (Mycielski-type constructions).** If the Mycielskian M(G) (or a generalised Mycielskian with base
level G) is a subgraph of G(X), X ⊂ ℝ⁴, then G[N_G(u)] is a thrackle for every u ∈ V(G): u and its shadow u′ are
distinct points with N_G(u) ⊆ N(u) ∩ N(u′). Example: Paley P13 has C₆ neighbourhoods, so M(P13) (27 vertices, K₄-free,
χ = 6, χ_v = 3.643, not topologically 6-chromatic) is not a diameter subgraph in ℝ⁴ (lc_check.py: 13 violations).

## B6′. Rank-4 form of Lemma S
In the proof of B6 the vectors v_x lie in S³. So G(X) maps to S³ with every edge at angle ≥ φ_min(r) =
arccos(1 − 1/(2r)) (≥ 107.58° for r ≤ 0.384, ≥ 109.47° for r ≤ 3/8, ≥ 120° for r ≤ 1/3, ≥ 104.48° always by Jung).
Define φ*₄(H) = sup over maps V(H) → S³ of the minimum edge angle. Then every H ⊆ G(X) (or with a homomorphism
H → G(X)) has φ*₄(H) ≥ φ_min(r(X)). Numerical values (phistar.py, SLSQP, 40 starts; numerical, not certified):

| H | χ | φ*₄ | ⇒ r ≥ | verdict |
|---|---|---|---|---|
| K₅ | 5 | 104.48° | 0.4 | tight (regular simplex) |
| Paley P13 | 5 | 109.06° | 0.3769 | — |
| P17 − v (K₄-free) | 6 | 101.01° | 0.4198 | > 2/5: not in ℝ⁴ (numerical) |
| P17 | 6 | 97.23° | 0.4441 | not in ℝ⁴ (numerical) |
| Hajós(P17 − v, P17 − v) | 6 | 100.08° | 0.4255 | not in ℝ⁴ (numerical) |

The dimension-free SDP (rsdp.py: r_SDP(H), the least squared circumradius of a diameter-1 realisation of H in any
dimension, = (1 − 1/χ_v)/2 in all cases computed) gives weaker bounds: P17 0.3787, P17 − v 0.3751, M(P13) 0.3628,
C₅ ∨ C₅ 0.3882, Hajós(P17 − v, P17 − v) 0.3741, M(K₅) 0.40032 (> 2/5), Hajós(K₆, K₆) 0.40353 (> 2/5).
**Reading (heuristic only).** SLSQP placements give lower estimates of φ*₄; an exclusion needs an upper bound, so the
"⇒ r ≥" column and the verdicts are heuristic evidence for the tested graphs, not proofs, and say nothing about
untested graphs. The tested small dense 6-chromatic graphs could not be spread over S³ with all edges ≥ 104.5° apart.
Graph-first screening of the brief's families: generalised Mycielskians of odd cycles dead (B2, exact); Mycielskians
of graphs with a non-thrackle neighbourhood dead (B7, exact); Hajós(C₅ ∨ C₅, C₅ ∨ C₅) dead (LC1/LC2 violations, exact
via R001 L2/L3 and Kupavskii Thm 1); Paley-type graphs and their Hajós joins not realised numerically (φ*₄ estimates,
penalty ≥ 0.75; heuristic).

## B5. Thin-direction barrier
**Lemma W.** [lit: every set of diameter 1 in ℝ³ splits into 5 parts of diameter ≤ 0.9425, Kupavskii–Raigorodskii,
Math. Notes 87 (2010) 218–229; into 4 parts of diameter ≤ 0.98.] If for some unit v every diametral pair (x, y) of
X ⊂ ℝ⁴ has |⟨x − y, v⟩| < w₀ = √(1 − 0.9425²) ≈ 0.334206, then χ(G(X)) ≤ 5 (with w₀ = √(1 − 0.98²) ≈ 0.198997: ≤ 4).
*Proof.* Project orthogonally to v^⊥ ≅ ℝ³: the image has diameter ≤ 1; colour x by the part of its image in a
5-partition into parts of diameter ≤ 0.9425. A diametral pair has projected distance² = 1 − ⟨x − y, v⟩² > 0.9425². ∎
So the diametral directions of a counterexample meet every closed double cap {u ∈ S³ : |⟨u, v⟩| ≥ w₀} (every line is
within 70.5° of a diametral direction): weak, recorded for completeness.

## Status
Reviewer 1 (2026-12-01, fresh reviewer subagent, full text inline): B1, B2, B5 NO GAPS; B3, B4 gaps in the scope of the
stated consequences (B3: realisation dimension only ≤ χ − 1; B4: only certificates bounded by χ_f), not in the proofs.
Fixed above. Reviewer 2 (re-review of B3, B4): proofs valid; scope fixes requested (B3: high-dimensional counterexamples
realise below χ − 1, and the KG/SG conclusion needs the [lit] index bound; B4: state d = 4). Fixed above.
Reviewer 3 (B3, B4, B6, fresh subagent, full text inline): B3 NO GAPS, B4 NO GAPS, B6 NO GAPS; OVERALL COMPLETE
(polish: Schultz 2011 citation, decimals as approximations — applied).
**Verdict: B1–B6 proved** (B1, B2, B5 by reviewer 1; B3, B4, B6 by reviewer 3). Reviewer 4 (B7, B6′, fresh subagent, full text inline): B7 NO GAPS (Woodall 1971: straight-line thrackles have at most
one cycle, odd); B6′: the exact implication is valid, the "Reading" overstated — restricted above to heuristic evidence.
**Verdict: B7 and the exact part of B6′ proved; φ*₄ values and verdicts numerical/heuristic.**
