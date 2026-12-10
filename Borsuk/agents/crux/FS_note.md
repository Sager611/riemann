# Theorem FS — normal-cone partitions of constant-width bodies; finitely many singular points; the crux (agent crux)

Status: PROVED — fresh reviewer NO GAPS (review/FS_review_1.md; its elementary extension argument is used below). Novelty review:
not found (closest: Hadwiger 1945/46 smooth bodies; Dekster 1988 blunt bodies, 1993 'belt of regular points'; review/FS_novelty_scout_1.md).
Not crux-specific except the corollary.

## Setting and standard facts
K ⊂ ℝⁿ (n ≥ 2) a body of constant width 1, S = S^{n−1} the unit sphere of directions. Standard facts (e.g. Chakerian–Groemer):
(K1) K is strictly convex, so every u ∈ S has a unique support point x(u) ∈ ∂K; x : S → ∂K is continuous and onto.
(K2) x(u) − x(−u) = u (the two support points in directions ±u are at distance exactly 1 along u).
(K3) For y, y′ ∈ K: |y − y′| = 1 iff y = x(u), y′ = x(−u) with u = y − y′. (If |y − y′| = 1 then K ⊂ B(y′, 1) makes y a
     support point in direction u = y − y′, and y′ one in direction −u; uniqueness by (K1).)
(K4) Cells: N(y) := x⁻¹(y) for y ∈ ∂K (unit outer normals at y) are closed, spherically convex, pairwise disjoint and cover S;
     N(y) is a single point iff y is a smooth boundary point. By (K2, K3): N(y) ∩ (−N(y′)) = {y − y′} if |y − y′| = 1, else ∅.

## Proposition N (exact reformulation)
K is a union of k sets of diameter < 1 iff there are closed C_1..C_k ⊂ S covering S such that every saturation
sat(C_i) := x⁻¹(x(C_i)) (the union of the cells meeting C_i) contains no pair u, −u.
Proof. (⇐) x(C_i) is compact (K1). If y, y′ ∈ x(C_i) with |y − y′| = 1 then by (K3) u := y − y′ ∈ N(y) ⊂ sat(C_i) and
−u ∈ N(y′) ⊂ sat(C_i): excluded. So diam x(C_i) < 1. Fix c ∈ int K; every point of K lies on a segment [c, a], a ∈ ∂K, and
|a − c| < 1 for a ∈ ∂K (|a − c| = 1 would put c on ∂K by (K3)); hence P_i := conv(x(C_i) ∪ {c}) has diameter < 1 and the P_i
cover K (x is onto ∂K). (⇒) Closures of the parts have the same diameters; C_i := x⁻¹(P̄_i) is closed (K1), the C_i cover S,
sat(C_i) ⊂ x⁻¹(P̄_i) = C_i, and u, −u ∈ C_i would give x(u), x(−u) ∈ P̄_i at distance 1 (K2). ∎
No ε-band enters the construction: closedness gives a positive (uncontrolled) margin, so the position-space band barrier (fixed
partitions of the crux body have margin < 2.01 %, certified) is not an obstruction to rules fixed in normal space; the
difficulty moves to big cells.

## Theorem FS (finitely many singular points)
If the set V of non-smooth boundary points of K is finite, then K is a union of n + 1 sets of diameter < 1 iff the diameter
graph G(V) (y ~ y′ iff |y − y′| = 1) is (n + 1)-colourable.
Proof. (⇒) restrict a partition to V. (⇐) Let c : V → {1..n+1} be a proper colouring.
Target cover. Let v_1..v_{n+1} ∈ S be the vertices of a regular simplex centred at 0 (⟨v_i, v_j⟩ = −1/n, Σv_i = 0) and
T_i := {u ∈ S : ⟨u, v_i⟩ ≤ ⟨u, v_j⟩ ∀j}, int T_i = {u ∈ S : ⟨u, v_i⟩ < ⟨u, v_j⟩ ∀j ≠ i}. Then (T1) the T_i are closed and cover S;
(T2) T_i ∩ (−T_i) = ∅ (u, −u ∈ T_i forces ⟨u, v_i − v_j⟩ = 0 for all j, and the v_i − v_j span ℝⁿ); (T3) int T_i ∩ T_j = ∅ for
i ≠ j; (T4) int T_i ∩ (−int T_j) ≠ ∅ for i ≠ j (u = v_j − εv_i, small ε > 0: ⟨u, v_i⟩ = −1/n − ε is the unique minimum and
⟨u, v_j⟩ = 1 + ε/n the unique maximum); (T5) Γ_i := {u ∈ ℝⁿ : ⟨u, v_i⟩ < ⟨u, v_j⟩ ∀j ≠ i} is an open convex cone with 0 ∉ Γ_i
and int T_i = Γ_i ∩ S.
Prescription on A := U ∪ (−U), U := ⋃_{y∈V} N(y). For every diametral pair y ~ y′ in V choose w_{y,y′} ∈ int T_{c(y)} ∩
(−int T_{c(y′)}) (T4; c(y) ≠ c(y′)) with w_{y′,y} := −w_{y,y′}. For y ∈ V the sets N(y) ∩ (−N(y′)), y′ ~ y, are pairwise disjoint
closed subsets of N(y) (K4); set g := w_{y,y′} on N(y) ∩ (−N(y′)) and extend g to N(y) continuously with values in int T_{c(y)}
(Dugundji's extension theorem into the convex set Γ_{c(y)}, then u ↦ u/|u|, T5). The N(y) are disjoint and closed, so g is
continuous on U. Put g(−u) := −g(u) on −U. On U ∩ (−U) = ⋃_{y~y′} N(y) ∩ (−N(y′)) both definitions agree: g(u) = w_{y,y′}
and −g(−u) = −w_{y′,y} = w_{y,y′}. Hence g : A → S is continuous and odd.
Extension (elementary, from the referee). Extend g to a continuous F₀ : S → ℝⁿ (Tietze) and put F(u) := (F₀(u) − F₀(−u))/2:
F is odd and F = g on A, so F ≠ 0 on an invariant open neighbourhood O of A. Take an antipodally invariant triangulation of S
so fine that the closed simplices meeting A and their faces form an invariant subcomplex P with A ⊂ P ⊂ O; put G := F/|F| on P.
Extend G over the remaining simplices one antipodal pair at a time in order of dimension: the boundary of a j-simplex (j ≤ n − 1)
maps to S^{n−1}, and π_{j−1}(S^{n−1}) = 0 for j ≤ n − 1, so the map extends; define it on the opposite simplex by oddness.
This gives a continuous odd G : S → S with G = g on A.
Cover. C_i := G⁻¹(T_i): closed, covering (T1), C_i ∩ (−C_i) = ∅ (T2, G odd). For y ∈ V, G(N(y)) ⊂ int T_{c(y)}, so by (T3)
N(y) ⊂ C_{c(y)} and N(y) ∩ C_j = ∅ for j ≠ c(y). Every other cell is a single point. Hence sat(C_i) = C_i, which has no
antipodal pair, and Proposition N gives the partition. ∎
Remarks. (1) V = ∅ is Hadwiger's theorem for smooth bodies. (2) For k < n + 1 parts the same scheme needs an odd map
S^{n−1} → S^{k−2}, impossible (Borsuk–Ulam), consistent with the Borsuk–Ulam lower bound. (3) No margin is controlled:
the theorem does not pass to limits, and bodies with infinitely many singular points (ridges) are not covered.
(4) Consequence for ℝ⁴: a counterexample to Borsuk among constant-width bodies with finitely many singular points exists iff
some such body has a singular set whose diameter graph is not 5-colourable; finite diameter-1 sets are the whole difficulty.

## Corollary FS-crux (r = 1/3, three contacts)
Let K ⊂ ℝ⁴ have constant width 1, circumball B̄(o, 1/√3), contacts p, q, r forming a unit equilateral triangle centred at o, and
finitely many singular points. Then p, q, r are singular (p − q, p − r ∈ N(p) by K3), V is an admissible finite crux set, and K splits into 5 parts of diameter < 1 whenever G(V) is
5-colourable, in particular (S120_note.md) when V is bulge-free (all points of V project into conv(p, q, r)), when all contact
neighbours in V are shallow (Proposition D3E: bulge excess E < √2), and in general under Lemma X (TRI2; numerically always).
So for constant-width bodies at the three-contact crux, splitting is proved when the singular set is finite and its contact
neighbours are shallow (or bulge-free); with finitely many singular points it reduces exactly to Lemma X (numerical evidence
only); bodies with infinitely many singular points remain open.

## Remark FS′ (clopen pieces; same proof) — not separately refereed
If the closure V̄ of the singular set splits into finitely many relatively clopen pieces V_1..V_m, none containing a diametral pair,
then K splits into n + 1 parts iff the piece graph (V_a ~ V_b iff some y ∈ V_a, y′ ∈ V_b are diametral) is (n + 1)-colourable.
Proof: as for FS with y ↦ V_a: U_a := x⁻¹(V_a) are pairwise disjoint closed sets; on U_a ∩ (−U_b) (closed, pairwise disjoint over b)
put g ≡ w_{a,b} ∈ int T_{c(a)} ∩ (−int T_{c(b)}), w_{b,a} = −w_{a,b}; extend over U_a into int T_{c(a)} (Dugundji); points of V̄ \ V
are smooth and harmless. Limitation at the crux: p, q, r are pairwise diametral, so they must lie in different pieces; a connected
singular set through two contacts (ridges of Reuleaux-polytope-like bodies) is not covered. Handling ridges needs cells that meet
two classes (switch points whose partners avoid both colours), i.e. closed multi-colourings of V̄; open.
