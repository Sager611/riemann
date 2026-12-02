# Infinite singular closures (tree node P2): normal margins, finite reduction, finite diametral cores (agent normal4)

Labels: PROVED (proof here), NUMERICAL. Setting: K ⊂ ℝⁿ (n ≥ 2) of constant width 1, S = S^{n−1}, support map x : S → ∂K,
cells N(y) = x⁻¹(y), facts K1–K4 and Proposition N (crux/FS_note.md), Theorem SR (crux/SR_note.md). V = non-smooth boundary points,
V̄ its closure. ∠ = angle on S. N_t(F) = closed angular t-neighbourhood of F ⊂ S. "K splits" = K is a union of n + 1 sets of
diameter < 1. A class 𝒦 of such bodies is *compact* if it is Hausdorff-closed and lies in a fixed ball (Blaschke); e.g. the crux class
𝒦_Δ(r) = {K ⊂ B̄(0, √r) : Δ ⊂ K} (Δ a fixed contact set, e.g. p_1, p_2, p_3 at r = 1/3) (constant width and both inclusions pass to
limits). α := arccos(2/3) = 48.1897° = 180° − arccos(−2/3); α/2 = 24.0948° = ε* (STRUCTURE.md, Proposition NC).

## Summary
1. **Uniform normal margin (Theorem NM, PROVED).** ε(K) := the best angular separation of a closed (n+1)-tuple fitting the cells of K.
   ε(K) > 0 ⟺ K splits; ε is lower semicontinuous; so on a compact class: all bodies split ⟺ inf ε > 0. Explicitly ε(K) ≥ α − 2ρ_max(K)
   in ℝ⁴ (ρ_max = largest cell circumradius, if < α/2 = 24.09°); smooth bodies have ε ≥ α = 48.19°. Per-body, margin-free arguments (Proposition N
   fittings, SR) therefore settle whole rows: uniformity is automatic. Infinite singular closures need no extra treatment there.
2. **Finite reduction with a normal margin (Theorem NFR, PROVED).** If for some ε, η > 0 every η-saturated finite set X of the row has a
   5-colouring whose classes have ε-separated pessimistic cells L_X(y), the row holds — for all bodies, whatever their singular closures.
   This is the compact bridge for finite results stated in normal space; it never needs a position margin.
3. **Quantitative Proposition N (QN, PROVED):** position margin μ ⟺ fitting of δ-cells (normal images of δ-balls), δ = μ + √(2μ).
4. **Finite diametral core (Corollary SR-E, PROVED):** if only finitely many points of V̄ have a diametral partner in V̄, K splits iff
   their diameter graph is (n+1)-colourable — FS for infinite V̄ (sufficient version with finitely many closed pieces).
5. **NUMERICAL:** the hard finite crux sets have large normal margins: cex4's T*-set (46 points; every colouring has a monochromatic pair
   ≥ 0.9028 apart, position margin ≤ 0.097) has normal margin ≥ 20°; C15* ≥ 25°; tstar15, tstar_s10 ≥ 20° (§7).
6. **Remark E1:** margin-free transfer from finite subsets is impossible even inside V̄ at the crux (§6).

## 1. Three facts
**L1 (support map is 1-Lipschitz) — PROVED.** |x(u) − x(w)| ≤ |u − w| for u, w ∈ S.
Proof. d := x(u) − x(w). x(−u) = x(u) − u ∈ K (K2) and diam K = 1 give |x(w) − x(u) + u| ≤ 1, i.e. |d|² ≤ 2⟨u, d⟩; likewise
|x(u) − x(w) + w| ≤ 1 gives |d|² ≤ −2⟨w, d⟩. Adding: |d|² ≤ ⟨u − w, d⟩ ≤ |u − w||d|. ∎
**L2 (parallel body) — PROVED.** For t ≥ 0: ⋂_{z∈K} B̄(z, 1 + t) = K + tB̄ (B̄ = unit ball).
Proof. ⊇: diam K = 1. ⊆: if |q − z| ≤ 1 + t for all z ∈ K then for each u ∈ S, with z = x(−u): ⟨q, u⟩ ≤ ⟨x(−u), u⟩ + 1 + t =
−h(−u) + 1 + t = h(u) + t (h support function, h(u) + h(−u) = 1), so q ∈ K + tB̄. ∎
**ND (near-diametral pairs are near diametral pairs) — PROVED.** If y, y′ ∈ K, |y − y′| = 1 − μ with 0 ≤ μ < 1, e := (y − y′)/|y − y′|, then
|y − x(e)| ≤ μ + √(2μ) and |y′ − x(−e)| ≤ μ + √(2μ).
Proof. g := h(e) − ⟨y, e⟩ ≥ 0, g′ := h(−e) + ⟨y′, e⟩ ≥ 0, g + g′ = 1 − ⟨y − y′, e⟩ = μ. With x(e) = x(−e) + e (K2):
⟨y − x(−e), e⟩ = h(e) − g + h(−e) = 1 − g, and |y − x(−e)| ≤ 1, so the component s of y − x(−e) orthogonal to e has |s|² ≤ 1 − (1 − g)² ≤ 2g;
y − x(e) = −g e + s gives |y − x(e)| ≤ g + √(2g) ≤ μ + √(2μ). Symmetrically for y′. ∎

## 2. Normal margin
A tuple F = (F_1..F_{n+1}) of closed subsets of S is *ε-separated* if ∠(u, −w) ≥ ε for all u, w ∈ F_k and all k; it *fits* K if
every cell of K lies in some F_k. ε(K) := sup{ε : an ε-separated tuple fits K} (0 if none).
**Lemma CS (cells of nearby bodies) — PROVED.** If K_j → K (Hausdorff), then for every θ > 0 and all large j, every cell of K_j lies in
N_θ(N_K(y)) for some y ∈ ∂K.
Proof. Otherwise, for a subsequence, y_j ∈ ∂K_j with N_{K_j}(y_j) ⊄ N_θ(N_K(y)) for all y. Pass to y_j → y and N_{K_j}(y_j) → C (Hausdorff).
For u = lim u_j ∈ C (u_j ∈ N_{K_j}(y_j)) and z ∈ K, z = lim z_j with z_j ∈ K_j: ⟨z − y, u⟩ = lim⟨z_j − y_j, u_j⟩ ≤ 0. So y ∈ ∂K and
C ⊂ N_K(y); for large j, N_{K_j}(y_j) ⊂ N_θ(C): contradiction. ∎
**Theorem NM — PROVED.** (a) ε(K) > 0 ⟺ K splits. (b) K_j → K ⟹ liminf_j ε(K_j) ≥ ε(K). (c) On a nonempty compact class 𝒦: every K ∈ 𝒦
splits ⟺ inf_{K∈𝒦} ε(K) > 0, and then the infimum is attained. (d) n = 4: ε(K) ≥ α − 2ρ_max(K) when ρ_max(K) < α/2 (ρ_max = sup of the
angular circumradii of the cells); in particular ε(K) ≥ α = 48.1897° for smooth K.
Proof. (a, splits ⇒ ε > 0) Proposition N: closed C_i covering S with sat(C_i) = x⁻¹(x(C_i)) antipodal-free; sat(C_i) is closed (x continuous, x(C_i)
compact), so it is ε_i-separated for some ε_i > 0, and every cell lies in some sat(C_i). (a, ε > 0 ⇒ splits) Given an ε-separated fitting F, the open
angular ε/3-neighbourhoods O_k of F_k are antipodal-free (u, −u ∈ O_k would give a, b ∈ F_k with ∠(a, −b) < 2ε/3) and every cell lies in
some O_k. A_k := {y ∈ ∂K : N(y) ⊂ O_k} is open in ∂K (y ↦ N(y) has closed graph and compact values) and the A_k cover ∂K; take a closed
shrinking B_k ⊂ A_k covering ∂K; C_k := x⁻¹(B_k) are closed, cover S, are saturated and lie in O_k, so sat(C_k) = C_k is antipodal-free:
Proposition N. (b) Let F fit K, ε′-separated, ε′ < ε(K), and θ < ε′/2. By CS, for large j every cell of K_j lies in N_θ(N_K(y)) ⊂ N_θ(F_k)
for some y, k; (N_θ(F_k))_k is (ε′ − 2θ)-separated. (c) ⇐ by (a). ⇒: ε > 0 on 𝒦 by (a); a minimising sequence has a convergent
subsequence in 𝒦 (Blaschke), and (b) bounds the liminf below by ε(limit) > 0; the same argument shows the infimum is attained.
(d) T_1..T_5: closed Voronoi cells of −v_1..−v_5 (regular simplex), diameter arccos(−2/3) = 180° − α, covering S³. A cell of circumradius
ρ has its circumcentre in some T_j, hence lies in N_ρ(T_j); (N_ρ(T_k))_k is (α − 2ρ)-separated. ∎
Remarks. (i) If some K has ε(K) < α, ε is not upper semicontinuous at K: the smooth bodies (1 − t)K + tB̄(0, ½) → K have ε ≥ α. The normal margin sees only
the big cells; the position margin also sees smooth high-curvature regions. (ii) For every K: ε(K) ≥ 2 arcsin(μ(K)/2) ≥ μ(K), μ(K) := 1 −
(best maximal part diameter) (QN(ii) with δ → 0). (iii) Consequence for P2: a proof that every body of a row splits — margin-free, body by
body, e.g. by a Proposition N fitting chosen per body — is a proof of the row; uniform margins follow from (c) (or from the position
compactness principle). Infinite singular closures obstruct only the transfer of *finite-set* results.

## 3. Quantitative Proposition N (δ-cells)
N^δ(y) := x⁻¹(∂K ∩ B̄(y, δ)) (normal image of a δ-ball, closed), y ∈ K.
**Proposition QN — PROVED.** (i) Let F_1..F_{n+1} ⊂ S be closed with F_k ∩ (−F_k) = ∅, and suppose every N^δ(y), y ∈ ∂K, lies in some F_k.
If μ + √(2μ) ≤ δ, then K is a union of n + 1 sets of diameter ≤ max(1 − μ, R_K) (R_K circumradius). (ii) Conversely, if K = P_1 ∪ … ∪ P_{n+1}
with P_k closed, diam P_k ≤ 1 − μ, and 2δ < μ, then F_k := x⁻¹(∂K ∩ N_δ(P_k)) are closed, every N^δ(y) with y ∈ P_k lies in F_k, and
|u + w| ≥ μ − 2δ for all u, w ∈ F_k.
Proof. (i) P_k := {y ∈ ∂K : N^δ(y) ⊂ F_k} cover ∂K. If y, y′ ∈ P_k had |y − y′| > 1 − μ, ND gives |y − x(e)| < δ and |y′ − x(−e)| < δ,
so e ∈ N^δ(y) ⊂ F_k and −e ∈ N^δ(y′) ⊂ F_k: contradiction. So diam P̄_k ≤ 1 − μ; with c the circumcentre, conv(P̄_k ∪ {c}) has diameter
≤ max(1 − μ, R_K) and these sets cover K (every point of K lies on a segment [c, a], a ∈ ∂K). (ii) N^δ(y) ⊂ x⁻¹(∂K ∩ N_δ(P_k)) for y ∈ P_k.
If u, w ∈ F_k, |u + w| < μ − 2δ: by L1, |x(w) − x(−u)| ≤ |w + u|, and |x(u) − x(−u)| = 1 (K2), so |x(u) − x(w)| > 1 − μ + 2δ, while x(u),
x(w) ∈ N_δ(P_k) are within 1 − μ + 2δ: contradiction. ∎

## 4. Finite reduction with a normal margin
Ambient Ω ⊂ ℝⁿ compact (crux: Ω₃ = B̄(0, R) ∩ ⋂_k B̄(p_k, 1)), anchor A ⊂ Ω finite (crux: the contacts); class 𝒦 = {K : A ⊂ K ⊂ Ω}.
For finite X with A ⊂ X ⊂ Ω, diam X ≤ 1: Ω_X := Ω ∩ ⋂_{z∈X} B̄(z, 1), pessimistic cells L_X(y) := {u ∈ S : y − u ∈ Ω_X} (y ∈ X, closed).
X is *η-saturated* if Ω_X ⊂ N_η(X) (Euclidean). Facts: (P1) K ∈ 𝒦, X ⊂ K, y ∈ X ∩ ∂K ⟹ N_K(y) ⊂ L_X(y) (u ∈ N_K(y) ⟹ y − u = x(−u) ∈ K ⊂ Ω_X).
(P2) if X ⊂ K ∈ 𝒦 contains an η/2-net of K then Ω_X ⊂ K + (η/2)B̄ ⊂ N_η(X) (L2: |q − z′| ≤ 1 + η/2 for all z′ ∈ K).
**Hypothesis H(ε, η):** every η-saturated X has a colouring c : X → {1..n+1} with ∠(u, −w) ≥ ε whenever u ∈ L_X(y), w ∈ L_X(y′), c(y) = c(y′).
**Theorem NFR — PROVED.** If H(ε, η) holds for some ε, η > 0, every K ∈ 𝒦 splits (and ε(K) ≥ ε). Only sets X lying in some K ∈ 𝒦
(extendible sets) are used, so H may be restricted to them.
Proof. Fix K. For finite F ⊂ ∂K let 𝒢(F) be the set of ε-separated tuples of closed subsets of S fitting N_K(y) for every y ∈ F.
Nonempty: X := F ∪ A ∪ (finite η/2-net of K) is η-saturated (P2); H gives c, and F_k := ⋃_{c(y)=k} L_X(y) is closed, ε-separated, and
fits N_K(y) ⊂ L_X(y) (P1). Closed: in the compact space 𝒞^{n+1}, 𝒞 = closed subsets of S with the Hausdorff metric (∅ isolated);
ε-separation and "C ⊂ F_k for some k" (C compact) are closed conditions. Directed: 𝒢(F ∪ F′) ⊂ 𝒢(F) ∩ 𝒢(F′). By compactness some F* lies
in every 𝒢(F); it fits every cell of K (F = {y}) and is ε-separated; Theorem NM(a). ∎
Remarks. (i) H(ε, 0⁺) for *all* finite X (pessimistic cells of sparse sets are larger) is a stronger sufficient condition (H′(ε)); §7 tests
it. (ii) Converse: if every body of 𝒦 splits, the position compactness principle gives a uniform μ; for X ⊂ K ∈ 𝒦 η-saturated, every
u ∈ L_X(y) is within 2η (chordal) of a cell N_K(Y) with |Y − y| ≤ δ := η + √(2η) (ND), so QN(ii) gives H(ε, η) on such X with
ε = 2 arcsin((μ − 2δ − 4η)/2) → 2 arcsin(μ/2) as η → 0 (take 2δ + 4η < μ). So, restricted to extendible X, H(ε, η) for some ε, η > 0
is equivalent to the row.
(Every admissible X would be extendible if completions inside Ω existed; not used.) (iii) For a compact row, position (compactness
principle), normal (NFR, extendible sets) and per-body (NM) bridges are all equivalent to the row; they differ in the *room* a finite
certificate has (§7).

## 5. Finite diametral cores
**Corollary SR-E — PROVED.** Let E := {y ∈ V̄ : |y − y′| = 1 for some y′ ∈ V̄}. If E is finite, K splits iff the diameter graph G(E) is
(n+1)-colourable. More generally, if E is the union of finitely many pairwise disjoint closed sets E_1..E_m, none containing a diametral pair,
K splits if the piece graph (E_a ~ E_b iff some pair in E_a × E_b is diametral) is (n+1)-colourable (pieces = points: iff).
Proof. (⇒, E finite) parts of diameter < 1 contain no diametral pair. (⇐) E is closed (the set of diametral pairs in V̄ × V̄ is compact), so finitely many disjoint compact pieces
have positive mutual distances; fix 0 < η < half the least distance between pieces, and a proper colouring c of the piece graph.
A_k := V̄ ∩ ⋃_{c(a)=k} N_η(E_a) for k ≥ 2, A_1 := V̄ ∩ (⋃_{c(a)=1} N_η(E_a) ∪ (ℝⁿ \ ⋃_a N°_η(E_a))). These are closed and cover V̄.
A diametral pair inside some A_k lies in V̄ × V̄, so both points lie in E, in pieces E_a, E_b; a point of E lies in A_k only through its own
piece (η-neighbourhoods of different pieces are disjoint; the last term of A_1 avoids E), so c(a) = c(b) = k, and a ≠ b since pieces have
no internal diametral pairs — contradiction with properness. So the A_k have diameter < 1 (compact, no diametral pair) and Theorem SR applies. ∎
FS (V finite) and FS′ (V̄ itself in clopen pieces) are special cases; V̄ may be infinite and connected — only the diametral core counts.
By Proposition C (STRUCTURE.md) a diametral pair in E with both cells non-singleton meets at extreme points of both cells, aligned (Lemma AC).

## 6. Remark E1 (rotated Reuleaux triangle at the crux) — PROVED
T := Reuleaux triangle in the (t, s)-plane with vertices (R, 0), (−R/2, ±1/2) (R = 1/√3); K_E1 := {(t, w) ∈ ℝ × ℝ³ : (t, |w|) ∈ T}.
K_E1 is convex (T convex and symmetric in s), has support function h(a, bξ) = h_T(a, b) (b ≥ 0, |ξ| = 1) and hence constant width 1;
K_E1 ⊂ B̄(0, R) and contains p_1 = (R, 0) and p_2, p_3 = (−R/2, ±1/2, 0, 0): a crux body. Its cells are the rotations of T's (a normal
(α, β) at (t₀, w₀), w₀ ≠ 0, has β ∥ w₀ by the rotations fixing the axis), so V̄ = V = {p_1} ∪ S, S := {(−R/2, w) : |w| = 1/2}, with
N(p_1) = cap(e₁, 30°) and N(s) = {(−sin φ, cos φ ŵ) : 0 ≤ φ ≤ 60°} at s = (−R/2, w). The unit-distance graph of K_E1 (its diametral pairs)
restricted to any finite subset is 3-colourable: p_1 ~ S and the bottom face; (−R/2, w) ~ (−R/2, −w) on S; a side point has a single
partner on S; so colour p_1 with 3, S with 1/2 along the antipodal matching, the bottom face with 1, side points with 3 (p_1 and an
antipodal pair of S form a triangle). Yet K_E1, like every constant-width body in ℝ⁴, needs 5 parts (Borsuk–Ulam), and V̄ alone needs
exactly 5: the part containing p_1 misses S, and S, a round 2-sphere with diametral antipodes, needs 4 closed parts
(Lusternik–Schnirelmann); {p_1} and the four closed tetrahedral Voronoi regions of S suffice (then SR splits K_E1). So passing to V̄ (Theorem SR)
keeps the topological demand while finite subsets see χ = 3: exact colourability of the unit-distance graphs of finite subsets — of V̄
or of K — does not bound the number of parts; a transfer from finite sets must carry a margin (position or normal). (The ball B̄(0, ½) is the classical example with V̄ = ∅.)
K_E1 is an explicit crux body with a continuum of fat cells (a 2-sphere of 60° arcs, half-length 30°) — a test case for rules (§8).

## 7. Normal margins of the hard finite crux sets — NUMERICAL (xconf.py, xconf_lib.py, validate_x.py)
H′ test: pessimistic cells relative to X itself, all pairs; ε-conflict tested by a superset relaxation (s = 2 sin(ε/2): the partner side
relaxed to Ω_X + sB̄; rows redundant on the circumball caps dropped), so SAT at ε certifies (up to floating point) a colouring with normal
margin ≥ ε; colourability by CaDiCaL. Validation: NNLS-LDP vs SLSQP on 210 random pairs: disagreements only at tangencies (|slack| < 2·10⁻⁹),
which the relaxation counts as edges for every ε > 0.

| set (points) | position: best monochromatic max | normal margin (SAT at / UNSAT at) |
|---|---|---|
| cex4 tstar_r333 (46) | ≥ 0.902793 (certified) | ≥ 20° / 25° |
| cex4 C15* (15) | fat-contact barrier set | ≥ 25° / 30° |
| cex4 tstar15 (15) | T* set | ≥ 20° / 25° |
| cex4 tstar_s10 (39) | T* set | ≥ 20° / 25° |
| cex4 d3b_sub200 (203) | dense-3b subsample | ≥ 20° / 25° |
| cex4 d3b_sub600 (603; 599 active) | dense-3b subsample | ≥ 15° / 20° |
| open3b o3b_fanadv2_092 (315; 59 active) | fan-adversary set | ≥ 20° / 25° |
| open3 lemmaX435 (435) | Lemma X counterexample | ≥ 30° (largest tested) |

("active": points with nonempty pessimistic cell; the others are interior to every completion and impose nothing.) Prediction P-NM
(STATUS.md, 13:17 UTC: H′ at ε = 0 on all, margins ≥ 2°) holds. AWS logs aws/xconf_*.out.
