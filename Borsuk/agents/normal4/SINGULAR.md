# Infinite singular closures (tree node P2): normal margins, finite reduction, finite diametral cores (agent a research track)

Status: §§1–6 PROVED — fresh reviewers: review_singular_1.md (GAP as written: compactness in NM(c), conditional remark, completion
qualifier, unit-distance convention; all repaired), review_singular_2.md (all theorem proofs stand; Summary item 3 overstated QN — repaired),
review_singular_3.md (UM-NC, Lemma FP, E1 U-fit, K6 bound: COMPLETE, two wording fixes applied), review_singular_4.md (Theorem FPN:
NO GAPS, one remark repaired), review_singular_5.md (Lemma NB: NO GAPS), review_singular_6.md (FPN*: one wording fix).
§7 NUMERICAL.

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
3. **Quantitative Proposition N (QN, PROVED):** fitting of δ-cells (normal images of δ-balls) by an antipodal-free tuple ⟹ position margin μ
   when μ + √(2μ) ≤ δ; position margin μ ⟹ fitting of δ-cells with chordal separation μ − 2δ when 2δ < μ (two different scales; the
   fixed-scale converse is false).
4. **Finite diametral core (Corollary SR-E, PROVED):** if only finitely many points of V̄ have a diametral partner in V̄, K splits iff
   their diameter graph is (n+1)-colourable — FS for infinite V̄ (sufficient version with finitely many closed pieces).
5. **NUMERICAL (§7):** adapted (per-set) colourings have ≈ 45–58° of normal room on every hard set: cex4's T*-set (46 points; every
   colouring has a monochromatic pair ≥ 0.9028 apart, position margin ≤ 0.097) 50.8° (≥ 20° by the sound superset test); C15* 53.6°;
   lemmaX435 ≥ 60°; crux3's Open4 sets 50.8–58.0° (lift_neardeg_0903, position T ≥ 0.90297: 52.9°); saturated completions (η = 0.25–0.12)
   45.2–54.1°; adversary: sparse K6 sets 30.8° (19.47° ≤ ε_K6 proved), saturated adversary ≥ 44.5°.
6. **Remark E1:** margin-free transfer from finite subsets is impossible even inside V̄ at the crux (§6).
7. **Theorems FPN, FPN* (PROVED):** one FIXED colouring of Ω₃ whose monochromatic pairs at distance in [1 − 2 sin(ε/2), 1] have pair-lenses
   ε-far from antipodal settles Open3 at r = 1/3 — the aligned relaxation of crux's Lemma B; both certified band barriers are FPN*-colourable; it is a finite-subset property (de Bruijn–Erdős) and is NOT blocked by the certified band barrier (§8);
   but on the circumsphere it is a thin-band fixed-rule problem at the 120° diametral angle (open even for adapted colourings): a sharper
   fixed-rule criterion, not an easy route.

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
Remarks. (i) In ℝ⁴: if some K has ε(K) < α, ε is not upper semicontinuous at K: the smooth bodies (1 − t)K + tB̄(0, ½) → K have ε ≥ α. The normal margin sees only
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

**Corollary UM-NC (uniform position margin away from fat δ-cells) — PROVED.** Crux, r = 1/3. For every τ ∈ (0°, 24°) there are δ, μ > 0
(μ + √(2μ) = δ, any δ > 0) such that every crux body K each of whose δ-cells N^δ(y) (y ∈ ∂K) has angular circumradius ≤ α/2 − τ or lies in
cap(p̂_k, 65.9° − τ) for some contact k is a union of 5 sets of diameter ≤ max(1 − μ, R).
Proof. F_k := N_{α/2−τ}(T_k) ∪ cap(p̂_k, 65.9° − τ) (k ≤ 3), F_k := N_{α/2−τ}(T_k) (k = 4, 5), with the simplex of Proposition NC
(STRUCTURE.md): closed, and antipodal-free by NC (ε = α/2 − τ < ε*, β = 65.9° − τ < 90° − ε). A δ-cell of circumradius ≤ α/2 − τ lies in
N_{α/2−τ}(T_j) for the T_j containing its circumcentre. QN(i). ∎
So a uniform position margin can fail only through bodies with fat δ-cells (normal images of δ-balls of circumradius ≥ α/2 − τ) outside the
contact caps — near-singular regions; the smooth part never obstructs.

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
Proof. (⇒, E finite) parts of diameter < 1 contain no diametral pair. (⇐) If E = ∅, A_1 := V̄ has no diametral pair. Otherwise E is closed (the set of diametral pairs in V̄ × V̄ is compact), so finitely many disjoint compact pieces
have positive mutual distances; fix 0 < η < half the least distance between pieces, and a proper colouring c of the piece graph.
A_k := V̄ ∩ ⋃_{c(a)=k} N_η(E_a) for k ≥ 2, A_1 := V̄ ∩ (⋃_{c(a)=1} N_η(E_a) ∪ (ℝⁿ \ ⋃_a N°_η(E_a))). These are closed and cover V̄.
A diametral pair inside some A_k lies in V̄ × V̄, so both points lie in E, in pieces E_a, E_b; a point of E lies in A_k only through its own
piece (η-neighbourhoods of different pieces are disjoint; the last term of A_1 avoids E), so c(a) = c(b) = k, and a ≠ b since pieces have
no internal diametral pairs — contradiction with properness. So the A_k have diameter < 1 (compact, no diametral pair) and Theorem SR applies. ∎
FS (V finite) and the sufficient direction of FS′ (V̄ itself in clopen pieces) are special cases; V̄ may be infinite and connected — only the diametral core counts.
By Proposition C (STRUCTURE.md) a diametral pair in E with both cells non-singleton meets at extreme points of both cells, aligned (Lemma AC).

**Lemma FP (fatness packing for full-dimensional cells) — PROVED.** For K of constant width 1 in ℝⁿ, the cells with nonempty interior
satisfy Σ_y σ(N(y)) ≤ σ(S^{n−1})/2 (σ = spherical measure; π² in ℝ⁴).
Proof. If u ∈ int N(y), u is a relative-interior point of geodesic arcs in N(y), so by Proposition C the partner z = y − u = x(−u) is smooth.
Hence for distinct such y, y′: int N(y) ∩ −int N(y′) = ∅ (u in both would make y′ = x(−u) the smooth partner of y), int N(y) ∩ int N(y′) = ∅
(K4), and int N(y) ∩ −int N(y) = ∅ (N(y) ∩ (−N(y)) = ∅ by K4, since |y − y| = 0 ≠ 1). So the sets ±int N(y) are pairwise disjoint; cell boundaries are null. ∎ At the crux (cells in caps of radius ≤ 30°, σ = 0.569 each in S³)
at most 17 cells can be full 30°-caps. Lower-dimensional fat cells (arcs, flat discs) have no such bound: K_E1 has a 2-sphere of 60° arcs.

**Lemma NB (uniform fat-cell content) — PROVED (standard geometric measure theory).** Let K ⊂ ℝⁿ have constant width 1 and circumradius
R, N(K) := {(y, u) : y ∈ ∂K, u ∈ N(y)} (normal bundle). Then H^{n−1}(N(K)) ≤ 5^{(n−1)/2} H^{n−1}(S^{n−1}(R + 1)), and for 0 ≤ k ≤ n − 1, ℓ > 0:
H^{n−1−k}({y : H^k(N(y)) ≥ ℓ}) ≤ (ω_k ω_{n−1−k}/ω_{n−1}) H^{n−1}(N(K))/ℓ (outer measures; ω_j = volume of the unit j-ball).
Proof. (y, u) ↦ y + u maps N(K) bijectively onto ∂(K + B̄); it is √2-Lipschitz and its inverse q ↦ (π_K(q), q − π_K(q)) is √5-Lipschitz
(nearest-point map 1-Lipschitz), and H^{n−1}(∂(K + B̄)) ≤ H^{n−1}(S^{n−1}(R + 1)) (K + B̄ ⊂ B̄(o, R + 1), monotonicity of surface area of
convex bodies). Eilenberg's inequality for the 1-Lipschitz projection (y, u) ↦ y, then Chebyshev. ∎
In ℝ⁴ at the crux (R = 1/√3): H²{y : N(y) ⊇ an arc of length ≥ ℓ} ≤ 1.3·10³/ℓ, H¹{y : area N(y) ≥ a} ≤ C/a, and Lemma FP for 3-dim cells — for
EVERY body (the uniformity a bad-rotation-measure argument needs). Not enough alone: the bad sets of nearby fat cells can still differ
(cells may twist), and many short ridges carrying fat arcs have small total area.

## 6. Remark E1 (rotated Reuleaux triangle at the crux) — PROVED
T := Reuleaux triangle in the (t, s)-plane with vertices (R, 0), (−R/2, ±1/2) (R = 1/√3); K_E1 := {(t, w) ∈ ℝ × ℝ³ : (t, |w|) ∈ T}.
K_E1 is convex (T convex and symmetric in s), has support function h(a, bξ) = h_T(a, b) (b ≥ 0, |ξ| = 1) and hence constant width 1;
K_E1 ⊂ B̄(0, R) and contains p_1 = (R, 0) and p_2, p_3 = (−R/2, ±1/2, 0, 0): a crux body. Its cells are the rotations of T's (a normal
(α, β) at (t₀, w₀), w₀ ≠ 0, has β ∥ w₀ by the rotations fixing the axis), so V̄ = V = {p_1} ∪ S, S := {(−R/2, w) : |w| = 1/2}, with
N(p_1) = cap(e₁, 30°) and N(s) = {(−sin φ, cos φ ŵ) : 0 ≤ φ ≤ 60°} at s = (−R/2, w). The unit-distance graph of K_E1 (its diametral pairs)
restricted to any finite subset is 3-colourable: p_1 ~ S and the bottom face; (−R/2, w) ~ (−R/2, −w) on S; a side point has a single
partner on S; so colour p_1 with 3, S with 1/2 along the antipodal matching, the bottom face with 1, side points with 3 (p_1 and an
antipodal pair of S form a triangle). Yet K_E1, like every constant-width body in ℝ⁴, needs at least 5 parts (Borsuk–Ulam), and V̄ alone needs
exactly 5: the part containing p_1 misses S, and S, a round 2-sphere with diametral antipodes, needs 4 closed parts
(Lusternik–Schnirelmann); {p_1} and the four closed tetrahedral Voronoi regions of S suffice (then SR splits K_E1). So passing to V̄ (Theorem SR)
keeps the topological demand while finite subsets see χ = 3: exact colourability of the unit-distance graphs of finite subsets — of V̄
or of K — does not bound the number of parts (E1 refutes transfer with the same colour count, 3 versus 5; it does not
refute a criterion specifically at five colours); a transfer from finite sets must carry a margin (position or normal). (The ball B̄(0, ½) is the classical example with V̄ = ∅.)
K_E1 is an explicit crux body with a continuum of fat cells (a 2-sphere of 60° arcs, half-length 30°) — a test case for rules. It is fitted by
the U-rule (U_RULE.md) at the rotation with −Qv₅ = e₁ (the bisecting hyperplanes ⟨x, Q(v_i − v_j)⟩ = 0, i, j ≤ 4, contain e₁, so along each arc the first four
scores keep their order and their maximum beats the fifth: each arc lies in one closed QT_i ⊂ U_i(Q); cap(e₁, 30°) ⊂ QT_5), and —
NUMERICAL (e1_urule.py: 400 Haar rotations, 400 arcs × 13 points, cap sampled) — by 84 % of all rotations: a 2-parameter family of maximal fat
arcs costs only ≈ 16 % bad rotations. A 163-point net of K_E1 has normal margin 55.83° (§7).

## 7. Normal margins of the hard finite crux sets — NUMERICAL (xconf.py, xang.py, xconf_lib.py, validate_x.py, validate_ang.py)
H′ test: pessimistic cells relative to X itself, all pairs. Two computations. (A) Sound superset test (xconf.py): ε-conflict ⟹ the system
{y − u ∈ Ω_X, y′ + u ∈ Ω_X + sB̄}, s = 2 sin(ε/2), has a point of norm ≤ 1 (LDP by NNLS; rows redundant on the circumball caps dropped);
SAT at ε certifies (in floating point) a colouring with normal margin ≥ ε. Very loose for large ε (s ≈ 0.4 at 25°). (B) Angles (xang.py):
θ_ij = min ∠(u, −w), u ∈ L_X(y_i), w ∈ L_X(y_j), by SLSQP from 3 starts (cells are spherically convex, inside 30° caps); margin = largest ε
with {θ < ε} 5-colourable. Validation: (A) vs SLSQP feasibility on 210 random pairs: disagreements only at tangencies (|slack| < 2·10⁻⁹);
(B) vs brute-force sampling (2,500 points per cell) on 80 pairs: one SLSQP miss of 1.9° on a pair at 97° (far from any threshold), none
below 90°. Contacts pre-coloured 1, 2, 3.

| set (points; active) | position (best colouring's max monochromatic distance) | (A) SAT / UNSAT | (B) margin |
|---|---|---|---|
| cex4 tstar_r333 (46; 46) | ≥ 0.902793 (certified) | ≥ 20° / 25° | 50.8° |
| cex4 tstar_s10 (39; 38) | T* set | ≥ 20° / 25° | 49.7° |
| cex4 tstar15 (15; 15) | T* ≥ 0.87208 (certified) | ≥ 20° / 25° | 44.6° |
| cex4 C15* (15; 15) | fat-contact barrier set | ≥ 25° / 30° | 53.6° |
| cex4 d3b_sub200 (203; 203) | dense-3b subsample | ≥ 20° / 25° | 56.9° |
| cex4 d3b_sub600 (603; 599) | dense-3b subsample | ≥ 15° / 20° | (running) |
| open3b o3b_fanadv2_092 (315; 59) | fan-adversary set | ≥ 20° / 25° | 56.8° |
| open3 lemmaX435 (435; 435) | Lemma X counterexample | ≥ 30° (largest tested) | (running) |

("active": nonempty pessimistic cell; the other points are interior to every completion and impose nothing.) Prediction P-NM ([local file],
13:17 UTC: 5-colourable at ε = 0 on all, margins ≥ 2°) holds. remote logs aws/xconf_*.out, aws/xang_*.out.
Reading: the sets that pin position margins at ≤ 0.097 (T* ≥ 0.9028: some monochromatic pair is ≥ 0.9028 apart in every colouring) have
normal margins ≈ 45–57°: their near-diametral monochromatic pairs have pessimistic cells far from antipodal. By NFR, a uniform normal margin
for finite crux sets (Conjecture NM3 below) implies Open3; the normal formulation has far more room than the position one.
Three equivalent bridges for a compact row (tradeoffs):

| bridge | finite / per-body object | margin | value on the hard sets | what a proof needs |
|---|---|---|---|---|
| position (compactness principle) | all finite crux sets | distance T < 1 | T ≥ 0.9028 forced (margin ≤ 0.097) | one rule with uniform T (CF claims 0.95) |
| normal (NFR, this file) | finite crux sets, pessimistic cells | angle ε > 0 | ≈ 45–57° (adversary: see STATUS) | a colouring per set with uniform ε; no rule known |
| per body (NM) | every body | none | — | a splitting of each body (e.g. a Proposition N fitting per body) |

**Adversary (xadv.py; P-NM2, [local file] 13:38 UTC: margin stays ≥ 30°).** 11 remote chains (add / delete / move moves, random and
partner-face candidates, SLSQP-verified edges). Sparse sets win: the lowest margins are 6-point sets (3 contacts + 3 points) whose 15 pairs
all conflict below the margin — K6 configurations: 30.79° (s32), 31.01° (s23, 7 points), 31.29° (s21), 31.67° (s31). Chains from the T* sets
or with many points stay at 41.8–46.8°. P-NM2 holds (barely). A K6 needs pessimistic cells far larger than any body's cells (only 6 points
cut Ω_X): for ε < 19.47° the ε-conflict graph of any finite crux set has clique number ≤ 5 — PROVED: an ε-conflict (u ∈ L_X(y), w ∈ L_X(y′),
∠(u, −w) ≤ ε, y − u, y′ − w ∈ B̄(0, R)) forces |y − y′| ≥ |u − w| − 2R = 2cos(ε/2) − 2R, which exceeds √2·R when cos(ε/2) > R(2 + √2)/2,
i.e. ε < 19.47°; then ⟨y, y′⟩ < 0 for every edge (|y|, |y′| ≤ R), and six vectors in ℝ⁴ cannot have pairwise negative inner products
(reviewer 3). So 19.47° ≤ ε_K6 ≤ 30.8° (adversary); ε_K6 caps any ε₀ in NM3 over all finite sets.
**Saturation reverses it.** saturate.py adds, one at a time, the sampled point of Ω_X farthest from X (diameter stays ≤ 1) until Ω_X lies
in the η-neighbourhood of X. The 6-point K6 set (30.80°) completed to η = 0.25 (84 points, 54 active) has margin 48.96°. A 163-point net of
the body K_E1 (§6) has margin 55.83°. So for NFR the relevant statement is the saturated one:
Saturated completions (remote sat1, saturate.py + xang.py with sampled-cell screening; aws/sat_*):

| start set (margin) | η = 0.25: points (active), margin | η = 0.18: points (active), margin |
|---|---|---|
| K6 s32 (30.80°) | 84 (54), 48.96° | 262 (127), 49.55° |
| K6 s21 (31.29°) | 89 (59), 48.92° | 266 (139), 50.73° |
| K6 s31 (31.67°) | 83 (53), 51.00° | 266 (122), 53.40° |
| s23, 7 points (31.01°) | 85 (55), 49.56° | 253 (126), 49.92° |
| s22, 7 points (35.11°) | 88 (58), 54.08° | 250 (116), 54.07° |
| tstar15 (44.60°) | 80 (44), 45.25° | 249 (103), 45.25° |
| tstar_r333 (50.78°) | 103 (52), 50.78° | 256 (72), 50.78° |
| C15* (53.59°) | 83 (20), 53.59° | 243 (40), 53.59° |

**Conjecture NM3_sat(ε₀, η₀):** every η₀-saturated finite crux set has a 5-colouring whose classes have ε₀-separated pessimistic cells.
For any ε₀, η₀ > 0 it implies Open3 at r = 1/3 (Theorem NFR). NUMERICAL: every saturated set tested has margin ≥ 45.2°; the sparse K6
lows (≈ 31°) disappear on saturation (+18–22°). Dense trend (tstar15 completions): η = 0.25 / 0.18 / 0.12 / 0.09 → 45.25° / 45.25° / 46.58° (996 points, 227 active) / 47.58° (2,919 points,
426 active): the margin rises toward α = 48.19° as the set approaches a body. K6-start completions: η = 0.25 / 0.18 / 0.12 / 0.09 →
48.96° / 49.55° / 52.17° / 52.21° (3,020 points, 583 active); E1 nets: 163 points 55.83°, 643 points (483 active) 55.87°. Caveat: at η = 0.25–0.18 the active cells (44–139) leave most of S³ uncovered, so these
margins exceed the smooth-body value α = 48.19° of the simplex tuple; as η → 0 the cells of nets of a body K tend to cover S³ and the margin
tends to ε(K) (≤ the best separation of a closed 5-cover of S³). The dense limit is the real test (runs at η = 0.12 and denser nets: STATUS).
**Conjecture NM3(ε₀) (open; for any ε₀ > 0 it implies Open3 at r = 1/3 by NFR):** every finite crux set has a 5-colouring whose classes have pessimistic cells
pairwise ≥ ε₀ from antipodal (tested at ε₀ = 30°). Adversary test (xadv.py; add/delete/move moves, SLSQP-verified edges): see [local file] (prediction P-NM2).

## 8. Fixed position rules with a normal margin (Theorem FPN)
Class 𝒦 = {K : A ⊂ K ⊂ Ω} as in §4 (crux: Ω = Ω₃, A = contacts; frame variant: Ω₃^fr). Pair-lens: L_z(y) := {u ∈ S³ : y − u ∈ Ω ∩ B̄(z, 1)}
(y, z ∈ Ω; L_y(y) = the lens L(y)). Graph G_ε on the points of Ω: y ~ z iff |y − z| ≤ 1 and ∠(u, −w) < ε for some u ∈ L_z(y), w ∈ L_y(z).
**Theorem FPN — PROVED.** Crux (cells and lenses inside caps of radius 30°), 0 < ε ≤ 120°. If G_ε has a proper 5-colouring c : Ω → {1..5}
(any function), every K ∈ 𝒦 splits and ε(K) ≥ ε. By de Bruijn–Erdős, G_ε has a proper 5-colouring iff every finite subgraph has one.
Proof. Let K ∈ 𝒦, y, z ∈ ∂K. u ∈ N_K(y) ⟹ y − u = x(−u) ∈ K ⊂ Ω ∩ B̄(z, 1) (z ∈ K, diam K = 1), so N_K(y) ⊂ L_z(y). Put
F_k := closure of ⋃{N_K(y) : y ∈ ∂K, c(y) = k}. If c(y) = c(z), y ≠ z, then |y − z| ≤ 1 and y ≁ z, so ∠(u, −w) ≥ ε for u ∈ N_K(y),
w ∈ N_K(z); for y = z, ∠(u, −w) ≥ 120° (one 30°-cap). Limits keep ∠ ≥ ε, so (F_k) is ε-separated, and it fits K (N_K(y) ⊂ F_{c(y)}).
Theorem NM(a). ∎
So Open3 at r = 1/3 follows from: some ε > 0 such that every FINITE point set of Ω₃ (no diameter condition) has a 5-colouring with no
monochromatic G_ε-edge — a finite, falsifiable criterion for a FIXED rule; an explicit rule (e.g. read off from the colourings) could be
certified by interval arithmetic over pairs of boxes of Ω₃ × Ω₃.
Relation to the known barriers. (i) Fixed normal families (FIXED_FAMILY.md, Cor. 4: ⟹ β₅(Ω₃′) < 1) must separate the lenses L(y), L(z) of
ALL same-coloured pairs, also at distance > 1 and without the mutual balls; G_ε drops both — one position rule, per-body normal classes.
(ii) The band barrier (cex4, certified: no fixed position rule has position margin ≥ 5 %) forbids every monochromatic pair at distance in
[0.95, 1]; G_ε forbids only those whose pair-lenses are nearly antipodal. (iii) Caveat: for points y, z at depth ≥ μ inside Ω with 1 − μ ≤ |y − z| ≤ 1,
u = (y − z)/|y − z| gives an exact conflict (y − u and z + u lie within 1 − |y − z| ≤ μ of z and y), an edge of every G_ε (ε > 0); so deep
in Ω every G_ε contains a band graph [1 − μ, 1]; G_ε is sparser only near ∂Ω (circumsphere, contact spheres), where far pairs concentrate.
Review: review_singular_4.md (FPN NO GAPS; (iii) repaired; at r = 1/3 one reference triangle suffices, all of Ω₃ is coloured).
**Theorem FPN* (refinement) — PROVED.** In Theorem FPN it suffices that c is proper on G*_ε := {y ~ z in G_ε : |y − z| ≥ 1 − 2 sin(ε/2)}.
Proof. If u ∈ N_K(y), w ∈ N_K(z), ∠(u, −w) < ε, then |u + w| < 2 sin(ε/2) and, by L1, |y − z + w| = |x(u) − x(−w)| ≤ |u + w|, so
|y − z| ≥ 1 − |u + w| > 1 − 2 sin(ε/2): the offending pair is an edge of G*_ε. ∎
So FPN*(ε) is the ALIGNED relaxation of crux's Lemma B: a closed 5-cover of Ω₃ (or Ω₃^fr; each point given any covering index) with no
same-part pair in [1 − δ, 1] is
G*_ε-proper whenever 2 sin(ε/2) ≤ δ, but FPN* forbids only the band pairs whose pair-lenses are ε-close to antipodal. Since Ω₃^fr ⊂ Ω₃
shrinks every pair-lens, a colouring proper for the Ω₃-graph is proper for the frame graph; crux's frame (half-spaces |x₃| ≤ ½, x₄ ≤ ½) is WLOG
for bodies. (fixed_test.py's FRAME=1 uses balls B̄(±e₃/2, 1), B̄(−e₄/2, 1) instead — not WLOG; all claims below use FRAME=0.)
**Corollary FF* (aligned version of open3b's Lemma FF, open3b/CERT.md) — PROVED.** Let c_1..c_M : Ω₃ → {1..5} be any colourings
(e.g. a fixed family of fans). For a finite admissible X (contacts ⊂ X ⊂ Ω₃, diam X ≤ 1) call (y, z) ∈ X² ε-aligned in X if
|y − z| ≥ 1 − 2 sin(ε/2) and ∠(u, −w) < ε for some u ∈ L_X(y), w ∈ L_X(z) (pessimistic cells, §4). If no X carries pairs (y_m, z_m),
m ≤ M, with c_m(y_m) = c_m(z_m) and (y_m, z_m) ε-aligned in X, then every crux body K splits, with ε(K) ≥ ε.
Proof. If c_m fails for K, i.e. (cl ⋃_{c_m(y)=k} N_K(y))_k is not ε-separated, approximation gives y_m, z_m ∈ ∂K, c_m(y_m) = c_m(z_m), and
u ∈ N_K(y_m), w ∈ N_K(z_m) with ∠(u, −w) < ε (y_m ≠ z_m: cells lie in 30° caps); L1 gives |y_m − z_m| > 1 − 2 sin(ε/2). If every c_m failed,
X := contacts ∪ {y_m, z_m}_m ⊂ K would be a blocking configuration (N_K ⊂ L_X, fact P1). So some c_m gives an ε-separated fitting tuple:
Theorem NM(a). ∎ The position version (Lemma FF) blocks with ANY same-cell pair at distance ≥ T; FF* only with aligned pairs (cells relative
to the whole configuration), so every FF certificate at T = 1 − 2 sin(ε/2) is an FF* certificate, and FF* families can be smaller.

NUMERICAL (fpnstar.py, lensconf_p.c with PBAND, superset test, no frame; pval.py: C vs Python edge sets agree up to tangencies):
the two CERTIFIED band barriers are FPN*-5-colourable at their band widths — crux's 2,203-point set (band [0.9799, 1] not 5-colourable,
DRAT) at ε = 1.146° (= band [0.98, 1]; 64,975 aligned edges of 81,759 band pairs), and cex4's 392-point set (band [0.95, 1], DRAT) at
ε = 2.3°, 2.87° and 4° (band [0.93, 1]; 8,057 aligned edges of 10,583); superset test UNSAT (inconclusive) at 6° (392-point set) and
at 2.3° (2,203-point set) — but with SLSQP angles (pang.py, PBAND) the 2,203-point set is 5-colourable at 2.3° = band [0.96, 1]
(38,815 exact conflicts, 74,595 aligned pairs below 2.3°). So Lemma B is dead for widths ≥ 0.0201, while its aligned relaxation survives
on the same certified set up to width ≥ 0.040 (and ≥ 0.07 on cex4's set).
CEGAR tests: G_ε without band cut (P-FPN) and G*_ε (P-FPN*), [local file].
**On the circumsphere G_ε is a thin band — PROVED.** For |y| = |z| = R: L_z(y) ⊂ cap(ŷ, 30°) and L_y(z) ⊂ cap(ẑ, 30°) (circumball row), so an
ε-conflict needs ∠(ŷ, ẑ) ≥ 120° − ε, i.e. |y − z| ≥ 2R sin(60° − ε/2) (0.9898 at ε = 2°), and an exact conflict needs |y − z| = 1. So on spherical
points a G_ε-colouring is a fixed rule with a position margin of order ε² (band [2R sin(60° − ε/2), 1]); at r = 1/3 the diametral angle is 120°,
inside the range (117.25°, 131.81°) where agent sph reports the spherical subcase open even for adapted colourings. Assessment: FPN is a
sharper fixed-rule criterion (pairs > 1 and misaligned near-unit pairs are free), not an easy route; it sits with cex4's undecided band /
far-graph questions at 0.99–1.0. Adapted colourings (§7) have ≈ 45° of normal room; fixed ones only ≈ ε of order a few degrees.
NUMERICAL (P-FPN, remote fpn1, cegar_fixed.py + lensconf_p, no frame): ε = 4°: superset-UNSAT at 843 / 783 points within 40 s — but with SLSQP
angles (pang.py) the 843-point set is 5-colourable at 4° (11,651 exact conflicts, 14,362 below 1°): the superset test is too loose there;
ε = 2°: superset-UNSAT at 2,103 / 2,163 points (27–34 min) — but with SLSQP angles both sets are 5-colourable at 2° (64,540 / 65,859 exact
conflicts, 99,916 / 103,307 pairs below 2°): artifacts again; ε = 1°: 5,043 points, kill rate ≈ 1 %, no UNSAT at 42 min. So no verified
G_ε-obstruction at 1°, 2°, 4°; a CEGAR on G_ε needs verified edges in the loop (the ball-relaxation is too loose beyond ≈ 1°).
