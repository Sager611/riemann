# Theorem SR — a constant-width body splits iff the closure of its singular set does (agent crux)

Status: PROVED — fresh reviewer 3 on the repaired text: NO GAPS (review/SR_review_3.md). Reviewers 1–2 (review/SR_review_{1,2}.md)
had found only two definition gaps (empty classes; the weight formula where τ = 1), repaired as they proposed; Lemma P is
reviewer 2's. Minor (reviewer 3): closed refinement = open refinement of order ≤ n, finite subcover, closed shrinking; in the
skeleton extension 0-simplices take arbitrary opposite values, 1-simplices use path-connectedness.
Generalises Theorem FS (FS_note.md: finite singular sets) and Hadwiger (smooth bodies). Novelty review: exact iff not found.
Facts K1–K4 and Proposition N are in FS_note.md (refereed).

## Statement
Let K ⊂ ℝⁿ (n ≥ 2) be a body of constant width 1, V the set of its non-smooth boundary points and V̄ its closure. Call closed
A_1..A_{n+1} ⊂ V̄ a *proper splitting* of V̄ if they cover V̄, none contains a diametral pair (pair at distance 1), and
⋂_k A_k = ∅. Then K is a union of n + 1 sets of diameter < 1 iff V̄ has a proper splitting.
**Lemma P (from reviewer 2).** If V̄ is a union of n + 1 sets of diameter < 1, it has a proper splitting. Proof: enlarge the classes
to relatively open sets O_k ⊂ V̄ of diameter < 1 (small neighbourhoods of the closures). V̄ ⊂ ∂K has covering dimension ≤ n − 1,
so the finite open cover {O_k} has a finite closed refinement of order ≤ n (every point in at most n members); let A_k be the
union of the members assigned to some O_k containing them. The A_k are closed, cover V̄, have diameter < 1, and every point lies
in at most n of them, so ⋂A_k = ∅. ∎
**Theorem SR.** K is a union of n + 1 sets of diameter < 1 iff V̄ is.

## Proof
(⇒) Let K = P_1 ∪ … ∪ P_{n+1} with diam P_k < 1; the closures have the same diameters, so take them closed. A_k := P_k ∩ V̄ are
closed, cover V̄, have no diametral pair, and no y ∈ ∂K lies in every P_k: y has a diametral partner y − u, u ∈ N(y) (K2–K4),
which lies in some P_k together with y. So ⋂A_k = ∅.
(⇐) Notation: S = S^{n−1}, x : S → ∂K the support map (K1), cells N(y) = x⁻¹(y) (K4); points diametral to y are exactly the y − u,
u ∈ N(y) (K3), and x(u), x(−u) are diametral for every u (K2). Let A_1..A_{n+1} be a proper splitting of V̄.
If V̄ = ∅ every cell is a single point; take G = id in Step 2 (B = ∅). Otherwise, by compactness choose η > 0 with (M1)
diam N_{3η}(A_k) < 1 for every nonempty A_k (N_t = closed t-neighbourhood in ℝⁿ; diam N_t(A) ≤ diam A + 2t) and (M2)
⋂_k N_{3η}(A_k) = ∅ (if points z_m ∈ ⋂_k N_{1/m}(A_k) existed for all m, a limit point would lie in every A_k).
Step 1 (weights near V̄). Let d_k(y) := min{d(y, A_k), 4η} (d(y, ∅) = +∞), φ_k(y) := max(0, 2η − d_k(y)), ν_k(y) :=
max(0, d_k(y) − 2η). Where Σ_k φ_k > 0 let φ̂ := φ/Σφ; by (M2) Σ_k ν_k > 0 everywhere, let ν̂ := ν/Σν. Then (W1) supp φ(y) ∩
supp ν(y) = ∅; (W2) if y, y′ are diametral then supp φ(y) ∩ supp φ(y′) = ∅ (a common k gives d(y, A_k), d(y′, A_k) < 2η, so
|y − y′| ≤ diam N_{2η}(A_k) < 1 by M1). Normalised vectors have the same supports where defined. Let Y := x⁻¹(∂K ∩ N_{η/2}(V̄)) (closed, a union of cells, ⊃ x⁻¹(V̄) ⊃ all non-singleton cells), and
τ : S → [0, 1] continuous with τ(u) = 0 if d(x(u), V̄) ≤ η/2 and τ(u) = 1 if d(x(u), V̄) ≥ η.
Let H(u) := (1 − τ(u)) φ̂(x(u)) if τ(u) < 1 (then d(x(u), V̄) < η, so some φ_k(x(u)) > η and φ̂ is defined) and H(u) := 0 if
τ(u) = 1; H is continuous (|H(u)|₁ = 1 − τ(u)). Define Ψ : B := Y ∪ (−Y) → Δ^n (weight vectors on n + 1 colours) by
  Ψ(u) := φ̂(x(u)) on Y (there d(x(u), V̄) ≤ η/2, so φ̂ is defined);   Ψ(u) := H(u) + τ(u) ν̂(x(−u)) on −Y.
On Y ∩ (−Y), τ = 0 and both formulas give φ̂(x(u)); Y and −Y are closed, so Ψ is continuous (pasting). Ψ is constant on every non-singleton cell
(those lie in Y, where Ψ factors through x). Pair condition (P): supp Ψ(u) ∩ supp Ψ(−u) = ∅ for all u ∈ B: if u, −u ∈ Y,
by (W2) since x(u), x(−u) are diametral (K2); if u ∈ (−Y) \ Y then −u ∈ Y, Ψ(−u) = φ̂(x(−u)), and supp Ψ(u) ⊂ supp H(u) ∪ supp ν̂(x(−u)), where
supp H(u) ⊂ supp φ(x(u)) (empty if τ(u) = 1): disjoint from supp φ(x(−u)) by (W2) and (W1).
Step 2 (odd map). Let v_1..v_{n+1} be unit vertices of a regular simplex (⟨v_i, v_j⟩ = −1/n, Σv_k = 0) and T_k := {w ∈ S :
⟨w, v_k⟩ ≤ ⟨w, v_j⟩ ∀j} (closed, covering S, T_k ∩ (−T_k) = ∅; FS_note.md T1–T2). For u ∈ B put c(u) := Ψ(u) − Ψ(−u) ∈ ℝ^{n+1}
and G₀(u) := −Σ_k c_k(u) v_k. Then Σ_k c_k = 0, c(u) ≠ 0 (supp Ψ(u) ≠ ∅ is disjoint from supp Ψ(−u) by (P)), and since the only
linear relation among the v_k is Σv_k = 0, G₀(u) ≠ 0. Moreover ⟨G₀(u), v_j⟩ = −c_j + (1/n)Σ_{k≠j} c_k = −(1 + 1/n)c_j, so
(Q) G₀(u)/|G₀(u)| ∈ T_k ⟺ k ∈ argmax_j c_j(u) ⊂ {j : c_j(u) > 0} ⊂ supp Ψ(u)   (the maximum of c is > 0 because Σc = 0, c ≠ 0).
G₀ is continuous and odd on B (c(−u) = −c(u)). Extend g := G₀/|G₀| to a continuous odd G : S → S exactly as in FS_note.md
(Tietze, odd averaging F(u) = (F₀(u) − F₀(−u))/2, normalise on an invariant subcomplex neighbourhood of B, then extend over the
remaining antipodal pairs of simplices using π_{j−1}(S^{n−1}) = 0 for j ≤ n − 1).
Step 3 (the cover). C_k := G⁻¹(T_k): closed, covering S, and C_k ∩ (−C_k) = ∅ (G odd). Claim: sat(C_k) has no antipodal pair.
Non-singleton cells N(y) (y ∈ V) lie in Y ⊂ B, and Ψ = φ̂(y) on N(y); so by (Q), N(y) ∩ C_k ≠ ∅ implies k ∈ supp φ̂(y). Let
w, −w ∈ sat(C_k). (i) w, −w ∈ C_k: excluded. (ii) w ∈ N(y) with N(y) ∩ C_k ≠ ∅ (y ∈ V) and −w ∈ C_k: then k ∈ supp φ̂(y) =
supp Ψ(w), and −w ∈ −Y ⊂ B with G(−w) ∈ T_k, so k ∈ supp Ψ(−w) by (Q): contradicts (P). (iii) w ∈ N(y), −w ∈ N(y′), both cells
meeting C_k (y, y′ ∈ V): k ∈ supp φ̂(y) ∩ supp φ̂(y′) with y′ = y − w diametral to y: contradicts (W2). Hence Proposition N
(FS_note.md) gives n + 1 parts of diameter < 1. ∎
## Remarks
- V̄ = ∅: Hadwiger (smooth bodies). V̄ finite: Theorem FS. The smooth part never obstructs: in normal space its diametral structure is the free
  antipodal action and odd maps into S^{n−1} extend from closed invariant sets; the only data are the singular closure and
  the partner faces of its points, handled by the weights ν̂ (colours far from the partner's classes).
- Consequence: Borsuk's conjecture for constant-width bodies in ℝⁿ (equivalently for all bounded sets) holds iff it holds for
  all sets that are closures of singular sets of constant-width bodies. The singular set has σ-finite (n − 2)-dimensional
  Hausdorff measure (Anderson–Klee), but its closure can be large; the reduction is useful when V̄ is small.
- Crux (r = 1/3, three contacts): a constant-width crux body splits iff the closure of its singular set does; V̄ ∋ p, q, r
  (p − q, p − r ∈ N(p) by K3, so the contacts are singular; FS_note.md).
