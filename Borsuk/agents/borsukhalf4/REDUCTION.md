# Three contacts at r = 1/3: colouring a half circle, finite sets

Status: §1–5 **proved** on paper here, not yet reviewed. They reduce the finite statement (C) to the one-step inequality (OSI) of §5, a statement about two points in a bounded region. (OSI) is **certified** for every μ ∈ [1, 3/2] by [certify.c](certify.c) and, independently, [verify2.rs](verify2.rs) with [table.txt](table.txt). So (C) holds. Compact sets need [CLOSED.md](CLOSED.md).

Notation of [borsukphases4/REDUCTION.md](../borsukphases4/REDUCTION.md) §1–2: units scaled by √3 (unit pair = squared distance 3), x = (u, b) ∈ W ⊕ Π, δ = 1 − |x|², aᵢ = (1 + δ)/3 + (2/3)u·pᵢ ≥ 0, Σaᵢ = 1 + δ, and

> 3 − |x − x′|² = 3a·a′ + 2b·b′ − δδ′.  (N)

(PL) Its Lemma 1: a unit pair of non-contacts has b·b′ < 0, so both have b ≠ 0 and the transverse angle is > 90°. All angles are in degrees, all arcs closed. e(φ) is the unit vector of Π at bearing φ. X is an admissible set. Fix i ≠ k and let j be the third index. Tₗ = {x ∈ Ω : aₗ = 0}.

By (N) with x′ = pₗ, |x − pₗ|² = 3 − 3aₗ. So Tₗ is the set of points at unit distance from pₗ. A non-contact has at least two aₗ > 0.

## 1. The rule and its only obstruction (X finite)
For a phase s put A₄ = [s − 90, s], A₁ = [s, s + 90], A₂ = [s + 90, s + 180], A₃ = [s + 180, s + 270]. A **path at s** is a triple (w, x, y) of non-contacts of X with w–x and x–y unit pairs, x ∈ Tᵢ, y ∈ Tₖ and bearings w ∈ A₄, x ∈ A₁, y ∈ A₂.

**Lemma 1.** If the finite set X has no path at s, then X is a union of five sets without a unit pair, hence of smaller diameter.

*Proof.* Contacts pₗ get l. A non-contact with b = 0 gets i if aᵢ > 0, otherwise j; by (PL) its only possible unit partners are contacts pₗ with aₗ = 0, so this is safe. A non-contact with b ≠ 0 lies in some Aₙ; if in several, choose one. Colour: A₃ gets 3; A₄ gets 4; A₁ ∖ Tᵢ gets i; A₂ ∖ Tₖ gets k; A₂ ∩ Tₖ gets j; x ∈ A₁ ∩ Tᵢ gets 4 if it has a unit partner in A₂ ∩ Tₖ, otherwise j.
By (PL) no arc Aₙ contains a unit pair of non-contacts. Colours i and k: one arc, and pᵢ or pₖ, which is not at unit distance by the choice of the set. Colour j: a non-contact of Tᵢ or Tₖ has aⱼ > 0, so pⱼ is harmless; a pair between A₁ ∩ Tᵢ and A₂ ∩ Tₖ is excluded by the rule. Colour 3: one arc. Colour 4: a unit pair must join w ∈ A₄ to x ∈ A₁ ∩ Tᵢ, and x has a partner y ∈ A₂ ∩ Tₖ. That is a path at s. ∎

> **(C)** For every finite admissible X and all i ≠ k some phase has no path.

## 2. Coordinates on Tᵢ
**Lemma 2.** Let x ∈ Tᵢ be a non-contact. Then aⱼ, aₖ > δ. Put Z = 3aⱼ − δ > 0, P = b/Z, m = δ/Z, R = (3aₖ − δ)/Z. Then 0 ≤ m < 1/2, R > 0 and

> (1 − 2m) R = 3|P|² + 2m − m².  (Q)

*Proof.* (N) with x′ = x gives |a|² ≤ 1 + δ²/3, so 2aⱼaₖ = (1 + δ)² − |a|² ≥ 2δ + (2/3)δ². With t = min(aⱼ, aₖ) this reads t(1 + δ − t) ≥ δ + δ²/3. The left side increases on t ≤ (1 + δ)/2 and equals δ at t = δ ≤ (1 + δ)/2. So t > δ, or δ = 0 and t = 0; the latter is a contact. Hence Z > 2δ and m < 1/2. (N) with x′ = x also gives |b|² = 3aⱼaₖ − 3δ(aⱼ + aₖ) + 2δ² (use aⱼ + aₖ = 1 + δ). Insert 3aⱼ = Z(1 + m), 3aₖ = Z(R + m), δ = Zm. ∎

Write μ = 1 + m ∈ [1, 3/2) and a = 1 − 2m = 3 − 2μ. Then R = 3|P|²/a + g(a) with g(a) = (1 − a)(3 + a)/(4a) ≥ 0, decreasing on (0, 1].

**Lemma 3.** Let x ∈ Tᵢ be a non-contact with coordinates (P, m, R).
(a) For a non-contact y ∈ Tₖ with b ≠ 0 there are κ > 0 and ϑ ∈ (0, 1] such that, with η = bearing(y) − 180,
 P·e(η) ≤ κ(1 + ϑm), with equality iff x–y is a unit pair.
(b) For a non-contact w ∈ X with b ≠ 0 there are p, q ≥ 0 and 0 < ε ≤ p + q such that, with ω = bearing(w) + 90,
 2P·e(ω + 90) ≤ p + qR + εm, with equality iff w–x is a unit pair.
κ, ϑ, p, q, ε depend only on y, respectively w.

*Proof.* (N) divided by Z. (a) With Z′ = 3a′ⱼ − δ′, P′ = b′/Z′, m′ = δ′/Z′ ∈ [0, 1/2): compatible iff −6P·P′ ≤ 1 + m + m′ − 2mm′ = (1 + m′) + (1 − 2m′)m. So κ = (1 + m′)/(6|P′|), ϑ = (1 − 2m′)/(1 + m′). (b) With a_w = (wᵢ, wⱼ, wₖ): compatible iff −2P·b_w ≤ wⱼ + wₖR + (wⱼ + wₖ − δ_w)m; divide by |b_w|. Here wⱼ + wₖ > δ_w: the proof of (PL), step 1, shows that the two coordinates other than the largest sum to at least δ_w, with equality only for contacts. ∎

## 3. Paths as arcs of phases
**Lemma 4.** Let (w, x, y) be a path at some phase, θ the bearing of x, η = bearing(y) − 180, ω = bearing(w) + 90, lifted near that phase. Then
 η ≤ ω < θ < η + 90,
and (w, x, y) is a path at s exactly for s ∈ [η, ω]. So all phases have a path iff the arcs [η, ω] cover the circle.

*Proof.* At phase s: bearing(w) ∈ [s − 90, s], θ ∈ [s, s + 90], bearing(y) ∈ [s + 90, s + 180]. Both differences θ − bearing(w) and bearing(y) − θ lie in [0, 180] and, by (PL), are larger than 90. That is ω < θ < η + 90, and η ≤ s ≤ ω. Conversely the three conditions on s′ are s′ ∈ [ω − 90, ω] ∩ [θ − 90, θ] ∩ [η, η + 90], which is [η, ω] by these inequalities. ∎

Call x ∈ Tᵢ ∩ X *served at s* if it is the middle point of a path at s.

**Lemma 5 (Y).** Let c be served by a path with data η, ω, θ_c, and let t ∈ Tᵢ ∩ X be a non-contact, K = max(1, μ_t/μ_c).
(Y1) If θ_t ∈ [θ_c − 180, θ_c], then P_t·e(σ) ≤ K P_c·e(σ) for all σ ∈ [η, θ_c + 90).
(Y2) If θ_t ∈ [θ_c, θ_c + 180], then the same holds for all σ ∈ (θ_c − 90, η].

*Proof.* By Lemma 3(a) for y, P_t·e(η) ≤ P_c·e(η)·(1 + ϑm_t)/(1 + ϑm_c) ≤ K P_c·e(η), since the quotient is monotone in ϑ ∈ [0, 1]. For |σ − θ_c| < 90 the quotient cos(θ_t − σ)/cos(θ_c − σ) has derivative sin(θ_t − θ_c)/cos²(θ_c − σ): it does not increase in (Y1) and does not decrease in (Y2). ∎

**Lemma 6 (W).** Let t be served by a path with data ω, θ_t. Let Q be a vector with bearing in [θ_t, θ_t + 180] and K ≥ 0. If Q·e(ω + 90) ≤ K P_t·e(ω + 90), then Q·e(σ + 90) ≤ K P_t·e(σ + 90) for all σ ∈ (θ_t − 180, ω].
*Proof.* e(θ)·e(σ + 90) = sin(θ − σ), and sin(θ_Q − σ)/sin(θ_t − σ) has derivative sin(θ_Q − θ_t)/sin²(θ_t − σ) ≥ 0. ∎

## 4. Base point, choice of paths, relations
Assume that X is finite and every phase has a path. Let **b** be a point of least R among all points of Tᵢ ∩ X served at some phase. Turn Π so that θ_b = 0, and divide all P by |P_b|; from now on |P_b| = 1, P_b = (1, 0). (Q) becomes R = Sr²/a + g(a) with r = |P| and a constant S > 0. Put M = μ/μ_b. Let [η_b, ω_b] be the arc of one path through b: −90 < η_b ≤ ω_b < 0.

Fix 0 < β₁ < … < β_J < 180 with β_J > 90, and sₙ = −βₙ. For the indices with sₙ < η_b choose, in increasing order of n, a path τₙ at sₙ: keep τₙ₋₁ if it is a path at sₙ, otherwise take any. Let xₙ be its point of Tᵢ, with data ηₙ ≤ sₙ ≤ ωₙ < θₙ < ηₙ + 90, so θₙ ∈ (−βₙ, 90 − βₙ).
- n is **free** if sₙ ≥ η_b, or if sₙ < η_b and θₙ > 0. Otherwise n is **bound** and θₙ ∈ (−βₙ, 0].
- (Persistence) For bound n′ < n either xₙ = xₙ′, or ηₙ′ > sₙ. For if ηₙ′ ≤ sₙ, then τₙ′ is a path at all phases of [sₙ, sₙ′] by Lemma 4 and is kept.
- J is bound: s_J < −90 < η_b, and θ_J < 90 − β_J < 0.

For bound n, t = xₙ, β = βₙ write P_t = b + λe(−β) + νe(90 − β). Then
 P_t·e(−β) = cos β + λ > 0, P_t·e(90 − β) = sin β + ν > 0, P_t = (x, y) with x = 1 + λcos β + νsin β, y = −λsin β + νcos β ≤ 0.

**Lemma 7 (one point).** Let Ms(ρ) = 2ρ/(3ρ − 1).
(T1) x ≤ max(1, M).
(T2) If M ≥ 1 then ν ≥ 0.
(T3) If M < 1 then r² > 1, M ≥ Ms(r²) and sin β + ν ≥ Ms(r²) sin β.

*Proof.* (T1) is (Y1) with c = b, σ = 0. For the rest note R_t ≥ R_b and that b is ahead of t: 0 ∈ [θ_t, θ_t + 180].
(T2) By Lemma 3(b) for the point w of τₙ, 2(P_b − P_t)·e(ω + 90) ≤ q(R_b − R_t) + ε(m_b − m_t) ≤ 0. Apply Lemma 6 with Q = P_b, K = 1, σ = sₙ: sin β ≤ sin β + ν.
(T3) *First part.* M < 1 gives a_t > a_b and g(a_t) < g(a_b), so R_t ≥ R_b forces r² > a_t/a_b = (3 − 2μ_bM)/(3 − 2μ_b). This increases in μ_b, and μ_b ≥ 1/M because μ_t ≥ 1; so r² > M/(3M − 2) ≥ 1, that is M > Ms(r²).
*Second part.* Lemma 3(b) gives P_b·e(ω + 90) ≤ K P_t·e(ω + 90) with K = (p + qR_b + εm_b)/(p + qR_t + εm_t). Split ε = ε₁ + ε₂ with 0 ≤ ε₁ ≤ p, 0 ≤ ε₂ ≤ q. Then K is at most the larger of (p + ε₁m_b)/(p + ε₁m_t) ≤ μ_b/μ_t = 1/M and (qR_b + ε₂m_b)/(qR_t + ε₂m_t) ≤ max(1, (R_b + m_b)/(R_t + m_t)). Claim: the last quotient is at most 1/Ms(r²) = 1 + (r² − 1)/(2r²). Then K ≤ 1/Ms(r²), and Lemma 6 with σ = sₙ gives (T3).
*Claim.* Let m = m_b, m′ = m_t, Δ = m − m′ > 0, A = 1 − 2m, A′ = 1 − 2m′ = A + 2Δ, G = 2 − m − m′ + 2mm′ > 0. By (Q), R_t ≥ R_b reads S(r²A − A′) ≥ (2m − m²)A′ − (2m′ − m′²)A = ΔG, so ϱ := r²A − A′ > 0 and S ≥ ΔG/ϱ. Hence, with H = 2m − m² + m′A,
 (R_b + m)/(R_t + m′) ≤ 1 + Δ/(R_b + m′) and A(R_b + m′) = S + H ≥ ΔG/ϱ + H.
It remains to see 2r²ΔA ≤ (r² − 1)(ΔG/ϱ + H). Multiply by A and use r²A = ϱ + A′, (r² − 1)A = ϱ + 2Δ. The difference right minus left is
 ϱ(H − 2ΔA) + Δ(G + 2H − 2AA′) + 2Δ²G/ϱ,
and H − 2ΔA = 3m² + 3m′(1 − 2m) ≥ 0, G + 2H − 2AA′ = m(7 − 2m) + 5m′(1 − 2m) ≥ 0. ∎

**Lemma 8 (two points).** Let n be bound, t = xₙ, and n′ < n, β′ = βₙ′ < β = βₙ.
(F) If n′ is free, then P_t·e(−β′) ≤ (3/2)cos β′.
If n′ is bound, let c = xₙ′ and K = max(1, M_t/M_c). Then (A) or (B) holds:
(A) y_t x_c ≤ x_t y_c (c is ahead of t), P_t·e(−β′) ≤ K P_c·e(−β′), and if M_t ≥ 1 and P_t·e(−β′) > P_c·e(−β′), then ν_t ≥ α (P_c − b)·e(90 − β).
(B) y_t x_c ≥ x_t y_c, and P_t·e(−β) ≤ K P_c·e(−β).
Here, with N = r_t²/(3 − 2M_t) − 1 and D = r_c²/(3 − 2M_c) − 1, α = 0 if N ≤ 0, α = 1 if N > 0 and D ≤ N, and α = N/D otherwise. If 3 − 2M = 0 the quotient is read as +∞, and N = D = +∞ as α = 1.

*Proof.* (F), case sₙ′ ≥ η_b: (Y1) with c = b, σ = −β′ ∈ [η_b, 0); all quotients of values μ ∈ [1, 3/2) are < 3/2. Case xₙ′ = c ahead, θ_c ∈ (0, 90 − β′), so β′ < 90. If θ_c − θ_t > 180, then θ_t + β′ ∈ (−180, −90) and the left side is negative. Otherwise (Y1) for t, c at σ = sₙ′ and (Y2) for c, b at σ = sₙ′ ∈ (−90, η_b] give the factor max(1, μ_t/μ_c)·max(1, μ_c/μ_b) = max(1, μ_t/μ_c, μ_c/μ_b, μ_t/μ_b) ≤ 3/2.
n′ bound: θ_t, θ_c ∈ (−β, 0], so the sign of y_c x_t − x_c y_t is the sign of θ_c − θ_t. If xₙ = xₙ′ (A) holds with K ≥ 1. If θ_c ≥ θ_t, the inequality of (A) is (Y1) at σ = sₙ′ ∈ [ηₙ′, θ_c). If θ_c ≤ θ_t and xₙ ≠ xₙ′, then ηₙ′ > sₙ by persistence, and sₙ > θ_t − 90 ≥ θ_c − 90; (Y2) at σ = sₙ is (B).
*Last clause of (A).* M_t > M_c, since K > 1. Let f = e(90 − β). Both b and c are ahead of t. If R_c ≤ R_t, Lemma 3(b) for the point w of τₙ gives (P_c − P_t)·e(ωₙ + 90) ≤ 0, and Lemma 6 gives (P_c − b)·f ≤ ν_t; since 0 ≤ α ≤ 1 and ν_t ≥ 0 the claim follows. If R_c > R_t, put α₀ = (R_t − R_b)/(R_c − R_b) ∈ [0, 1) and Q = α₀P_c + (1 − α₀)P_b. The bound of Lemma 3(b), averaged with these weights, gives (Q − P_t)·e(ωₙ + 90) ≤ 0, because α₀m_c + (1 − α₀)m_b ≤ m_t. Lemma 6 gives ν_t ≥ α₀(P_c − b)·f. It remains to show α₀ ≥ α (then use ν_t ≥ 0 when (P_c − b)·f < 0).
Let n_t = a_b r_t²/a_t − 1, n_c = a_b r_c²/a_c − 1, S′ = S/a_b, E_t = g(a_t) − g(a_b) ≥ 0, E_c = g(a_c) − g(a_b) ≤ E_t. Then α₀ = (S′n_t + E_t)/(S′n_c + E_c) < 1, so n_t < n_c. The quotient a_b/a = (3 − 2μ_b)/(3 − 2μ_bM) increases in μ_b for M ≥ 1 and decreases for M ≤ 1, with value 1/(3 − 2M) at μ_b = 1; so N ≤ n_t. If N ≤ 0, α = 0. Let N > 0. Then 0 < n_t < n_c, and n_cE_t ≥ n_tE_c gives α₀ ≥ n_t/n_c.
If M_c < 1, then n_c ≤ D and n_t/n_c ≥ N/D with D ≥ n_c > n_t ≥ N. If M_c ≥ 1, put U = N + 1, V = D + 1 and φ = (a_b/a_c)(3 − 2M_c) ≥ 1. The quotient a_c/a_t = (3 − 2μ_bM_c)/(3 − 2μ_bM_t) increases in μ_b, so n_t ≥ φU − 1, while n_c = φV − 1. So V > U > 1 and (φU − 1)/(φV − 1) ≥ (U − 1)/(V − 1) = α, since the left side increases in φ. ∎

## 5. The one-step inequality implies (C)
For μ ∈ [1, 3/2] and 0 < β < 180 let 𝒮(β, μ) be the set of (λ, ν, M) with cos β + λ ≥ 0, sin β + ν ≥ 0, y ≤ 0 and
- normal: 1 ≤ M ≤ 3/(2μ), x ≤ M, ν ≥ 0; or
- sub: 1/μ ≤ M ≤ 1, x ≤ 1, r² ≥ 1, M ≥ Ms(r²), sin β + ν ≥ Ms(r²) sin β.

> **(OSI)** for μ, directions β₁ < … < β_J and numbers L₁, …, L_J: there is no n and no t ∈ 𝒮(βₙ, μ) with λ_t ≥ Lₙ such that for each n′ < n either (F) holds, or (A) or (B) holds for some c ∈ 𝒮(βₙ′, μ) with λ_c ≤ Lₙ′. Moreover L_J ≤ −cos β_J.

**Theorem 9.** If for every μ ∈ [1, 3/2) there are directions with β_J > 90 and numbers Lₙ with (OSI), then (C) holds.
*Proof.* Otherwise take X, i, k with a path at every phase and use §4 with μ = μ_b. By Lemmas 7 and 8 and induction on n, λ(xₙ) < Lₙ for every bound n. J is bound, so 0 < cos β_J + λ(x_J) < cos β_J + L_J ≤ 0, a contradiction. ∎

**Bounded region.** Suppose βₙ₊₁ − βₙ ≤ 10, β₁ ≤ 10 and 0 ≤ Lₙ ≤ 1. In (OSI) it is enough to consider λ_t ≤ 3 and −(1/3)sin β ≤ ν ≤ 5, for t and for c. *Proof.* ν ≥ −(1/3)sin β because Ms ≥ 2/3. If β ≤ 90, then ν = (x − 1)sin β + y cos β ≤ 1/2. If β > 90, then ν sin β ≤ 1/2 + λ|cos β|, so ν ≤ 5 for λ ≤ 3 and β ≤ 142.5. Let λ_t > 3. For n = 1, λcos β = x − 1 − νsin β ≤ 1/2 + (1/3)sin²β is violated. For n > 1 take n′ = n − 1, γ = β − β′ ≤ 10: P_t·e(−β′) ≥ (cos β + λ)cos γ, and in case (B) P_c·e(−β) ≤ (cos β′ + Lₙ′)cos γ. So (F), (A) and (B) all imply (cos β + 3)cos γ < (3/2)(cos β′ + 1), which is false because cos β′ ≤ cos β + 0.175. ∎
