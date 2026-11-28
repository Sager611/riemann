# P14 design: multi-fan certificates for Tolmachev's family

## Lemma (multi-fan, own)
Ω compact; F₁..F_m fans (closed cones K_{i,1..5} = {x : ⟨x − cᵢ, e_{i,j} − e_{i,k}⟩ ≥ 0 ∀k}, any rational cᵢ, e_{i,j}). Zᵢ = {(x, y) ∈ Ω² : same cone of Fᵢ, |x − y| ≥ 1}. If no choice of pairs πᵢ ∈ Zᵢ (i = 1..m) has all cross distances ≤ 1, every compact X ⊂ Ω with diam X = 1 is split by some Fᵢ into 5 parts of diameter < 1.

## Certificate per parameter box Q ⊂ [0,1]⁴ (u₀ ≥ 0.19; ρ < 0.3 is the analytic simplex-fan case)
1. Ω_Q = B(0, R⁺) ∩ ⋂ B(P̃ᵢ, 1 + δᵢ) ∩ {x₄ ≤ ½} ⊇ H(u) ∀u ∈ Q (rational; δᵢ from Lipschitz bounds of H_params on Q).
2. Fans F₁..F_m (rational), optimised on samples (max pieces ≈ 1.00–1.04).
3. Zone enclosure: cells C with a certified bound max_{x ∈ C ∩ K, y ∈ K} |x − y| < 1 are discarded (Lagrangian dual bound of a convex maximisation; ms per cell); the rest Aᵢ ⊇ x-projection of Zᵢ (both endpoints of a zone pair lie in Aᵢ).
4. ε-nets Nᵢ of Aᵢ (+ε, all cones touched); CSP: per fan a net pair (x_s, y_s), |x_s − y_s| ≥ 1 − 2ε; cross distances ≤ 1 + 2ε; kissat UNSAT + drat-trim. Soundness: every zone pair of X has net points within ε.
5. Coverage: adaptive boxes; per box log (fans, cells, net, CNF hash, verdict).

## Evidence (sampled CSP, 4,800 samples)
UNSAT with 12–16 fans at Ω₃ (ρ = 1/3; also with fuzz ±0.005 and ±0.01), H(0.8,0,0,0), H(0.6,1,0,0), u* = H(1,0,0,0) (R030). Open: fuzz ±0.02–0.03 (needed for coarse nets and big boxes).

## Cost drivers
Fuzz tolerance → ε → net size and box size; fan count m; zone cells. Target ≤ 10 min per box, ≤ 10⁵ boxes.
