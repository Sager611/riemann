# Mid4 anatomy (crux3, 2 Dec 2026) — where the band's difficulty sits

Labels: proved / numerical. Proofs in lemmas.md (L1–L10).

1. **Mid4 contains the D13 window (proved, elementary).** A finite spherical X ⊂ S(0,R) with diametral angle θ and
   0 ∈ conv X has smallest enclosing ball B(0,R) (Σλ_i|x_i − z|² = R² + |z|²), and r = R² = 1/(4 sin²(θ/2)).
   Non-ssd spherical sets split (sph, Theorem V), the open D13 cases are ssd (0 ∈ int conv X).
   θ ∈ (117.25°, 131.81°) ↔ r ∈ (0.3, 0.3427). Hence: a proof of Mid4 on (3/10, 0.3427] settles the D13 window, and a D13
   counterexample is a Mid4 counterexample. Mid4-low is at least as hard as D13 (sph: open after Theorems B‴–B5, C60, C42).
2. **Fans die at r ≈ 0.306 and the blocking is spherical (numerical, L7).** Greedy adversary, r = 0.31: 14 of 30 random
   central fans blocked by general sets and 14 by sets confined to the circumsphere; 24 with random apex; at r = 0.305
   spherical sets block 5. Rigorous rotation extension above 3/10: O(ε) Haar measure with large constant (tiny).
3. **Theorem L localises the obstruction (proved, review repaired).** A body of constant width 1 splits if every diametral
   pair has ρ(P) + ρ(P′) < 48.19° (ρ = circumradius of the normal cone); continuous labels ℓ_s(Q) = direction from the
   nearest point of the inner parallel body ⋂_{x∈K} B(x, 1 − s). By L8 (ρ(P) ≤ α(|P − c|) ≤ α_R) this recovers r < 3/10
   and shows: a non-splitting complete K in the band has a diametral pair of non-smooth points with ρ ≥ 48.19° − α_R
   (12.9° at 3/8, 18.2° at 1/3, → 24.09° as r ↓ 3/10). Near 3/10 these are near-contacts whose partners sit at nearly the
   maximal angle α_R from the radial direction on opposite sides: the spherical (ssd-type) structure of D13.
   Conclusion: Mid4-low ≈ D13 plus compactness; nothing non-spherical is needed to explain the difficulty there.
4. **Theorem E is finite-only (proved, L5).** Mid4 reduces to complete bodies, which have no virtual points.
5. **Mid4-upper, r ∈ [0.3427, 3/8].** Finite spherical sets split (sph, B5). Open: non-spherical sets and all compact
   sets. By Theorem L only diametral pairs of non-smooth points with ρ ≥ 12.9° matter; contacts with contact-partners are
   the natural ones (contact pair: radial normal + partner direction already 2α_R ≥ 60° apart at r ≥ 1/3).
   Rules found so far (crux, numerical): type 4 cap + 4 contact cylinders for r ≥ 0.368; type 5 below 3/8 open.

Recommendations (for TREE/NOGO, orchestrator's call):
- NOGO (numerical): P9/P12 simplex fans with rotation and/or apex: blocked by one set at r ≈ 0.306; spherical sets suffice.
- TREE: Mid4-low depends on D13; D13 (sph) should be reopened as the Mid4-low node, not parked.
- TREE: Theorem L + L9 as the framework for K-dependent rules: only big–big pairs need rule design.
