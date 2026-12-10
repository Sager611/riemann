# Theory (agent a research track): aligned frame for general configurations; equivariant frames of S3×S2-symmetric configurations

Labels: **proved** (proof below, fresh reviewer pending), **certified** (exact rational computation with two independent verifiers).
Setting (as open5, KKM.md): H = {x ∈ ℝ⁵ : Σx = 0} ≅ ℝ⁴; U_t = e_t − 𝟙/5 (regular frame, |U_t|² = 4/5, ⟨U_s, U_t⟩ = −1/5); contacts
p_0..p_4 ∈ H, |p_t|² = R, 0 = Σ λ_t p_t with λ_t > 0 (five-contact normal form); cells C_s(b) = {x : ⟨x, v_s⟩ + b_s ≥ ⟨x, v_t⟩ + b_t ∀t}.
FS_al (open5 KKM_ALIGNED.md): frame v_t = Q*U_t with Q* maximising Φ(Q) = Σ_t ⟨Q U_t, p̂_t⟩ over orthogonal maps Q of H (p̂_t = p_t/√R);
offsets b chosen after seeing K. (The frame as a set does not depend on the labelling: relabelling p by π replaces Q* by Q*P_π⁻¹, where
P_π is the isometry permuting the U_t; the set {Q*P_π⁻¹U_t} = {Q*U_t}.)

## Lemma AL′ (proved; generalises open5's Lemma AL)
Let M = Σ_t p_t U_tᵀ, viewed as a map H → H (M𝟙 = 0 and M(H) ⊆ H since p_t ∈ H). If M is symmetric and positive definite on H, then
Q = id is the unique maximiser of Φ; hence the FS_al frame of the contacts is exactly U.
*Proof.* Φ(Q) = R^{-1/2} Σ_t p_tᵀ Q U_t = R^{-1/2} tr(Q Σ_t U_t p_tᵀ) = R^{-1/2} tr(Q Mᵀ) = R^{-1/2} tr(Q M). Write M = Σ_i μ_i e_i e_iᵀ with
an orthonormal eigenbasis e_1..e_4 of H and μ_i > 0. Then tr(QM) = Σ_i μ_i ⟨e_i, Q e_i⟩ ≤ Σ_i μ_i = tr(M), since |⟨e_i, Qe_i⟩| ≤ 1; equality
forces ⟨e_i, Qe_i⟩ = 1, i.e. Qe_i = e_i for every i, i.e. Q = id. ∎
*Remark (search normal form, not used by the certificates).* For any affinely independent p ∈ H⁵, A = Σ_t (p_t − p̄)U_tᵀ = M is nonsingular
on H; with the polar decomposition M = W S (W orthogonal, S symmetric PD) the rotated contacts Wᵀp_t have M′ = WᵀM = S. So every
configuration is congruent to one whose FS_al frame is exactly U: fixing the frame to U loses nothing.

## Lemma EQ+ (proved): the S3×S2-invariant regular frames
G = S3 × S2 acts on H by permuting the coordinates {0, 2, 4} (S3) and {1, 3} (S2; τ = (1 3)). H = E ⊕ W ⊕ S with E = ℝe,
e = (2, −3, 2, −3, 2) (trivial), W = {x : x_1 = x_3 = 0, x_0 + x_2 + x_4 = 0} (standard representation of S3, S2 trivial), S = ℝs,
s = e_1 − e_3 (sign of S2, S3 trivial). Put w_k = 3e_k − (e_0 + e_2 + e_4) (k ∈ {0, 2, 4}; |w_k|² = 6, ⟨w_j, w_k⟩ = −3, σw_k = w_σ(k)).
**Claim.** A regular frame (five vectors of equal length ℓ, pairwise inner products −ℓ²/4) in H that is G-invariant as a set is, up to a
positive factor, one of the four frames F(σ_a, σ_b) (σ_a, σ_b ∈ {±1}):
f_k = 2(σ_a e + 5σ_b w_k) (k = 0, 2, 4), f_1 = 3(−σ_a e + 5s), f_3 = 3(−σ_a e − 5s)  (all |f|² = 720, ⟨f_i, f_j⟩ = −180).
F(+,+) = 30U, F(−,−) = −30U.
*Proof.* G permutes the frame; a frame vector f lies in Fix(G_f). Orbit sizes divide 12 and sum to 5: 1⁵, 2·1³, 2²·1, 3·1², 3·2, 4·1.
(i) Fix(G) = E (W has no S3-fixed vector; τ negates s). Two frame vectors in E are f, −f with inner product −ℓ² ≠ −ℓ²/4: at most one
orbit of size 1. This excludes 1⁵, 2·1³, 3·1².
(ii) 4·1: the stabiliser of a size-4 orbit has order 3, so it is A3 × 1, Fix(A3 × 1) = E ⊕ S; with the fixed vector in E all five frame
vectors lie in the plane E ⊕ S, but a regular frame spans H. Excluded.
(iii) Subgroups of order 6: S3 × 1 (Fix = E ⊕ S), A3 × S2 (Fix = E), Δ = {(σ, sgn σ)} (contains A3, and ((0 2), τ) acts by −1 on S:
Fix = E). In 2²·1 all five vectors lie in E ⊕ S: excluded.
(iv) 3·2. The size-2 orbit has stabiliser of order 6; if its Fix is E = Fix(G), its vectors are G-fixed and the orbit has size 1, not 2
(reviewer's shortcut); so the stabiliser is S3 × 1 and
the orbit is {g, τg} with g = γê + δŝ, τg = γê − δŝ, δ ≠ 0 (hats: unit vectors). The size-3 orbit has a stabiliser of order 4, a conjugate of
⟨(0 2), τ⟩ with Fix = E ⊕ ℝw_4, so the orbit is {αê + βŵ_k : k = 0, 2, 4} (S3 permutes the w_k). With ℓ = 1, ⟨ê, ŵ_k⟩ = ⟨ê, ŝ⟩ = ⟨ŵ_k, ŝ⟩ = 0,
⟨ŵ_j, ŵ_k⟩ = −1/2: α² + β² = 1, α² − β²/2 = −1/4 ⇒ α² = 1/6, β² = 5/6; γ² + δ² = 1, γ² − δ² = −1/4 ⇒ γ² = 3/8, δ² = 5/8; αγ = −1/4 ⇒
γ = −1/(4α). The sign of δ only swaps g and τg, leaving σ_a = sgn α, σ_b = sgn β: four frames; multiplying by 12√5 gives the integral
form above (αê = σ_a e/(6√5), βŵ_k = 5σ_b w_k/(6√5), γê = −σ_a e/(4√5), δŝ = ±5s/(4√5)). ∎
**Equivariance.** A frame-selection rule V (regular frame chosen from the contact SET) is *equivariant* if V(gP) = gV(P) for every isometry
g fixing 0 (frames as sets of directions, up to a common positive factor). The Procrustes rule FS_al is equivariant (Φ is invariant under
simultaneous rotation; the maximiser is unique when M is nonsingular). If gP = P for all g ∈ G (G realised by the coordinate permutations,
which are isometries of H), then V(P) = gV(P) is G-invariant, hence one of the four F(σ_a, σ_b).

## Theorem EQ+ (certified; extends open5's Theorem EQ, whose last D5 witness has R = 8523/25000 = 0.34092)
At each of six exact S3×S2-symmetric configurations (five of them in R5) (contacts p_k = a e + b w_k, p_{1,3} = c e ± d s, rational a, b, c, d), each of the four
frames F(σ_a, σ_b) has an exact KKM witness: offsets b* and ten points x_s, y_s ∈ H ∩ ℚ⁵ with |x_s − y_s| = 1, x_s, y_s strictly inside
cell s, all 15 points (contacts included) pairwise ≤ 1, the ten points strictly inside B(0, √R), λ > 0. By KKM (iii) every apex and every
tie-breaking leaves a unit pair in one part. Hence **every equivariant regular-fan selection with apex chosen per K fails** there.
| set | R | d = dist(0, ∂conv p) | λ_min | in R5? |
|---|---|---|---|---|
| certs/eq/E1b_cert_*.json | ≈ 0.348499999999 | 0.100 | 0.160 | yes (0.301 < r < 0.369) |
| certs/eq/E2_cert_*.json | ≈ 0.356499999999 | 0.083 | 0.142 | yes |
| certs/eq/E3_cert_*.json | ≈ 0.362500000000 | 0.030 | 0.141 | yes |
| certs/eq/E5_cert_*.json | ≈ 0.368600988038 | 0.020 | 0.133 | yes (r − d² < 0.369) |
| certs/eq/E6_cert_*.json | ≈ 0.369999999999 | 0.012 | 0.130 | yes (r < 77/208; r − d² ≈ 0.36985 < 0.37 and d > 0.0054: no SNAP strip, exact) |
| certs/eq/E4_cert_*.json | ≈ 0.374450000001 | 0.010 | 0.126 | NO (SNAP strip r − d² ≥ 0.37, d < 0.0139; T4h′/Lemma P) |

Exact R: the field R of each certificate (rational); decimals above are rounded.
Verifiers: verify_sym.py (Fractions; explicit frame list) and verify_sym2.py (integers; frame regular + G-invariant as a set, four
pairwise different frames modulo a common positive factor per configuration; both parse JSON numbers exactly, require T2 = 1 and exit 1
on incomplete groups): 24/24 each, python -O; mutations rejected (mutate_sym.py). Reproduce: symscan.py (grid),
symjoint.py (frontier), eqplus.py (exact configuration + four blockers + cert_sym.py).
