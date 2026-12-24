# Three contacts at r = 1/3: every compact admissible set splits

Status: **proved** on paper here, not yet reviewed. Uses [REDUCTION.md](REDUCTION.md) and, in case 3 only, the certified inequality (OSI).

**Theorem.** Every compact admissible X (r = 1/3, three contacts, any cardinality) is a union of five sets of diameter < √3.
**Corollary (uniform margin and band).** There are η > 0 and T < 1 such that every set of diameter √3 whose smallest ball has r ∈ [1/3 − η, 1/3] and three supporting contacts splits into five parts of diameter ≤ T√3. In particular one T < 1 serves all admissible sets at r = 1/3, finite or not. No explicit η or T.
*Proof of the corollary.* Otherwise take closed sets Xₙ with rₙ → 1/3, Tₙ → 1 and no such splitting; move them so that the contacts converge to p₀, p₁, p₂ (REDUCTION of borsukphases4, Corollary 3). A subsequence converges in the Hausdorff metric to a compact admissible X. By the theorem X = C₀ ∪ … ∪ C₄ with diameters ≤ T′√3, T′ < 1. For small ε the closed ε-neighbourhoods of the C’s cover Xₙ for large n and have diameter ≤ T′√3 + 2ε, a contradiction. ∎

The finite rule of REDUCTION §1 is not enough: near pₗ every point must get colour l, since two contacts in the closure of one class give diameter √3. How to pass from "own colour near the contacts" to the four arcs depends on X.

## 0. Tools
Notation of REDUCTION; x = (u, b), coordinates x₀, x₁, x₂ of a. Q(x, x′) = 3 − |x − x′|² = 3a·a′ − δδ′ + 2b·b′ ≥ 0 on X. Two points are *T-far* if |x − x′| > T√3. X splits iff for some T < 1 the T-far graph on X has a proper colouring with five colours. Bearings are in degrees.

- (K) If a closed set of pairs of X contains no unit pair, then for some T < 1 it contains no T-far pair.
- (A) For a unit pair, a·a′ ≤ −b·b′ ≤ |b||b′|. (Non-contacts: Lemma 1 of borsukphases4, (PL); contact pₗ: x_l = 0, b′ = 0.) So a unit pair of non-contacts has both b ≠ 0 and angle > 90°.
- (B) x_l = 1 − |x − pₗ|²/3 ≤ 1. Let τₗ(x) be the sum of the two other coordinates; |x − pₗ|² = 3(τₗ(x) − δ) ≤ 3τₗ(x), δ ≤ τₗ(x).
- **Tangential directions.** Θₗ is the set of θ for which there are q_ν ∈ X, q_ν → pₗ, b(q_ν) ≠ 0, b/|b| → e(θ), τₗ(q_ν)/|b(q_ν)| → 0. Θₗ is closed.
- (H) If θ ∈ Θₗ and x ∈ Tₗ ∩ X, then b_x·e(θ) ≥ 0. *Proof.* 0 ≤ Q(x, q_ν) ≤ 3τₗ(q_ν) + 2b_x·b(q_ν); divide by |b(q_ν)|.
- (N₀) If Θₗ = ∅, there is c₀ > 0 with τₗ(q) ≥ c₀|b_q| for all q ∈ X. *Proof.* Otherwise τₗ(q_ν)/|b(q_ν)| → 0 for some q_ν; then τₗ(q_ν) → 0, so q_ν → pₗ by (B), and a limit direction lies in Θₗ.

Call Θₗ *dense* if it is nonempty and no complementary arc is longer than 90°, *gapped* if it is nonempty and not dense. If some Θₗ is gapped we are in case 1. Otherwise each is empty or dense, and two of them are of the same kind: both dense (case 2) or both empty (case 3).

## 1. One Θₗ is gapped
Let i = l and let j, k be the other indices. Let (θ, θ′) be a complementary arc of Θᵢ longer than 90°, with θ, θ′ ∈ Θᵢ. Choose σ with max(θ, θ′ − 180) < σ < θ′ − 90 and s = σ − 90. Then A₂ = [σ, σ + 90] is disjoint from Θᵢ, and A₁ = [σ − 90, σ] lies in the open half circle opposite to θ′. By (H):
(1) no point of Tᵢ ∩ X with b ≠ 0 has its bearing in A₁.

*Rule.* Parameters 0 < ϱᵢ ≤ ϱ ≤ 1/4 and T < 1. Nⱼ, Nₖ are the points of X within ϱ of pⱼ, pₖ, Nᵢ those within ϱᵢ of pᵢ; Nₗ gets l. Every other point is put into one arc containing its bearing, points with b = 0 into A₁. A₃ gets 3, A₄ gets 4. A point of A₁ gets i unless it is T-far from a point of Nᵢ; a point of A₂ gets k unless it is T-far from a point of Nₖ; these exceptions (*blocked* points) get j.

*Claim: for suitable ϱ, then ϱᵢ, then T, no T-far pair has one colour.* Fix ϱ, ϱᵢ and suppose there is such a pair for T_ν → 1. Limits of points outside the N’s are at distance ≥ ϱᵢ or ≥ ϱ from the contacts, so they are not contacts. Two points of one arc, or a pair with a limit b = 0, are excluded by (A); pairs with Nᵢ, Nₖ of colour i, k are excluded by the rule. So a limit is one of
 (α) y, bearing in A₂, with unit partners in Nₖ and in Nⱼ;
 (β) x, b = 0 or bearing in A₁, with unit partners in Nᵢ and in Nⱼ;
 (γ) a unit pair x, y of such points, x with a unit partner in Nᵢ, y with one in Nₖ.
Points q ∈ Nₗ have q_l ≥ 1/2. In (α), (A) gives y_k, y_j ≤ 2ϱ|b_y|, so 0 < τᵢ(y) ≤ 4ϱ|b_y|. If this happened for arbitrarily small ϱ, such y would tend to pᵢ and give an element of Θᵢ in A₂. So fix ϱ for which (α) is impossible, whatever ϱᵢ ≤ ϱ is.
If (β) or (γ) happened for ϱᵢ → 0, x would tend to some x° ∈ Tᵢ, not a contact, with b(x°) = 0 by (1), and x°_j, x°_k > 0 (REDUCTION, Lemma 2). In (β) the limit partner q° ∈ Nⱼ violates (A), since x°_j q°_j > 0. In (γ), (A) in the limit forces y → pᵢ, and min(x_j, x_k) τᵢ(y) ≤ |b_x||b_y| with b_x → 0 shows that the y are tangential with bearings in A₂, a contradiction. So for small ϱᵢ nothing remains. ∎

## 2. Θᵢ and Θₖ are dense
By (H) and density, a point of (Tᵢ ∪ Tₖ) ∩ X with b ≠ 0 does not exist. So ω(t) := min{1, xᵢ, xₖ : x ∈ X, |b_x| ≥ t} is positive for t > 0; it does not decrease in t.

**Constants.** r₀ = 1/10, β₁ = 1/20, Δ = 180/1300 (so sin Δ < β₁² = 0.0025), Δ₁ = 75Δ > 10°, ν₁ = r₀²/6, β₂ = (ν₁/2)·min(β₁, r₀²/12, ω(β₁)). Bₗ = {x ∈ X : |x − pₗ| ≤ r₀}; on Bₗ x_l ≥ 0.99 and δ < 1/2. u₀ = ω(β₂)/2, u_{n+1} = (1/2)min(uₙ, ω(uₙ)).

**Unit pairs.**
(U1) If y ∈ Bᵢ ∪ Bₖ and |b_x| ≥ t, then |b_y| ≥ 0.99ω(t). In particular a partner in Bᵢ ∪ Bₖ of a point with |b| ≥ β₂ has |b| > u₀, and one of a point with |b| ≥ uₙ has |b| > u_{n+1}.
(U2) If y ∈ Bᵢ ∪ Bₖ, z ∈ Bⱼ, |b_z| ≤ β₁, then y_j ≤ 1.1β₁|b_y|.
(U3) Let x lie outside all Bₗ with |b_x| ≤ β₂, and let x_h be a smallest coordinate. Then every partner x′ lies in B_h; if h ∈ {i, k}, then x′_j ≤ β₁|b_x′|; if h = j, then |b_x′| < β₁.
*Proof.* All by (A). (U1) x_l y_l ≤ |b_y|, l = i or k. (U2) 0.99y_j ≤ β₁|b_y|. (U3) Each x_l ≤ 1 − r₀²/3 and their sum is ≥ 1, so the two coordinates other than x_h are ≥ ν₁. For l ≠ h: x′_l ≤ (β₂/ν₁)|b_x′|. So |x′ − p_h|² ≤ 3τ_h(x′) ≤ 6β₂/ν₁ ≤ r₀²/4. The case h ∈ {i, k} follows from β₂ ≤ ν₁β₁. If h = j and |b_x′| ≥ β₁, then x′ᵢ ≥ ω(β₁) > β₂/ν₁, a contradiction. ∎

**Colours outside Bᵢ ∪ Bₖ and for large |b|.** Colours c₀, c₁, c₂, c₃ and j; i and k are two of the c’s, named below. *Arc rule* with start ψ₁: cₙ on [ψ₁ + 90n, ψ₁ + 90(n + 1)].
- outside all Bₗ: arc rule if |b| > β₂; if |b| ≤ β₂, colour j when h ∈ {i, k} and colour i when h = j (h as in (U3));
- Bⱼ: j if |b| ≤ β₁, arc rule otherwise; Bᵢ ∪ Bₖ: arc rule if |b| > u₀.
- Bᵢ ∪ Bₖ with |b| ≤ u₀: colours c₀, …, c₃ as below; colour j only for points with z_j > 2β₁|b_z|.
By (A), (U1)–(U3) no unit pair of one colour involves a point outside Bᵢ ∪ Bₖ: arc-rule points of one colour lie in one closed 90° arc; partners in Bᵢ ∪ Bₖ of arc-rule points outside have |b| > u₀; the other statements are (U2), (U3).

**States.** For ψ₁ ≤ ψ₂ ≤ ψ₁ + 180 the state (ψ₁, ψ₂) is

| | c₀ | c₁ | c₂ | c₃ |
|---|---|---|---|---|
| Bᵢ | [ψ₁, ψ₂] | [ψ₂, ψ₁ + 180] | [ψ₁ + 180, ψ₂ + 180] | [ψ₂ + 180, ψ₁ + 360] |
| Bₖ | [ψ₂ − 90, ψ₁ + 90] | [ψ₁ + 90, ψ₂ + 90] | [ψ₂ + 90, ψ₁ + 270] | [ψ₁ + 270, ψ₂ + 270] |

Both rows cover the circle. Each Bₖ-arc [v − 90, u + 90] is the set of bearings within 90° of the whole Bᵢ-arc [u, v] above it. So points of Bᵢ and Bₖ of one colour have angle ≤ 90°, and no state has a unit pair of one colour. (ψ₁, ψ₁ + 90) is the arc rule. In state (ψ₁, ψ₁ + 180) Bᵢ needs only c₀, c₂ and Bₖ only c₁, c₃; in state (ψ₁, ψ₁) Bᵢ needs only c₁, c₃ and Bₖ only c₀, c₂. From there on Bᵢ and Bₖ may take one colour each. So we name i = c₀, k = c₁ in the first case and i = c₁, k = c₀ in the second.
**It remains to move ψ₂ from ψ₁ + 90 to ψ₁ + 180 or to ψ₁ in steps Δ while |b| decreases.**

**Critical points of a step.** Let S = [ψ, ψ + Δ]. Critical are the y ∈ Bᵢ with bearing in S ∪ (S + 180) and the x ∈ Bₖ with bearing in (S + 90) ∪ (S + 270). The states (ψ₁, ψ) and (ψ₁, ψ + Δ) agree on all other points. On the critical bearings S, S + 180, S + 90, S + 270 the first state gives c₁, c₃, c₂, c₀, the second c₀, c₂, c₁, c₃. A critical point z is *low* if z_j ≤ 2β₁|b_z|, otherwise *high*.
Step up: old state (ψ₁, ψ) for large |b|, new state (ψ₁, ψ + Δ) for small |b|. If z is new, z′ is old and both have the same colour, the table gives θ_z − θ_z′ ∈ [90 − Δ, 90 + Δ]; for a unit pair the difference is in (90, 90 + Δ]. Write z → z′ in this case (*up-link*). Step down: the same with −; *down-links* have θ_z′ − θ_z ∈ (90, 90 + Δ].

**Choice of T.** Only finitely many uₙ are used; let u be the last. Each of the following statements excludes a closed set of pairs without unit pairs, so by (K) it holds for T-far pairs when T is close to 1: the angle is > 90° if both |b| ≥ u; (U1) with t = β₂ and t = uₙ; y_j < 2β₁|b_y| in (U2) and in the case h ∈ {i, k} of (U3), if |b_y| ≥ u; the first and the last statement of (U3); no pair inside one Bₗ. So the colours outside Bᵢ ∪ Bₖ and the states are free of T-far pairs of one colour. Also let 3(1 − T²) ≤ u² sin Δ. Then
(2) for a T-far critical pair z ∈ Bᵢ, z′ ∈ Bₖ: a·a′ ≤ (3/2) sin Δ |b||b′|.
Indeed δ, δ′ ≤ 1/2 give a·a′ ≥ δδ′ ((PL), step 3), so 2a·a′ ≤ 3a·a′ − δδ′ = −2b·b′ + Q, with −b·b′ ≤ sin Δ |b||b′| and Q ≤ u² sin Δ.
(3) Two high critical points are never T-far: z_j z′_j > 4β₁²|b||b′| contradicts (2).

**Shells.** A shell consists of 20 consecutive steps of the sequence; write its levels t₀ < t₁ < … < t₂₀. By (U1) links change the level index by at most one: if |b_z| ≥ t_{q+1}, then |b_z′| > t_q.

**Lemma 1 (step).** If no up-chain z₀ → z₁ → … of low critical points in the shell leads from |b| ≤ t₃ to |b| ≥ t₁₆, then the step up across S can be made inside the shell.
*Proof.* Non-critical points keep their colour. Low critical points are new if an up-chain (possibly of length 0) starting at |b| ≤ t₃ reaches them, otherwise old. High critical points are new for |b| ≤ t₂, old for |b| > t₁₇, and get j in between. New points have |b| < t₁₆ or are high with |b| ≤ t₂. Suppose z new, z′ old are T-far with one colour, so z → z′. Both low: z′ would be new. Both high: (3). z high, z′ low: |b_z| ≤ t₂, so |b_z′| < t₃ and z′ is new. z low, z′ high: |b_z′| > t₁₇, so |b_z| > t₁₆. Colour j: two high points, (3); points outside Bᵢ ∪ Bₖ have only low partners by (U2), (U3); high points of other shells are not reached by (U1). At the lower end all points with |b| ≤ t₂ are new, at the upper end all with |b| > t₁₇ are old, so the shells above and below fit. ∎
The same holds for steps down with down-chains.

**Lemma 2 (no coexistence).** Let ψ, ψ′ be at distance ≥ Δ₁ modulo 180. In one shell there are not both an up-chain for [ψ, ψ + Δ] and a down-chain for [ψ′, ψ′ + Δ], each of low critical points and leading from |b| ≤ t₃ to |b| ≥ t₁₆.
*Proof.* Let z₀, …, z_N be the up-chain and z′₀, …, z′_{N′} the down-chain; drop the first point if necessary, so that z₀, z′₀ ∈ Bᵢ and |b| < t₄ there. Write sₙ = |b(zₙ)|, s′ₘ = |b(z′ₘ)|. Bearings are θₙ = θ° − 90n + eₙ and θ′ₘ = θ°′ + 90m + e′ₘ with θ° ∈ {ψ, ψ + 180}, θ°′ ∈ {ψ′, ψ′ + 180} and errors in [0, Δ]. Let D = θ° − θ°′, so |sin D| ≥ sin 10°. For n + m odd, zₙ and z′ₘ lie in different balls, and −cos(θₙ − θ′ₘ) is −sin D for n + m ≡ 1 and sin D for n + m ≡ 3 modulo 4, up to an error below 0.003. So for one residue q ∈ {1, 3}
 −b(zₙ)·b(z′ₘ) ≥ (1/10)sₙs′ₘ whenever n + m ≡ q (mod 4).
Take such n, m and let y ∈ Bᵢ, x ∈ Bₖ be the two points. Q ≥ 0 gives (1/5)|b_x||b_y| ≤ 3a_x·a_y ≤ 3(xᵢ + y_k) + 12β₁²|b_x||b_y|, because yᵢ, x_k ≤ 1 and both are low. By (2), applied to y and either neighbour in its chain, y_k ≤ 1.6 sin Δ |b_y| m_y, where m_y is the least |b| of its neighbours; likewise xᵢ ≤ 1.6 sin Δ |b_x| m_x. As 12β₁² = 0.03 and sin Δ < 0.0025, 0.17|b_x||b_y| ≤ 0.012(|b_y|m_y + |b_x|m_x), so |b_x| ≤ m_y/7 or |b_y| ≤ m_x/7. In terms of n, m, with Λ = 7:
 (I) Λs′ₘ ≤ min s_{n±1}, or (II) Λsₙ ≤ min s′_{m±1} (existing neighbours).
Put ρ = t₉. The index of the level grows by at most one per link, so sₙ < ρ for n ≤ 4 and s′ₘ < ρ for m ≤ 4, while s′ₘ ≥ ρ for m ≥ N′ − 3. Let n be the first index with sₙ ≥ ρ; n ≥ 5. For the least m ≥ 0 with n + m ≡ q, m ≤ 3, (II) fails because s′_{m+1} < ρ ≤ sₙ; so (I). For the largest such m ≤ N′, (I) fails because s_{n−1} < ρ ≤ s′ₘ; so (II). Hence there is m with (I) at (n, m) and (II) at (n, m + 4).
(I) at (n, m) passes to (n − 1, m + 1): (II) there would give Λs_{n−1} ≤ s′ₘ ≤ s_{n−1}/Λ. In the same way it passes to (n − 2, m + 2) and (n − 3, m + 3). So Λs′_{m+3} ≤ s_{n−2}. (II) at (n, m + 4) gives Λsₙ ≤ s′_{m+3}. Together Λ²sₙ ≤ s_{n−2} < ρ ≤ sₙ, a contradiction. ∎

**End of case 2.** Use the first 1301·650 shells and then T as above; the sequence uₙ and T do not depend on ψ₁. In every shell either no sector is blocked for steps down (type 0), or some sector [ψ′, ψ′ + Δ] is, and then by Lemma 2 only sectors at distance < Δ₁ from ψ′ are blocked for steps up (type ψ′). There are 1300 sectors modulo 180, so 1301 types, and 650 = 90/Δ shells have the same type.
Type 0: take ψ₁ = 0 and make the 650 steps down from ψ₂ = 90 to ψ₂ = 0 in these shells.
Type ψ′: take ψ₁ = ψ′ + Δ₁ − 90. The sectors between ψ₁ + 90 = ψ′ + Δ₁ and ψ₁ + 180 start at distance ≥ Δ₁ from ψ′ modulo 180, because Δ₁ + 90 ≤ 180 − Δ₁. Make the 650 steps up.
In shells that are not used the state is constant. After the last step Bᵢ gets i and Bₖ gets k. No T-far pair has one colour. ∎

## 3. Θᵢ = Θₖ = ∅
By (N₀) there is c₀ ∈ (0, 1] with τᵢ(q), τₖ(q) ≥ c₀|b_q| for all q ∈ X.

*Rule at phase s*, parameters ϱᵢ, ϱⱼ, ϱₖ < c₀/4 and T < 1: as in REDUCTION §1 with Nₗ (points within ϱₗ of pₗ, colour l) in place of the contacts. Points with b = 0 go to A₁. A₃ gets 3, A₄ gets 4. A point of A₁ gets i unless it is T-far from a point of Nᵢ (blocked); a point of A₂ gets k unless it is T-far from a point of Nₖ (blocked), then j. A blocked point of A₁ gets 4 if it is T-far from a point of Nⱼ or from a blocked point of A₂, otherwise j.
Suppose X does not split. For fixed s and ϱ’s let T → 1. As in case 1 a limit of T-far pairs of one colour is one of
 (J) y, bearing in A₂, with unit partners in Nₖ and Nⱼ;
 (P) x, bearing in A₁, with unit partners in Nᵢ, w with bearing in A₄, and either a point of Nⱼ or a y with bearing in A₂ that has a unit partner in Nₖ.
By (A) partners in Nₗ give a coordinate ≤ 2ϱₗ|b|. So (J) gives 0 < τᵢ(y) < c₀|b_y|, and (P) with Nⱼ gives 0 < τₖ(x) < c₀|b_x|; both are impossible. Hence for every s and all ϱ’s there is a unit path w–x–y with bearings in A₄, A₁, A₂, off the N’s, x with a unit partner in Nᵢ, and y_k ≤ 2ϱₖ|b_y|.

**First limit, ϱᵢ → 0, ϱⱼ = ϱₖ = ϱ fixed.** x tends to a non-contact x ∈ Tᵢ ∩ X. For q = y or w put 𝐧(q) = (bearing φ; cⱼ, cₖ, d) = (φ; q_j/|b|, q_k/|b|, δ/|b|). By (A), min(x_j, x_k)(cⱼ + cₖ) ≤ |b_x|, and 0 ≤ d ≤ cⱼ + cₖ, so these data converge as well, also when q → pᵢ. For t ∈ Tᵢ ∩ X, Q(t, q)/|b_q| = 3(t_jcⱼ + t_kcₖ) − δ_t d + 2b_t·e(φ) ≥ 0, and this passes to the limit F(t) ≥ 0. At x the same expression is −3xᵢqᵢ/|b_q| ≤ 0 before the limit, so F(x) = 0. In the coordinates of REDUCTION, Lemma 2, F(t) = Z_t[cⱼ + cₖR + (cⱼ + cₖ − d)m + 2P·e(φ)]. So with η = φ(y) − 180, ω = φ(w) + 90 there are numbers p, q ≥ 0, 0 ≤ ε ≤ p + q, and p′, q′, ε′ likewise, such that for all non-contacts t ∈ Tᵢ ∩ X
 (y) 2P_t·e(η) ≤ p + qR_t + εm_t, (w) 2P_t·e(ω + 90) ≤ p′ + q′R_t + ε′m_t, with equality at t = x;
 q ≤ 2ϱ, p + q ≥ c₀, p′ + q′ ≥ c₀.
The right sides are positive at x, so η ≤ s ≤ ω < θₓ < η + 90 as in REDUCTION, Lemma 4, and the same x, (y), (w) serve all phases of [η, ω]. Call this a ϱ-path at s.

**Second limit, ϱ → 0.** For ϱ ≤ c₀/8: (y) at x gives 2|P| ≥ p ≥ c₀/2. Since x_j = τₖ(x) ≥ c₀|b_x| and x_j > δ, |P| = |b_x|/(3x_j − δ) ≤ 1/(2c₀). By (Q) of REDUCTION, R ≥ 3|P|² ≥ 3c₀²/16. So p, qR, p′, q′R ≤ 1/c₀, and all data stay in a compact set, with m ∈ [0, 1/2] and R ∈ (0, ∞], R = ∞ iff m = 1/2. Let 𝒵 be the set of all limits of ϱ-paths at phases s_ν with ϱ_ν → 0. 𝒵 is compact, has an element at every phase, and an element at s is also one at every phase of its [η, ω]. For z, z′ ∈ 𝒵 (data of z, point of z′):
 (Y) 2P′·e(η) ≤ p + εm′, p ≥ c₀/2, 0 ≤ ε ≤ p, with equality for z′ = z;
 (W) 2P′·e(ω + 90) ≤ p′ + q′R′ + ε′m′, with equality for z′ = z; here q′R′ = 0 if q′ = 0, and q′ = 0 if R = ∞ at z.
*Proof.* Let z′ be the limit of ϱ-paths with points t_μ ∈ Tᵢ ∩ X and z that of ϱ_ν-paths. Fix μ. (y) of the ν-th path at t_μ has q_νR(t_μ) ≤ 2ϱ_νR(t_μ) → 0. Let ν → ∞, then μ → ∞: this is (Y). Equality: 2P_ν·e(η_ν) ≥ p_ν + ε_νm_ν. (W) in the same order of limits. If R = ∞ at z, then q′_ν = O(1/R_ν) → 0, and 2P_ν·e(ω_ν + 90) ≥ p′_ν + ε′_νm_ν gives equality. ∎
So thick partners leave no trace: every limit path is exact. Again η ≤ s ≤ ω < θ < η + 90, since the right sides are positive.

**Conclusion.** REDUCTION §4–5 applies to 𝒵 in place of the served points of a finite set. (1 + ϑm) with ϑ = ε/p ∈ [0, 1] replaces Lemma 3(a). Let b be an element with least R; it exists by compactness. Persistence holds by the property of [η, ω]. Changes for R = ∞ (m = 1/2, the largest value):
- (T2), and the last clause of (A), when R_t = ∞: q′ = 0 at t, so (W) gives (P′ − P_t)·e(ω_t + 90) ≤ (ε′/2)(m′ − m_t) ≤ 0 for b and for c; so ν_t ≥ 0 and ν_t ≥ (P_c − b)·e(90 − β), and α ≤ 1.
- (T3) concerns m_t < m_b, so R_b ≤ R_t < ∞. In the last clause of (A) with R_t < ∞, m_c, m_b ≤ m_t < 1/2, so all R are finite.
All quotients of values μ ∈ [1, 3/2] are ≤ 3/2, and M ≤ 3/(2μ_b). (OSI) is certified on these closed ranges, for μ_b ∈ [1, 3/2] including both ends. Theorem 9 gives the contradiction. ∎
