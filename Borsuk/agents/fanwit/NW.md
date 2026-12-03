# NW — no finite-witness theorem for fully set-dependent fans (agent fanwit, 3 Dec 2026)

Labels: **proved** (paper proof below), **certified** (exact or interval computation, script named), **numerical**.

## Answer (brief items 1–3)
1. **Item 1 is false, for every N.** The KKM 10-point theorem (open5, KKM.md) does not extend to frames whose rotation is chosen
   after seeing K. The round 3-sphere S_R ⊂ ℝ⁴ blocks every fan (Q, b) at level T_R = R√(10/3), but no finite subset of S_R (no finite
   subset of the ball B̄_R at all) does (Theorem NW). For R = 1/2 (diameter 1): T = √(5/6) = 0.912871.
2. **The obstruction lives inside the open rows.** At every crux configuration of the brief that our construction fits — three
   contacts at r = 1/3, four regular contacts at r = 1/3, regular five-contact sets for every r ∈ [0.3, 3/8], and 10 of open5's 13
   exact five-contact configurations (0.30 ≤ r ≤ 0.371, incl. adv036 and drq_0.371) — the set "contacts ∪ a 3-sphere of radius
   ρ ≤ 1 − √r" is admissible, has fan threshold exactly ρ√(10/3) and no finite subset attains it (Corollary NWC; certified).
3. **Item 3 (barrier, explicit family).** Finite nets K_n of these spheres (64n³ + 16n points, explicit) block every fan, every
   tie-breaking, at a level T_n ↑ T_R, while their blocking subsets must grow without bound (explicitly ≥ c·n^{3/2} in the ball case).
4. **What survives (proved):** a robust witness lemma (Theorem RW): blocking with cells enlarged by γ is witnessed by ≤ 10·|F_δ| points
   if cells are enlarged by γ + √(5/2)·R·δ, F_δ a δ-net of O(4). Any such reduction needs N ≥ c(R/δ′)^{3/2}; the net gives
   N ≈ 2.7·10⁶·δ⁻⁶ (10¹⁴ points at δ′ = 0.05). So no finite certificate of practical size comes from witnesses: item 2 (exact N-point
   blockers or certified non-existence at the crux points) cannot be carried out; fully set-dependent fans stay open (never blocked
   numerically, no finite reduction), and a proof must control capacity globally (UB(1) type, parked).

## Setting (as in KKM.md)
u_0, …, u_4 ∈ ℝ⁴ unit, ⟨u_s, u_t⟩ = −1/4 (s ≠ t). A *fan* is F = (Q, b) ∈ O(4) × ℝ⁵ with closed cells
C_s(F) = {x : ⟨x, Qu_s⟩ + b_s ≥ ⟨x, Qu_t⟩ + b_t ∀t}. With b_t = −⟨c, Qu_t⟩ this is the central fan c + QC_s⁰ with apex c,
C_s⁰ := C_s(I, 0); every b is of this form up to an additive constant (KKM.md). K compact *blocks F at level T* if some closed cell
C_s(F) contains x, y ∈ K with |x − y| ≥ T; *K blocks at level T* if it blocks every fan; β(K) := sup{T : K blocks at level T}
= inf_F max_s diam(K ∩ C_s(F)) (K blocks at level β(K): the diameters of the compact sets K ∩ C_s(F) are attained).
The brief's item 1: "K blocks at level T ⇒ some K′ ⊆ K with |K′| ≤ N blocks at level T". For fixed Q, KKM gives N = 10.

Facts used. (M) *Monotonicity* (KKM (ii)): if b_s − b*_s ≥ b_t − b*_t for all t then C_s(Q, b) ⊇ C_s(Q, b*); with interiors,
int C_s(Q, b*) ⊆ int C_s(Q, b), and a point of int C_s(F) = {all inequalities t ≠ s strict} lies in no other closed cell.
(G) C_0⁰ = {As : s ∈ ℝ⁴, s ≥ 0}, A = [w_1 … w_4], w_a = −u_a; indeed ⟨As, u_0 − u_t⟩ = (5/4)s_t. Gram AᵀA = (5I − J)/4, so
|Az|² = z̄² + (5/4)|z°|² (z̄ = Σz/4, z° = z − z̄𝟙), ‖A‖² = 5/4, and |Az| ≥ Σz/4 for z ≥ 0. The symmetry group of {u_t} (S₅, orthogonal)
moves C_0⁰ to every C_s⁰, so all cell statements below hold for every s.
Critical points: ŵ_ab := −(u_a + u_b)/√(3/2) (unit; 10 points, {a, b} ⊂ [5]); ŵ_ab ∈ C_s⁰ iff s ∉ {a, b}; ⟨ŵ_ab, ŵ_cd⟩ = −2/3 for
disjoint pairs, so |Rŵ_ab − Rŵ_cd| = R√(10/3) =: T_R.

## Lemma Chord (proved; the identity is M1.md's Lemma C (1))
Let x = As, y = At ∈ C_0⁰ with |x|, |y| ≤ R; ℓ = |x − y|, p = s + t, q = s − t, e = 2R² − |x|² − |y|² ≥ 0,
σ = |p°|² + s·t + (4/5)q̄² ≥ 0. Then **ℓ² = (10/3)R² − (5/3)e − (5/6)σ**. Hence ℓ ≤ T_R, with equality iff {x, y} = {Rŵ_ab, Rŵ_cd},
{a, b} ⊔ {c, d} = {1, 2, 3, 4}.
*Proof.* m = (x + y)/2 = Ap/2. By (G): 4|m|² = p̄² + (5/4)|p°|², ℓ² = q̄² + (5/4)|q°|², and |p|² − |q|² = 4 s·t with |z|² = 4z̄² + |z°|²;
eliminating |q°|² gives 4|m|² − ℓ²/5 = σ. The parallelogram law gives 4|m|² = 2|x|² + 2|y|² − ℓ² = 4R² − 2e − ℓ²; combine.
Equality forces e = 0 (|x| = |y| = R) and σ = 0: p = λ𝟙 (λ > 0, else x = y = 0), s·t = 0 with s, t ≥ 0 (disjoint supports covering
{1..4}), Σs = Σt; so s = λ𝟙_{a,b}, t = λ𝟙_{c,d}, x = λ(w_a + w_b) = Rŵ_ab, y = Rŵ_cd. ∎

## Lemma Near (proved; quantitative localisation)
If x, y ∈ C_0⁰ ∩ B̄_R, ℓ² ≥ (10/3)R² − g and 0 < g ≤ R²/51, then for some partition {a, b} ⊔ {c, d} = {1, 2, 3, 4}:
|x − Rŵ_ab| ≤ h(g) and |y − Rŵ_cd| ≤ h(g), where **h(g) := 2√(3g) + R − √(R² − 3g/5)**.
*Proof.* By Lemma Chord, (5/3)e + (5/6)σ ≤ g, so e ≤ 3g/5, |p°|², s·t ≤ 6g/5 and |q̄| ≤ √(3g/2). Let μ_k = min(s_k, t_k); then
μ_k² ≤ s_k t_k, so Σμ_k² ≤ s·t, Σμ_k ≤ 2√(s·t). Let A′ = {k : s_k ≥ t_k}, ε_k = ±1 (k ∈ A′ / ∉ A′). Since |s_k − t_k| = p_k − 2μ_k,
4q̄ = Σs − Σt = p̄Σε + Σε_k p°_k − 2Σε_k μ_k, so |p̄Σε| ≤ 4|q̄| + 2|p°| + 4√(s·t) ≤ 11.4717√g. On the other hand ℓ² ≤ (5/4)|q|²
≤ (5/4)|p|² = 5p̄² + (5/4)|p°|², so p̄² ≥ (2/3)R² − g/2. If |A′| ≠ 2 then |Σε| ≥ 2 and p̄ ≤ 5.7358√g, i.e. (2/3)R² − g/2 ≤ 32.90g,
impossible for g ≤ R²/51. So A′ = {a, b}. For k ∈ A′, s_k = p_k − μ_k; for k ∉ A′, s_k = μ_k; hence
|s − p̄𝟙_{A′}|² ≤ 2|p°|² + 2Σμ_k² ≤ 2σ ≤ 12g/5 and |x − p̄(w_a + w_b)| ≤ ‖A‖·√(12g/5) = √(3g). As |p̄(w_a + w_b)| = p̄√(3/2) and
√(R² − 3g/5) ≤ |x| ≤ R, |p̄(w_a + w_b) − Rŵ_ab| ≤ √(3g) + R − √(R² − 3g/5). Same for y with t and {c, d} = complement. ∎

## Theorem NW (proved)
Let S_R = {|x| = R} ⊂ ℝ⁴, T_R = R√(10/3).
**(a)** β(S_R) = β(B̄_R) = T_R: every fan has a closed cell containing a pair of S_R at distance T_R.
**(b)** Every finite K′ ⊂ B̄_R has β(K′) < T_R. So S_R blocks at level T_R and no finite subset does: item 1 fails for every N.
**(c)** If K′ ⊂ B̄_R has N points, 0 < g ≤ R²/51, h = h(g) < R, φ := 2 arcsin(h/(2√(R(R − h)))) and 10N·A(φ) < 1, where
A(φ) = (φ − sin φ cos φ)/π ≤ 2φ³/(3π) is the Haar measure of a cap of angular radius φ on S³, then β(K′)² < (10/3)R² − g.
Examples (R = 1/2): every ≤ 30-point set in B̄_{1/2} has β < √(5/6 − 10⁻³) = 0.912323; every ≤ 1,264-point set has
β < √(5/6 − 10⁻⁴) = 0.912816. Asymptotically N ≳ c·g^{−3/2}.
**(d)** If K ⊂ S_R is ε-dense in S_R (every point of S_R within ε of K) and ε ≤ 0.244R, then for every fan F and every assignment of
the points of K to closed cells containing them, some part contains two points at distance ≥ T_R − 9.26ε.
**(e) Explicit family.** K_n := {Rz/|z| : z ∈ ℤ⁴, max_i |z_i| = n} has 64n³ + 16n points and is ε_n-dense with ε_n ≤ 0.8955R/n
(n ≥ 2), so by (d) it blocks every fan, every tie-breaking, at T_n := R(√(10/3) − 8.29/n) (n ≥ 4). By (c) with
g_n = (10/3)R² − T_n², every subset of K_n — indeed every set of B̄_R — with fewer than 1/(10A(φ(g_n))) points fails to block at T_n;
this bound grows like c·n^{3/2} (c ≈ 7·10⁻⁵) for n ≥ 1544. *Blocking sets must grow without bound.*
*Proof.* (a) Given F = (Q, b), compare with b* = 0 (apex 0): s = argmax_t b_t satisfies (M), so C_s(F) ⊇ QC_s⁰ ∋ RQŵ_ab, RQŵ_cd
({a, b, c, d} = [5] ∖ {s}), at distance T_R. Upper bound: for F = (Q, 0), Lemma Chord bounds every cell ∩ B̄_R by T_R.
(b) For x ∈ K′ with |x| = R and a critical point m, {Q : Q⁻¹x = m} is a coset of an O(3) (dimension 3 < 6); points with |x| < R are
never critical. Take Q outside this finite union of nowhere dense closed sets and b = 0. A pair of K′ in a common cell QC_s⁰ is not a
critical pair, so (Lemma Chord) its distance is < T_R; K′ is finite, so max_s diam(K′ ∩ C_s(Q, 0)) < T_R.
(c) Q Haar on O(4). For x ∈ K′ and each of the 10 critical points m, Q⁻¹x is uniform on the sphere of radius |x|. If |x| < R − h,
|Q⁻¹x − m| > h. Otherwise |Q⁻¹x − m| ≤ h forces 4|x|R sin²(φ′/2) = |Q⁻¹x − m|² − (R − |x|)² ≤ h² for the angle φ′ between them,
i.e. φ′ ≤ φ: probability ≤ A(φ). With 10N·A(φ) < 1 some Q has all |Q⁻¹x − m| > h; by Lemma Near (cell s, critical points ŵ_ab with
a, b ≠ s) every same-cell pair of the central fan (Q, 0) has ℓ² < (10/3)R² − g. The numbers: g = 10⁻³, R = 1/2: h = 0.110145,
φ = 0.250128, A ≤ 0.003321; g = 10⁻⁴: h = 0.034701, φ = 0.071960, A ≤ 7.907·10⁻⁵.
(d) Work in cell 0 (symmetry) at ŵ_12. Unit normals n_t = (u_0 − u_t)/√(5/2): ⟨ŵ_12, n_3⟩ = ⟨ŵ_12, n_4⟩ = 0, ⟨ŵ_12, n_1⟩ =
⟨ŵ_12, n_2⟩ = 1.25/√3.75 = 0.6455. Let ê be the unit vector along the part of w_3 + w_4 orthogonal to ŵ_12; ⟨ê, n_3⟩ = ⟨ê, n_4⟩ = √3/2,
⟨ê, n_1⟩ = ⟨ê, n_2⟩ = 1/√3. For z_τ = cos τ ŵ_12 + sin τ ê, the ball B(Rz_τ, R(√3/2) sin τ) lies in C_0⁰ (τ ≤ 0.6). Choose
sin τ = 4ε/(√3R): a point x′ ∈ K within ε of Rz_τ lies in int C_0⁰ and |x′ − Rŵ_12| ≤ ε + Rτ ≤ 4.628ε; likewise y′ near Rŵ_34. For
any fan, the cell s of (a) has int C_s(F) ⊇ int QC_s⁰ ∋ x′, y′ (after rotation), so every tie-breaking puts x′, y′ into part s, and
|x′ − y′| ≥ T_R − 9.26ε. (e) Covering radius: for unit u let v = nu/‖u‖_∞ and round the three non-maximal coordinates: |z − v| ≤ √3/2,
|v| ≥ n, angle ≤ arcsin(√3/(2n)) ≤ 1.034·√3/(2n) (n ≥ 2); |K_n| = (2n + 1)⁴ − (2n − 1)⁴. ∎
Check (numerical, sph_check.py): opposite-edge midpoints at distance 0.912871 in one cell; random finite subsets of S_{1/2} with
N = 30 / 100 / 300 points admit central fans with max cell diameter 0.686 / 0.808 / 0.850.

## Corollary NWC — the obstruction inside the open rows (proved + certified)
**Lemma CS (contact–sphere).** Fan with apex c₀ and rotation Q; point p with d = |p − c₀| > 0, q̂ = (p − c₀)/d in int(c₀ + QC_s⁰);
m := min_{a ≠ s} ⟨q̂, −Qu_a⟩, L := m if m ≥ 0, 4m if m < 0. If d² < (10/3)ρ² and d² + ρ² − 2dρL < (10/3)ρ², then
|p − x| < ρ√(10/3) for every x ∈ B̄(c₀, ρ) ∩ (c₀ + QC_s⁰).
*Proof.* x = c₀ + λŷ, λ ∈ [0, ρ], ŷ = Σμ_a w_a/|Σμ_a w_a| (μ ≥ 0, w_a = −Qu_a): ⟨q̂, Σμ_a w_a⟩ ≥ mΣμ_a and Σμ_a/4 ≤ |Σμ_a w_a| ≤ Σμ_a
(G), so ⟨q̂, ŷ⟩ ≥ L. |p − x|² ≤ d² + λ² − 2dλL is convex in λ, below (10/3)ρ² at λ = 0 and λ = ρ. ∎
**Corollary NWC.** Let contacts p_t (|p_t|² = r, 0 in the relative interior of their hull, pairwise ≤ 1) and c₀, ρ, Q satisfy
(1) |c₀| + ρ < √r and |p_t − c₀| + ρ ≤ 1 with equality for some t; (2) every p_t lies in the interior of a cell of the fan (Q, apex c₀)
and satisfies Lemma CS there; (3) contacts sharing a cell are < ρ√(10/3) apart. Then K = {p_t} ∪ S(c₀, ρ) is admissible for the
configuration (diam K = 1, smallest ball B(0, √r), exactly these contacts) and **β(K) = ρ√(10/3), not attained by any finite subset**;
its grid nets (contacts ∪ c₀ + ρK_n/R) block every fan, every tie-breaking, at ρ(√(10/3) − 8.29/n), and for every N their blocking
subsets have more than N points once n is large.
*Proof.* ≥: (a) for S(c₀, ρ) (apex c₀ as b*). ≤ and non-attainment: (1)–(3) are strict, continuous in Q, so they hold on an open set
U ∋ Q; for Q′ ∈ U the fan (Q′, apex c₀) has: sphere pairs ≤ ρ√(10/3) (Lemma Chord), contact–sphere pairs < (CS), contact pairs
separated or < (3). For finite K′ ⊂ K choose Q′ ∈ U avoiding the critical points of K′ ∩ S(c₀, ρ) as in (b). Growth: β is upper
semicontinuous on K^N (limits of blocking N-tuples block: cells are closed), so s_N := max{β(K′) : K′ ⊆ K, |K′| ≤ N} exists and is
< ρ√(10/3); the nets exceed s_N for large n. ∎
**Certified instances** (crux_check.py: exact sympy; fivec_check.py, fivec_check2.py: Procrustes + Nelder–Mead search, then a rational
Cayley rotation checked in mpmath interval arithmetic, 60 digits):

| configuration | r | c₀, ρ | level ρ√(10/3) | margin (min L − κ) |
|---|---|---|---|---|
| three contacts (unit equilateral triangle) | 1/3 | 0, 1 − 1/√3 | 0.771649 | exact; L ≥ 0, ρ² > 1/7 |
| four regular contacts | 1/3 | 0, 1 − 1/√3 | 0.771649 | exact; L ≥ 0, ρ² > 1/7 |
| five regular contacts | every r ∈ [3/10, 3/8] (exact at 3/10, 9/25, 37/100, 3/8) | 0, 1 − √r | 0.8257 … 0.7077 | exact; L = 1/4 |
| open5 PowK: nearreg030, fr0305, fr031, fr032, bulk0333, nearreg0333, fr0345, adv0355, adv036 | 0.300 … 0.360 | 0, 1 − √r | 0.8257 … 0.7303 | ≥ 0.109 (interval) |
| drq_0.371 (λ_min 0.064) | 0.371 | off-centre, ρ = 1 − max|p_t − c₀| | 0.6845 | 0.0050 (interval) |
| drq03705, drq03705b, fr037 | 0.37 | — | — | not found (best −0.02 … −1.1) |

Here κ = (d² − (7/3)ρ²)/(2dρ); "exact" rows: frame given explicitly in crux_check.py (three contacts: Qu_i = √(5/6)p̂_i + n/√6,
i = 0, 1, 2; four contacts: Qu_0 ⊥ the contacts' 3-flat, Qu_a = (√15/4)p̂_a − Qu_0/4).
So the witness theorem fails in the closure of Open3, of Open4 and of Open5 (at its bulk and adversarial configurations).

## Theorem RW — robust witnesses (proved) and their size
C_s^{+γ}(Q, b) := {x : ⟨x, Q(u_s − u_t)⟩ + b_s − b_t ≥ −γ ∀t ≠ s} (cells enlarged by γ ≥ 0).
**Theorem RW.** Let K ⊂ B̄(0, R) be compact, F ⊂ O(4) finite with every Q ∈ O(4) within operator distance δ of F. If for every (Q, b)
some C_s^{+γ}(Q, b) contains a pair of K at distance ≥ T, then some K′ ⊆ K with |K′| ≤ 10|F| has the same property with γ replaced
by γ′ = γ + √(5/2)·R·δ. Contrapositive (the finite reduction): if every ≤ 10|F|-point subset of K has a fan whose γ′-enlarged cells
contain no pair at distance ≥ T, then K has a fan whose γ-enlarged (γ = 0: closed) cells contain none.
*Proof.* Fixed Q: KKM.md's proof runs verbatim for enlarged cells (closedness; monotonicity (ii); face condition with
M > (4/5)(L + γ): on b_t = −M some b_u ≥ M/4 and ⟨x, v_t − v_u⟩ + b_t − b_u ≤ L − 5M/4 < −γ), giving b* and ≤ 10 points w(Q) ⊆ K
that γ-block every (Q, b). Let K′ = ∪_{Q₀∈F} w(Q₀). Given (Q, b), pick Q₀ ∈ F, ‖Q − Q₀‖ ≤ δ; w(Q₀) γ-blocks (Q₀, b) in some cell s,
and |⟨x, (Q − Q₀)(u_s − u_t)⟩| ≤ Rδ|u_s − u_t| = √(5/2)Rδ for |x| ≤ R, so C_s^{+γ}(Q₀, b) ∩ B̄_R ⊆ C_s^{+γ′}(Q, b). ∎
**Size.** Via SO(4) = {x ↦ pxq̄ : p, q unit quaternions}, ‖Q_{p,q} − Q_{p′,q′}‖ ≤ |p − p′| + |q − q′|, so two δ/2-nets of S³
(e.g. K_n with 0.8955/n ≤ δ/2) give |F| ≤ 2(64n³ + 16n)² ≈ 2.7·10⁵·δ⁻⁶: N = 10|F| ≈ 2.7·10⁶·δ⁻⁶, e.g. 1.7·10¹⁴ at δ′ = 0.05.
**Lower bound.** For subsets of B̄_R no reduction of this shape can use fewer than c(R/δ′)^{3/2} points: S_R blocks with closed cells at
T_R, while δ′-enlarged central cells are the cones −(4δ′/5)Qu_s + QC_s⁰, so the proof of (c) (radius R + 4δ′/5, 30 shifted critical
points) shows that sets of fewer than c(R/δ′)^{3/2} points do not δ′-block at T_R. (Proof sketch; constants not optimised.)
Reading: RW is P14/crux3's "finite family of fans" reduction made exact. Admissible sets block finite families of up to 11 random fans
(crux3, every configuration tested) and 48 Π-rotations (open3b); RW needs the whole δ-net.

## The contact star X₀ = {p₀} ∪ Σ₀ at r = 1/3 (open3b's UB-extremal set; E₁ ≈ 0.40)
- Proved: β(X₀) ≤ √((3 + √3)/6) = 0.888074: the fan with Qu_0 = p̂₀ and apex 0 puts p₀ alone in cell 0 (Σ₀ lies at 120° from p̂₀,
  outside the 75.5° cone) and cuts Σ₀ (a 2-sphere of diameter 1 in the 3-flat x·p̂₀ = −1/(2√3)) by the central regular tetrahedral fan
  of that 3-flat into 4 spherical triangles of angular diameter arccos(−1/√3) = 125.26° (vertex to opposite-side midpoint).
  So fans split the contact star with margin ≥ 11 % although a Haar-random central fan fails on it with probability ≈ 0.40.
- Lower bound β(X₀) ≥ √3/2 (every good fan covers Σ₀ by the 4 cells not containing p₀; one piece has area ≥ π, so angular diameter
  ≥ 120° by the spherical isodiametric inequality — literature input, not re-proved here).
- Proved: if some fan attains β(X₀), no finite subset of X₀ attains it (rotations fixing p̂₀ act simply transitively on pairs of Σ₀ at a
  given distance; pairs at distance β(X₀) inside one piece of an optimal fan form a closed set with empty interior, else that piece would
  contain a longer pair).
- Numerical (xstar.py, 16 Nelder–Mead starts, weak search): no fan better than the tetrahedral one found (best 0.897 vs 0.888).
  A scout's literature claim that the tetrahedral partition of S² has diameter arccos(−1/3) is false (it ignores side midpoints).

## Consequences for the brief and for the ledger
- Item 2 cannot be executed: there is no N. The only exact finite reduction is RW (N ≈ 10⁶–10¹⁴ at useful δ′), i.e. a finite-family
  rule that admissible sets are known to block at the sizes tested.
- Not refuted: fully set-dependent fans may still work on the rows (no admissible set blocks them at 0.95 numerically; contact star
  ≤ 0.888 proved). A proof needs a global capacity statement for admissible sets (UB(1), parked; agents/ub/MACHINERY.md).
- Residual (parked, not refuted by NW): a witness theorem restricted to levels T ≥ T₀ in an open row. It cannot follow from
  KKM-type monotonicity (which holds for all compact sets, where NW refutes the conclusion); it needs an input that fails on symmetric
  continua, e.g. a strictness lemma "at levels ≥ T₀ every admissible K has KKM witnesses with cell margin γ(T₀) > 0" (then RW gives
  N = 10·|F_δ| with δ = γ/(√(5/2)R)). Reopen trigger: such a lemma.
- Suggested NOGO line: "Finite witnesses for fully set-dependent fans (rotation and apex per K; P12): no bound N exists — the 3-sphere of
  radius R blocks every fan at R√(10/3) and no finite subset does; inside the rows (contacts ∪ 3-sphere of radius 1 − √r; three
  contacts and four regular contacts at r = 1/3, regular five contacts, 10 of 13 PowK configurations) — PROVED/CERTIFIED (fanwit NW.md).
  Robust version: ≤ 10·|δ-net of O(4)| points (proved), ≥ c(R/δ′)^{3/2} needed."
- Suggested TREE line (P12): "finite-witness route closed (NW); P12 reduces to a global capacity bound (UB(1)) or a level-restricted
  strictness lemma."

## Reproduce
`uv run --no-project --with numpy python sph_check.py` (sanity checks of (a)–(d));
`uv run --no-project --with numpy --with scipy --with sympy python crux_check.py` (exact: 3-, 4-, regular 5-contact);
`uv run --no-project --with numpy --with scipy --with mpmath python fivec_check.py` (9 PowK configurations, interval);
`… python fivec_check2.py conf_drq0371.json` (off-centre, interval); fivec_check3.py: search with non-injective contact-to-cell
assignment (no certificate; failed on the remaining three); xstar.py: contact-star fan search (numerical).
