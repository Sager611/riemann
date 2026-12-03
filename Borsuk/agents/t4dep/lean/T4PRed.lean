import L7T4

/-! # T4PRed: Theorem B(0.365) reduced to direction certificates on cone-simplices (agent t4dep)

Contact-frame power-diagram rules (Borsuk/agents/t4dep/BAND.md, ENGINE.md). Coordinates as lean6's T4Red: aco p o x j =
⟨x - o, p 0 - p (j+1)⟩, z = ⟨x - o, n⟩. A halfspace is Σ_j c_j aco_j + m z + κ ≥ 0; folding its multiplier μ into the direction
turns lean6's Lemma D4 into the bound GbP. Vertex reduction over a cone-simplex: the Gram matrix of the contacts is the
β-combination of the vertex Gram matrices E_v, and r ≤ Σ_v β_v r_v from 2⟨g, ε_v⟩ - gᵀE_v g ≤ 4 r_v (φ-bound). -/

namespace T4P
open T4Red T4Red.L6
open scoped InnerProductSpace

/-! ## 1. Halfspaces and the generalized Lemma D4 -/

/-- Real halfspace data: Σ_j c_j aco_j(x) + m ⟨x - o, n⟩ + κ ≥ 0. -/
structure HSR where
  c : Fin 3 → ℝ
  m : ℝ
  κ : ℝ

noncomputable def hsVal (p : Fin 4 → E) (o n : E) (H : HSR) (x : E) : ℝ :=
  ∑ j, H.c j * aco p o x j + H.m * ⟪x - o, n⟫_ℝ + H.κ

/-- Lemma D4 bound with the halfspace multipliers μ folded into the direction. -/
noncomputable def GbP (M : Fin 3 → Fin 3 → ℝ) (r : ℝ) (H : Fin 5 → HSR) (θ μ : Fin 5 → ℝ) (d : Fin 3 → ℝ) (dz : ℝ) : ℝ :=
  Gb M r 0 0 (fun j => d j + ∑ h, μ h * (H h).c j) (dz + ∑ h, μ h * (H h).m) θ 0 0 0 + ∑ h, μ h * (H h).κ

/-- **Lemma D4 with halfspaces.** -/
theorem lemmaD4P (p : Fin 4 → E) (o n x : E) (r : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hn : ‖n‖ = 1) (hpn : ∀ a, ⟪p a - o, n⟫_ℝ = 0)
    (hxo : dist x o ^ 2 ≤ r) (hxp : ∀ a, dist x (p a) ≤ 1) (H : Fin 5 → HSR)
    (hH : ∀ h, 0 ≤ hsVal p o n (H h) x) (d : Fin 3 → ℝ) (dz : ℝ) (θ μ : Fin 5 → ℝ) (hθ : ∀ k, 0 ≤ θ k)
    (hΘ : 0 < ∑ k, θ k) (hμ : ∀ h, 0 ≤ μ h) :
    ∑ j, d j * aco p o x j + dz * ⟪x - o, n⟫_ℝ ≤ GbP (Gm p) r H θ μ d dz := by
  have h1 := lemmaD4 p o n x r 0 0 hr hn hpn hxo hxp (fun j => d j + ∑ h, μ h * (H h).c j)
    (dz + ∑ h, μ h * (H h).m) θ 0 0 0 hθ (fun j => by simp) (by simp) (by simp) (Or.inl hΘ)
  have hsum : 0 ≤ ∑ h, μ h * hsVal p o n (H h) x := Finset.sum_nonneg fun h _ => mul_nonneg (hμ h) (hH h)
  have e : ∑ j, (d j + ∑ h, μ h * (H h).c j) * aco p o x j + (dz + ∑ h, μ h * (H h).m) * ⟪x - o, n⟫_ℝ
      = ∑ j, d j * aco p o x j + dz * ⟪x - o, n⟫_ℝ + ∑ h, μ h * hsVal p o n (H h) x - ∑ h, μ h * (H h).κ := by
    simp only [hsVal, Fin.sum_univ_three, Fin.sum_univ_five]
    ring
  unfold GbP
  linarith

/-! ## 2. Vertex matrices: Sylvester, the φ-bound, β-combinations -/

theorem qf3_symm' (M : Fin 3 → Fin 3 → ℝ) (hM : ∀ j k, M j k = M k j) (x y : Fin 3 → ℝ) :
    qf3 M x y = qf3 M y x := by
  simp only [qf3, Fin.sum_univ_three, hM 1 0, hM 2 0, hM 2 1]
  ring

/-- **Sylvester (3×3).** Leading minors > 0 ⇒ positive definite. -/
theorem syl_pd (M : Fin 3 → Fin 3 → ℝ) (hM : ∀ j k, M j k = M k j) (h0 : 0 < M 0 0)
    (h1 : 0 < M 0 0 * M 1 1 - M 0 1 * M 0 1)
    (h2 : 0 < M 0 0 * (M 1 1 * M 2 2 - M 1 2 * M 1 2) - M 0 1 * (M 0 1 * M 2 2 - M 1 2 * M 0 2)
      + M 0 2 * (M 0 1 * M 1 2 - M 1 1 * M 0 2)) (x : Fin 3 → ℝ) :
    0 ≤ qf3 M x x ∧ (qf3 M x x = 0 → x = 0) := by
  set A := M 0 0
  set m11 := M 0 0 * M 1 1 - M 0 1 * M 0 1
  set m12 := M 0 0 * M 1 2 - M 0 1 * M 0 2
  set dt := M 0 0 * (M 1 1 * M 2 2 - M 1 2 * M 1 2) - M 0 1 * (M 0 1 * M 2 2 - M 1 2 * M 0 2)
      + M 0 2 * (M 0 1 * M 1 2 - M 1 1 * M 0 2)
  have key : A * m11 * qf3 M x x = m11 * (A * x 0 + M 0 1 * x 1 + M 0 2 * x 2) ^ 2 + (m11 * x 1 + m12 * x 2) ^ 2
      + A * dt * x 2 ^ 2 := by
    simp only [qf3, Fin.sum_univ_three, A, m11, m12, dt, hM 1 0, hM 2 0, hM 2 1]
    ring
  have hAm : 0 < A * m11 := mul_pos h0 h1
  have t1 := mul_nonneg h1.le (sq_nonneg (A * x 0 + M 0 1 * x 1 + M 0 2 * x 2))
  have t2 := sq_nonneg (m11 * x 1 + m12 * x 2)
  have t3 := mul_nonneg (mul_nonneg h0.le h2.le) (sq_nonneg (x 2))
  refine ⟨?_, fun hq => ?_⟩
  · by_contra hneg
    have : A * m11 * qf3 M x x < 0 := mul_neg_of_pos_of_neg hAm (lt_of_not_ge hneg)
    linarith
  · rw [hq, mul_zero] at key
    have e3 : A * dt * x 2 ^ 2 = 0 := by linarith
    have e2 : (m11 * x 1 + m12 * x 2) ^ 2 = 0 := by linarith
    have e1 : m11 * (A * x 0 + M 0 1 * x 1 + M 0 2 * x 2) ^ 2 = 0 := by linarith
    have z2 : x 2 = 0 := by
      have := (mul_eq_zero.mp e3).resolve_left (mul_pos h0 h2).ne'
      exact pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this
    have z1 : x 1 = 0 := by
      have h := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp e2
      rw [z2, mul_zero, add_zero] at h
      exact (mul_eq_zero.mp h).resolve_left h1.ne'
    have z0 : x 0 = 0 := by
      have h := (mul_eq_zero.mp e1).resolve_left h1.ne'
      have h' := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp h
      rw [z1, z2, mul_zero, mul_zero, add_zero, add_zero] at h'
      exact (mul_eq_zero.mp h').resolve_left h0.ne'
    funext j
    fin_cases j
    · exact z0
    · exact z1
    · exact z2

/-- **φ-bound.** E symmetric psd, E g₀ = ε (ε = diag E), g₀·ε ≤ 4 r ⇒ 2⟨g, ε⟩ - gᵀEg ≤ 4 r for all g. -/
theorem phi_bound (M : Fin 3 → Fin 3 → ℝ) (hM : ∀ j k, M j k = M k j) (hpsd : ∀ x, 0 ≤ qf3 M x x)
    (g0 : Fin 3 → ℝ) (r : ℝ) (hg : ∀ j, ∑ k, M j k * g0 k = M j j) (hr : ∑ j, g0 j * M j j ≤ 4 * r)
    (g : Fin 3 → ℝ) : 2 * ∑ j, g j * M j j - qf3 M g g ≤ 4 * r := by
  have h := hpsd (fun j => g j - g0 j)
  have e1 : qf3 M (fun j => g j - g0 j) (fun j => g j - g0 j)
      = qf3 M g g - 2 * ∑ j, g j * (∑ k, M j k * g0 k) + ∑ j, g0 j * (∑ k, M j k * g0 k) := by
    simp only [qf3, Fin.sum_univ_three, hM 1 0, hM 2 0, hM 2 1]
    ring
  simp only [hg] at e1
  linarith

/-- The β-combination of the vertex matrices. -/
theorem qf3_bary (β : Fin 7 → ℝ) (Ev : Fin 7 → Fin 3 → Fin 3 → ℝ) (x y : Fin 3 → ℝ) :
    qf3 (fun j l => ∑ v, β v * Ev v j l) x y = ∑ v, β v * qf3 (Ev v) x y :=
  qf3_sum β Ev x y

theorem GbP_bary (β : Fin 7 → ℝ) (hβ : ∑ v, β v = 1) (Ev : Fin 7 → Fin 3 → Fin 3 → ℝ) (rv : Fin 7 → ℝ)
    (H : Fin 5 → HSR) (θ μ : Fin 5 → ℝ) (d : Fin 3 → ℝ) (dz : ℝ) :
    GbP (fun j l => ∑ v, β v * Ev v j l) (∑ v, β v * rv v) H θ μ d dz = ∑ v, β v * GbP (Ev v) (rv v) H θ μ d dz := by
  unfold GbP
  rw [Gb_bary β hβ Ev rv]
  rw [Finset.sum_congr rfl fun v _ => mul_add (β v) _ _, Finset.sum_add_distrib, ← Finset.sum_mul, hβ, one_mul]

theorem GbP_mono_r (M : Fin 3 → Fin 3 → ℝ) (r r' : ℝ) (H : Fin 5 → HSR) (θ μ : Fin 5 → ℝ) (d : Fin 3 → ℝ) (dz : ℝ)
    (hθ : ∀ k, 0 ≤ θ k) (hrr : r ≤ r') : GbP M r H θ μ d dz ≤ GbP M r' H θ μ d dz := by
  unfold GbP
  have := Gb_mono_r M r r' 0 0 (fun j => d j + ∑ h, μ h * (H h).c j) (dz + ∑ h, μ h * (H h).m) θ 0 0 0 hθ hrr
  linarith

/-! ## 3. Good directions -/

/-- A good direction for a piece (halfspaces H) of a cone (vertex matrices Ev, radius bounds rv). -/
def DirGoodP (Ev : Fin 7 → Fin 3 → Fin 3 → ℝ) (rv : Fin 7 → ℝ) (H : Fin 5 → HSR) (d : Fin 3 → ℝ) (dz : ℝ) : Prop :=
  ∃ (θ₁ μ₁ θ₂ μ₂ : Fin 5 → ℝ), (∀ k, 0 ≤ θ₁ k) ∧ 0 < ∑ k, θ₁ k ∧ (∀ h, 0 ≤ μ₁ h) ∧
    (∀ k, 0 ≤ θ₂ k) ∧ 0 < ∑ k, θ₂ k ∧ (∀ h, 0 ≤ μ₂ h) ∧
    ∃ (c : Fin 7 → Fin 3 → ℝ) (cz : Fin 7 → ℝ), ∀ v, qf3 (Ev v) (c v) (c v) + cz v ^ 2 ≤ 1 ∧
      GbP (Ev v) (rv v) H θ₁ μ₁ d dz + GbP (Ev v) (rv v) H θ₂ μ₂ (fun j => -d j) (-dz)
        < qf3 (Ev v) (c v) d + cz v * dz

theorem GbP_smul (M : Fin 3 → Fin 3 → ℝ) (r : ℝ) (H : Fin 5 → HSR) (θ μ : Fin 5 → ℝ) (d : Fin 3 → ℝ) (dz t : ℝ)
    (ht : 0 < t) :
    GbP M r H (fun k => t * θ k) (fun h => t * μ h) (fun j => t * d j) (t * dz) = t * GbP M r H θ μ d dz := by
  unfold GbP
  have e1 : (fun j => t * d j + ∑ h, t * μ h * (H h).c j) = fun j => t * (d j + ∑ h, μ h * (H h).c j) := by
    funext j
    rw [mul_add, Finset.mul_sum]
    exact congrArg _ (Finset.sum_congr rfl fun h _ => by ring)
  have e2 : t * dz + ∑ h, t * μ h * (H h).m = t * (dz + ∑ h, μ h * (H h).m) := by
    rw [mul_add, Finset.mul_sum]
    exact congrArg _ (Finset.sum_congr rfl fun h _ => by ring)
  have e3 : ∑ h, t * μ h * (H h).κ = t * ∑ h, μ h * (H h).κ := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun h _ => by ring
  have hG := Gb_smul M r 0 0 (fun j => d j + ∑ h, μ h * (H h).c j) (dz + ∑ h, μ h * (H h).m) θ 0 0 0 t ht
  have hz : (fun j : Fin 3 => t * (0 : Fin 3 → ℝ) j) = 0 := by funext j; simp
  rw [hz, mul_zero] at hG
  rw [e1, e2, e3, hG]
  ring

theorem dirGoodP_smul (Ev : Fin 7 → Fin 3 → Fin 3 → ℝ) (rv : Fin 7 → ℝ) (H : Fin 5 → HSR) (d : Fin 3 → ℝ)
    (dz t : ℝ) (ht : 0 < t) (h : DirGoodP Ev rv H d dz) : DirGoodP Ev rv H (fun j => t * d j) (t * dz) := by
  obtain ⟨θ₁, μ₁, θ₂, μ₂, h1, h2, h3, h4, h5, h6, c, cz, hc⟩ := h
  refine ⟨fun k => t * θ₁ k, fun h => t * μ₁ h, fun k => t * θ₂ k, fun h => t * μ₂ h,
    fun k => mul_nonneg ht.le (h1 k), by rw [← Finset.mul_sum]; exact mul_pos ht h2, fun h => mul_nonneg ht.le (h3 h),
    fun k => mul_nonneg ht.le (h4 k), by rw [← Finset.mul_sum]; exact mul_pos ht h5, fun h => mul_nonneg ht.le (h6 h),
    c, cz, fun v => ⟨(hc v).1, ?_⟩⟩
  have e1 : (fun j => -(t * d j)) = (fun j => t * -d j) := by funext j; ring
  have e2 : -(t * dz) = t * -dz := by ring
  rw [e1, e2, GbP_smul _ _ _ _ _ _ _ t ht, GbP_smul _ _ _ _ _ (fun j => -d j) _ t ht, qf3_smul_right]
  have := (hc v).2
  nlinarith

theorem dirGoodP_neg (Ev : Fin 7 → Fin 3 → Fin 3 → ℝ) (rv : Fin 7 → ℝ) (H : Fin 5 → HSR) (d : Fin 3 → ℝ) (dz : ℝ)
    (h : DirGoodP Ev rv H d dz) : DirGoodP Ev rv H (fun j => -d j) (-dz) := by
  obtain ⟨θ₁, μ₁, θ₂, μ₂, h1, h2, h3, h4, h5, h6, c, cz, hc⟩ := h
  refine ⟨θ₂, μ₂, θ₁, μ₁, h4, h5, h6, h1, h2, h3, fun v j => -c v j, fun v => -cz v, fun v => ⟨?_, ?_⟩⟩
  · have e : qf3 (Ev v) (fun j => -c v j) (fun j => -c v j) = qf3 (Ev v) (c v) (c v) := by
      simp only [qf3, Fin.sum_univ_three]; ring
    rw [e, neg_sq]
    exact (hc v).1
  · have e1 : (fun j => -(fun j => -d j) j) = d := by funext j; simp
    have e2 : -(-dz) = dz := neg_neg dz
    rw [e1, e2]
    have e3 : qf3 (Ev v) (fun j => -c v j) (fun j => -d j) = qf3 (Ev v) (c v) d := by
      simp only [qf3, Fin.sum_univ_three]; ring
    rw [e3]
    have := (hc v).2
    linarith


/-! ## 4. The main lemma for one piece -/

/-- e_0, e_1, e_2, n is a basis: every vector is Σ g_j e_j + g_z n. -/
theorem coords4' (p : Fin 4 → E) (n : E) (hn : ‖n‖ = 1) (hevn : ∀ j, ⟪ev p j, n⟫_ℝ = 0)
    (hdef : ∀ g : Fin 3 → ℝ, qf3 (Gm p) g g = 0 → g = 0) (z : E) :
    ∃ (g : Fin 3 → ℝ) (gz : ℝ), ∑ j, g j • ev p j + gz • n = z := by
  let f : Fin 4 → E := Fin.snoc (α := fun _ => E) (ev p) n
  have hli : LinearIndependent ℝ f := by
    rw [Fintype.linearIndependent_iff]
    intro a ha i
    rw [Fin.sum_univ_castSucc] at ha
    simp only [f, Fin.snoc_castSucc, Fin.snoc_last] at ha
    have h3 : a (Fin.last 3) = 0 := by
      have h := congrArg (fun v => ⟪v, n⟫_ℝ) ha
      simp only [inner_add_left, sum_inner, real_inner_smul_left, hevn, mul_zero, Finset.sum_const_zero,
        zero_add, inner_zero_left, real_inner_self_eq_norm_sq, hn, one_pow, mul_one] at h
      exact h
    rw [h3, zero_smul, add_zero] at ha
    have h0 : qf3 (Gm p) (fun j => a j.castSucc) (fun j => a j.castSucc) = 0 := by
      rw [← norm_comb_sq, ha, norm_zero]
      norm_num
    have hz := hdef _ h0
    refine Fin.lastCases ?_ (fun j => ?_) i
    · exact h3
    · exact congrFun hz j
  have hspan := hli.span_eq_top_of_card_eq_finrank (by simp)
  have hz : z ∈ Submodule.span ℝ (Set.range f) := by rw [hspan]; exact Submodule.mem_top
  obtain ⟨a, ha⟩ := (Submodule.mem_span_range_iff_exists_fun ℝ).mp hz
  refine ⟨fun j => a j.castSucc, a (Fin.last 3), ?_⟩
  rw [← ha]
  conv_rhs => rw [Fin.sum_univ_castSucc]
  simp only [f, Fin.snoc_castSucc, Fin.snoc_last]


/-- **Main lemma.** Two points of one piece (body Ω cut by the halfspaces H) of a configuration whose Gram matrix is the
β-combination of the vertex matrices Ev (and r ≤ Σ β_v r_v) are at distance < 1, if all directions are good. -/
theorem pd_dist_lt (Ev : Fin 7 → Fin 3 → Fin 3 → ℝ) (rv : Fin 7 → ℝ) (H : Fin 5 → HSR)
    (hEs : ∀ v j k, Ev v j k = Ev v k j) (hEp : ∀ v x, 0 ≤ qf3 (Ev v) x x)
    (hdir : ∀ (d : Fin 3 → ℝ) (dz : ℝ), (d ≠ 0 ∨ dz ≠ 0) → DirGoodP Ev rv H d dz)
    (p : Fin 4 → E) (o n : E) (r : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r) (hn : ‖n‖ = 1)
    (hpn : ∀ a, ⟪p a - o, n⟫_ℝ = 0) (β : Fin 7 → ℝ) (hβ0 : ∀ v, 0 ≤ β v) (hβ1 : ∑ v, β v = 1)
    (hG : Gm p = fun j l => ∑ v, β v * Ev v j l) (hrb : r ≤ ∑ v, β v * rv v)
    (hdef : ∀ g : Fin 3 → ℝ, qf3 (Gm p) g g = 0 → g = 0)
    (x y : E) (hxo : dist x o ^ 2 ≤ r) (hxp : ∀ a, dist x (p a) ≤ 1) (hxH : ∀ h, 0 ≤ hsVal p o n (H h) x)
    (hyo : dist y o ^ 2 ≤ r) (hyp : ∀ a, dist y (p a) ≤ 1) (hyH : ∀ h, 0 ≤ hsVal p o n (H h) y) :
    dist x y < 1 := by
  have hevn : ∀ j, ⟪ev p j, n⟫_ℝ = 0 := fun j => by
    have e : ev p j = (p j.succ - o) - (p 0 - o) := by simp only [ev]; abel
    rw [e, inner_sub_left, hpn, hpn, sub_zero]
  obtain ⟨d, gz, hg⟩ := coords4' p n hn hevn hdef (y - x)
  have hyx : ∑ j, d j • ev p j - (-gz) • n = y - x := by rw [neg_smul, sub_neg_eq_add]; exact hg
  by_cases hxy : x = y
  · rw [hxy, dist_self]; norm_num
  have hd0 : d ≠ 0 ∨ -gz ≠ 0 := by
    by_contra hc
    rw [not_or, not_not, not_not] at hc
    apply hxy
    rw [hc.1, hc.2] at hyx
    simp only [Pi.zero_apply, zero_smul, Finset.sum_const_zero, sub_zero] at hyx
    exact (sub_eq_zero.mp hyx.symm).symm
  obtain ⟨θ₁, μ₁, θ₂, μ₂, hθ1, hΘ1, hμ1, hθ2, hΘ2, hμ2, c, cz, hc⟩ := hdir d (-gz) hd0
  have hDx := lemmaD4P p o n x r hr hn hpn hxo hxp H hxH d (-gz) θ₁ μ₁ hθ1 hΘ1 hμ1
  have hDy := lemmaD4P p o n y r hr hn hpn hyo hyp H hyH (fun j => -d j) (-(-gz)) θ₂ μ₂ hθ2 hΘ2 hμ2
  -- distance identities
  have haco_e : ∀ z j, aco p o z j = -⟪z - o, ev p j⟫_ℝ := fun z j => by
    unfold aco ev; rw [← inner_neg_right]; congr 1; abel
  have e1 : ∀ j, ⟪y - x, ev p j⟫_ℝ = ⟪y - o, ev p j⟫_ℝ - ⟪x - o, ev p j⟫_ℝ := fun j => by
    rw [← inner_sub_left]; congr 1; abel
  have e2 : ⟪y - x, n⟫_ℝ = ⟪y - o, n⟫_ℝ - ⟪x - o, n⟫_ℝ := by rw [← inner_sub_left]; congr 1; abel
  have hid : dist x y ^ 2 = (∑ j, d j * aco p o x j + (-gz) * ⟪x - o, n⟫_ℝ)
      + (∑ j, (-d j) * aco p o y j + (-(-gz)) * ⟪y - o, n⟫_ℝ) := by
    have h1 : dist x y ^ 2 = ⟪y - x, ∑ j, d j • ev p j - (-gz) • n⟫_ℝ := by
      rw [hyx, real_inner_self_eq_norm_sq, dist_comm, dist_eq_norm]
    rw [h1]
    simp only [inner_sub_right, inner_sum, real_inner_smul_right, e1, e2, haco_e]
    simp only [Fin.sum_univ_three]
    ring
  have hN : dist x y ^ 2 = qf3 (Gm p) d d + (-gz) ^ 2 := by
    rw [dist_comm, dist_eq_norm, ← hyx, norm_sub_sq_real, norm_comb_sq, real_inner_smul_right, sum_inner]
    simp only [real_inner_smul_left, hevn, mul_zero, Finset.sum_const_zero, norm_smul, mul_pow,
      Real.norm_eq_abs, sq_abs, hn, one_pow, mul_one]
    ring
  -- vertex reduction of both bounds
  have hG1 : GbP (Gm p) r H θ₁ μ₁ d (-gz) ≤ ∑ v, β v * GbP (Ev v) (rv v) H θ₁ μ₁ d (-gz) := by
    calc GbP (Gm p) r H θ₁ μ₁ d (-gz) ≤ GbP (Gm p) (∑ v, β v * rv v) H θ₁ μ₁ d (-gz) :=
          GbP_mono_r _ _ _ _ _ _ _ _ hθ1 hrb
      _ = _ := by rw [hG]; exact GbP_bary β hβ1 Ev rv _ _ _ _ _
  have hG2 : GbP (Gm p) r H θ₂ μ₂ (fun j => -d j) (-(-gz))
      ≤ ∑ v, β v * GbP (Ev v) (rv v) H θ₂ μ₂ (fun j => -d j) (-(-gz)) := by
    calc GbP (Gm p) r H θ₂ μ₂ (fun j => -d j) (-(-gz))
        ≤ GbP (Gm p) (∑ v, β v * rv v) H θ₂ μ₂ (fun j => -d j) (-(-gz)) := GbP_mono_r _ _ _ _ _ _ _ _ hθ2 hrb
      _ = _ := by rw [hG]; exact GbP_bary β hβ1 Ev rv _ _ _ _ _
  -- the certificate inequality, averaged over the vertices
  have hlt : ∑ v, β v * (GbP (Ev v) (rv v) H θ₁ μ₁ d (-gz) + GbP (Ev v) (rv v) H θ₂ μ₂ (fun j => -d j) (-(-gz)))
      < ∑ v, β v * (qf3 (Ev v) (c v) d + cz v * (-gz)) := by
    obtain ⟨v₀, hv₀⟩ := Finite.exists_min (fun v => (qf3 (Ev v) (c v) d + cz v * (-gz))
      - (GbP (Ev v) (rv v) H θ₁ μ₁ d (-gz) + GbP (Ev v) (rv v) H θ₂ μ₂ (fun j => -d j) (-(-gz))))
    have hε := sub_pos.mpr (hc v₀).2
    have h1 : ∑ v, β v * ((qf3 (Ev v₀) (c v₀) d + cz v₀ * (-gz))
          - (GbP (Ev v₀) (rv v₀) H θ₁ μ₁ d (-gz) + GbP (Ev v₀) (rv v₀) H θ₂ μ₂ (fun j => -d j) (-(-gz))))
        ≤ ∑ v, β v * ((qf3 (Ev v) (c v) d + cz v * (-gz))
          - (GbP (Ev v) (rv v) H θ₁ μ₁ d (-gz) + GbP (Ev v) (rv v) H θ₂ μ₂ (fun j => -d j) (-(-gz)))) :=
      Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hv₀ v) (hβ0 v)
    rw [← Finset.sum_mul, hβ1, one_mul] at h1
    have e : ∑ v, β v * ((qf3 (Ev v) (c v) d + cz v * (-gz))
          - (GbP (Ev v) (rv v) H θ₁ μ₁ d (-gz) + GbP (Ev v) (rv v) H θ₂ μ₂ (fun j => -d j) (-(-gz))))
        = ∑ v, β v * (qf3 (Ev v) (c v) d + cz v * (-gz))
          - ∑ v, β v * (GbP (Ev v) (rv v) H θ₁ μ₁ d (-gz) + GbP (Ev v) (rv v) H θ₂ μ₂ (fun j => -d j) (-(-gz))) := by
      rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
    linarith
  have hsplit : ∑ v, β v * (GbP (Ev v) (rv v) H θ₁ μ₁ d (-gz) + GbP (Ev v) (rv v) H θ₂ μ₂ (fun j => -d j) (-(-gz)))
      = ∑ v, β v * GbP (Ev v) (rv v) H θ₁ μ₁ d (-gz)
        + ∑ v, β v * GbP (Ev v) (rv v) H θ₂ μ₂ (fun j => -d j) (-(-gz)) := by
    rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
  have h1 : dist x y ^ 2 < ∑ v, β v * (qf3 (Ev v) (c v) d + cz v * (-gz)) := by
    rw [hid]; linarith
  have hcs : ∀ v, (qf3 (Ev v) (c v) d + cz v * (-gz)) ^ 2 ≤ qf3 (Ev v) d d + (-gz) ^ 2 :=
    fun v => cs4 (Ev v) (hEs v) (hEp v) (c v) d (cz v) (-gz) (hc v).1
  have hn2 : ∑ v, β v * (qf3 (Ev v) d d + (-gz) ^ 2) = dist x y ^ 2 := by
    rw [hN, hG, qf3_sum]
    have e : ∑ v, β v * (qf3 (Ev v) d d + (-gz) ^ 2)
        = ∑ v, β v * qf3 (Ev v) d d + (∑ v, β v) * (-gz) ^ 2 := by
      rw [Finset.sum_mul, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
    rw [e, hβ1, one_mul]
  have h2 : (∑ v, β v * (qf3 (Ev v) (c v) d + cz v * (-gz))) ^ 2 ≤ dist x y ^ 2 := by
    calc (∑ v, β v * (qf3 (Ev v) (c v) d + cz v * (-gz))) ^ 2
        ≤ ∑ v, β v * (qf3 (Ev v) (c v) d + cz v * (-gz)) ^ 2 := sq_sum_le _ _ hβ0 hβ1
      _ ≤ ∑ v, β v * (qf3 (Ev v) d d + (-gz) ^ 2) :=
          Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hcs v) (hβ0 v)
      _ = dist x y ^ 2 := hn2
  have hδ := dist_nonneg (x := x) (y := y)
  have hM : 0 < ∑ v, β v * (qf3 (Ev v) (c v) d + cz v * (-gz)) := by
    nlinarith [sq_nonneg (dist x y)]
  have hMd : ∑ v, β v * (qf3 (Ev v) (c v) d + cz v * (-gz)) ≤ dist x y :=
    (pow_le_pow_iff_left₀ hM.le hδ two_ne_zero).mp h2
  nlinarith


/-! ## 5. Configurations: Gram matrices from defects, the radius bound, the cone-simplex -/

/-- Gram matrix (edge vectors from p 0) of a defect vector s (squared edge lengths 1 - s). -/
noncomputable def gramR (s : Fin 6 → ℝ) : Fin 3 → Fin 3 → ℝ := gram3 (fun a b => 1 - s (pairIdx6 a b))

theorem dist_sq_sv (p : Fin 4 → E) (a b : Fin 4) (hab : a ≠ b) : dist (p a) (p b) ^ 2 = 1 - sv p (pairIdx6 a b) := by
  unfold sv
  rcases pair_ends6 a b hab with ⟨h1, h2⟩ | ⟨h1, h2⟩
  · rw [h1, h2]; ring
  · rw [h1, h2, dist_comm]; ring

theorem Gm_eq_gramR (p : Fin 4 → E) : Gm p = gramR (sv p) := by
  funext j k
  rw [Gm_eq_gram3]
  unfold gramR
  exact gram3_congr _ _ (fun a b hab => dist_sq_sv p a b hab) j k

theorem gramR_bary (β : Fin 7 → ℝ) (hβ : ∑ v, β v = 1) (S : Fin 7 → Fin 6 → ℝ) :
    gramR (fun e => ∑ v, β v * S v e) = fun j l => ∑ v, β v * gramR (S v) j l := by
  funext j l
  unfold gramR
  have e : (fun a b => 1 - ∑ v, β v * S v (pairIdx6 a b)) = fun a b => ∑ v, β v * (1 - S v (pairIdx6 a b)) := by
    funext a b
    rw [Finset.sum_congr rfl fun v _ => mul_sub (β v) 1 (S v (pairIdx6 a b)), Finset.sum_sub_distrib]
    simp only [mul_one, hβ]
  rw [e]
  exact gram3_lin β (fun v a b => 1 - S v (pairIdx6 a b)) j l

theorem pairIdx6_symm : ∀ a b : Fin 4, pairIdx6 a b = pairIdx6 b a := by decide

theorem gramR_symm (s : Fin 6 → ℝ) (j k : Fin 3) : gramR s j k = gramR s k j := by
  unfold gramR gram3
  by_cases h : j = k
  · subst h; rfl
  · simp only [h, Ne.symm h, if_false]
    rw [pairIdx6_symm j.succ k.succ]
    ring

/-- Radius facts: r = w'ᵀ G w' and (G w')_j = G_jj / 2 (w' = weights of p 1, p 2, p 3). -/
theorem rad_facts (p : Fin 4 → E) (w : Fin 4 → ℝ) (o : E) (r : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o) :
    r = qf3 (Gm p) (fun j => w j.succ) (fun j => w j.succ) ∧ ∀ j, ∑ k, Gm p j k * w k.succ = Gm p j j / 2 := by
  have hu : o - p 0 = ∑ j, w j.succ • ev p j := by
    have e1 : o - p 0 = ∑ a, w a • (p a - p 0) := by
      simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hw1, one_smul, ho]
    rw [e1, Fin.sum_univ_succ, sub_self, smul_zero, zero_add]
    rfl
  have hPr : ∀ a, ‖p a - o‖ ^ 2 = r := fun a => by rw [← dist_eq_norm]; exact hr a
  refine ⟨?_, fun j => ?_⟩
  · rw [← norm_comb_sq, ← hu, norm_sub_rev, hPr 0]
  · have hin : ⟪o - p 0, ev p j⟫_ℝ = ∑ k, w k.succ * Gm p k j := by
      rw [hu, sum_inner]
      simp only [real_inner_smul_left, Gm]
    have hG : Gm p j j = 2 * ⟪o - p 0, ev p j⟫_ℝ := by
      have e : ev p j = (p j.succ - o) + (o - p 0) := by simp only [ev]; abel
      have h1 : Gm p j j = ‖(p j.succ - o) + (o - p 0)‖ ^ 2 := by rw [Gm, real_inner_self_eq_norm_sq, e]
      have h2 : ⟪o - p 0, ev p j⟫_ℝ = ⟪o - p 0, p j.succ - o⟫_ℝ + ‖o - p 0‖ ^ 2 := by
        rw [e, inner_add_right, real_inner_self_eq_norm_sq]
      rw [h1, norm_add_sq_real, h2, hPr j.succ, norm_sub_rev, hPr 0, real_inner_comm]
      ring
    have hsym : ∀ k, Gm p j k = Gm p k j := fun k => by simp only [Gm]; exact real_inner_comm _ _
    rw [Finset.sum_congr rfl fun k _ => by rw [hsym k, mul_comm], ← hin, hG]
    ring

/-- **r ≤ Σ β_v r_v** from the φ-bounds at the vertices. -/
theorem r_le_bary_P (p : Fin 4 → E) (w : Fin 4 → ℝ) (o : E) (r : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o) (β : Fin 7 → ℝ) (hβ0 : ∀ v, 0 ≤ β v)
    (Ev : Fin 7 → Fin 3 → Fin 3 → ℝ) (rv : Fin 7 → ℝ) (hG : Gm p = fun j l => ∑ v, β v * Ev v j l)
    (hphi : ∀ v (g : Fin 3 → ℝ), 2 * ∑ j, g j * Ev v j j - qf3 (Ev v) g g ≤ 4 * rv v) :
    r ≤ ∑ v, β v * rv v := by
  obtain ⟨hr1, hr2⟩ := rad_facts p w o r hr hw1 ho
  set w' : Fin 3 → ℝ := fun j => w j.succ with hw'
  set g : Fin 3 → ℝ := fun j => 2 * w' j with hg
  have hdiag : ∑ j, w' j * Gm p j j = 2 * r := by
    rw [hr1]
    simp only [qf3]
    rw [Finset.sum_congr rfl fun j _ => by rw [← mul_div_cancel₀ (Gm p j j) (two_ne_zero (α := ℝ)), ← hr2 j]]
    simp only [Fin.sum_univ_three]
    ring
  have h4 : 4 * r = 2 * ∑ j, g j * Gm p j j - qf3 (Gm p) g g := by
    have e1 : ∑ j, g j * Gm p j j = 2 * ∑ j, w' j * Gm p j j := by
      simp only [hg, Fin.sum_univ_three]; ring
    have e2 : qf3 (Gm p) g g = 4 * qf3 (Gm p) w' w' := by
      simp only [hg, qf3, Fin.sum_univ_three]; ring
    rw [e1, e2, hdiag, ← hr1]
    ring
  have hsplit : 2 * ∑ j, g j * Gm p j j - qf3 (Gm p) g g
      = ∑ v, β v * (2 * ∑ j, g j * Ev v j j - qf3 (Ev v) g g) := by
    rw [hG, qf3_sum]
    simp only [Fin.sum_univ_three, Fin.sum_univ_seven]
    ring
  have hle : ∑ v, β v * (2 * ∑ j, g j * Ev v j j - qf3 (Ev v) g g) ≤ ∑ v, β v * (4 * rv v) :=
    Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hphi v g) (hβ0 v)
  have e3 : ∑ v, β v * (4 * rv v) = 4 * ∑ v, β v * rv v := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun v _ => by ring
  linarith

/-- Jung form of the φ-functional: Σ_{a<b} w_a w_b q_ab = Σ_j w'_j E_jj - w'ᵀ E w' (E = gram3 q, Σ w = 1). -/
theorem jung_phi (q : Fin 4 → Fin 4 → ℝ) (hq : ∀ a b, q a b = q b a) (w : Fin 4 → ℝ) (hw1 : ∑ a, w a = 1) :
    ∑ k, w (pa6 k) * w (pb6 k) * q (pa6 k) (pb6 k)
      = ∑ j, w j.succ * gram3 q j j - qf3 (gram3 q) (fun j => w j.succ) (fun j => w j.succ) := by
  simp only [Fin.sum_univ_four] at hw1
  simp only [qf3, gram3, Fin.sum_univ_three, Fin.sum_univ_six, pa6, pb6]
  simp
  linear_combination (w 1 * q 0 1 + w 2 * q 0 2 + w 3 * q 0 3) * hw1 + (w 1 * w 2 / 2) * hq 1 2
    + (w 1 * w 3 / 2) * hq 1 3 + (w 2 * w 3 / 2) * hq 2 3

/-- Gram matrices of defect vectors are positive definite when Sylvester's minors are positive. -/
theorem gram_def_of (β : Fin 7 → ℝ) (hβ0 : ∀ v, 0 ≤ β v) (hβ1 : ∑ v, β v = 1) (Ev : Fin 7 → Fin 3 → Fin 3 → ℝ)
    (hdef : ∀ v (g : Fin 3 → ℝ), 0 ≤ qf3 (Ev v) g g ∧ (qf3 (Ev v) g g = 0 → g = 0)) (g : Fin 3 → ℝ)
    (hg : qf3 (fun j l => ∑ v, β v * Ev v j l) g g = 0) : g = 0 := by
  rw [qf3_sum] at hg
  by_contra hne
  have hpos : ∀ v, 0 < qf3 (Ev v) g g := fun v =>
    lt_of_le_of_ne (hdef v g).1 (fun h => hne ((hdef v g).2 h.symm))
  obtain ⟨v₀, hv₀⟩ := Finite.exists_min (fun v => qf3 (Ev v) g g)
  have h1 : ∑ v, β v * qf3 (Ev v₀) g g ≤ ∑ v, β v * qf3 (Ev v) g g :=
    Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hv₀ v) (hβ0 v)
  rw [← Finset.sum_mul, hβ1, one_mul] at h1
  linarith [hpos v₀]


/-! ## 6. The cone-simplex: coordinates and Σ t ≤ 1 (Jung) -/

/-- Defect vector of cone vertex v: 0 for v = 0; λ_i on the edges e with rank e ≤ i for v = i.succ. -/
noncomputable def vdefR (rk : Fin 6 → Fin 6) (lam : Fin 6 → ℝ) (v : Fin 7) (e : Fin 6) : ℝ :=
  if h : v = 0 then 0 else if rk e ≤ v.pred h then lam (v.pred h) else 0

theorem vdefR_zero (rk : Fin 6 → Fin 6) (lam : Fin 6 → ℝ) (e : Fin 6) : vdefR rk lam 0 e = 0 := by
  simp [vdefR]

theorem vdefR_succ (rk : Fin 6 → Fin 6) (lam : Fin 6 → ℝ) (i : Fin 6) (e : Fin 6) :
    vdefR rk lam i.succ e = if rk e ≤ i then lam i else 0 := by
  simp [vdefR, Fin.succ_ne_zero]

theorem vdefR_nonneg (rk : Fin 6 → Fin 6) (lam : Fin 6 → ℝ) (hlam : ∀ i, 0 < lam i) (v : Fin 7) (e : Fin 6) :
    0 ≤ vdefR rk lam v e := by
  unfold vdefR
  split_ifs
  · exact le_refl 0
  · exact (hlam _).le
  · exact le_refl 0

/-- Telescoping along a chain. -/
theorem tele6 (f : Fin 6 → ℝ) (m : Fin 6) :
    ∑ i : Fin 6, (if m ≤ i then f i - ![f 1, f 2, f 3, f 4, f 5, 0] i else 0) = f m := by
  fin_cases m <;> simp [Fin.sum_univ_six]

/-- Cone coordinates: s = Σ_i t_i v_{i+1} with t_i = (s(ch i) - s(ch (i+1))) / λ_i. -/
noncomputable def tcoord (ch : Fin 6 → Fin 6) (lam : Fin 6 → ℝ) (s : Fin 6 → ℝ) (i : Fin 6) : ℝ :=
  (s (ch i) - ![s (ch 1), s (ch 2), s (ch 3), s (ch 4), s (ch 5), 0] i) / lam i

theorem cone_coords (ch rk : Fin 6 → Fin 6) (hcr : ∀ e, ch (rk e) = e) (lam : Fin 6 → ℝ) (hlam : ∀ i, 0 < lam i)
    (s : Fin 6 → ℝ) (e : Fin 6) : s e = ∑ i : Fin 6, tcoord ch lam s i * vdefR rk lam i.succ e := by
  have h := tele6 (fun i => s (ch i)) (rk e)
  simp only [hcr] at h
  rw [← h]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [vdefR_succ, tcoord]
  split_ifs
  · field_simp [(hlam i).ne']
  · simp

theorem tcoord_nonneg (ch : Fin 6 → Fin 6) (lam : Fin 6 → ℝ) (hlam : ∀ i, 0 < lam i) (s : Fin 6 → ℝ)
    (hs : ∀ e, 0 ≤ s e) (hanti : ∀ i : Fin 5, s (ch i.succ) ≤ s (ch i.castSucc)) (i : Fin 6) :
    0 ≤ tcoord ch lam s i := by
  unfold tcoord
  apply div_nonneg _ (hlam i).le
  have h0 := hanti 0
  have h1 := hanti 1
  have h2 := hanti 2
  have h3 := hanti 3
  have h4 := hanti 4
  have h5 := hs (ch 5)
  simp only [Fin.succ_zero_eq_one, Fin.castSucc_zero] at h0
  fin_cases i <;> simp at h0 h1 h2 h3 h4 ⊢ <;> linarith

/-- Σ t ≤ 1 from r = W - Σ t_i X_i and W - X_i < r. -/
theorem sum_le_one_of (t X : Fin 6 → ℝ) (W r : ℝ) (ht : ∀ i, 0 ≤ t i) (hX : ∀ i, 0 ≤ X i)
    (hr : r = W - ∑ i, t i * X i) (hQ : ∀ i, W - X i < r) : ∑ i, t i ≤ 1 := by
  by_contra hT
  rw [not_le] at hT
  obtain ⟨i₀, hi₀⟩ : ∃ i, 0 < t i := by
    by_contra hne
    simp only [not_exists, not_lt] at hne
    have : ∑ i, t i ≤ 0 := Finset.sum_nonpos fun i _ => hne i
    linarith
  have hterm : ∀ i, 0 ≤ t i * (X i - (W - r)) := fun i => mul_nonneg (ht i) (by linarith [hQ i])
  have hsum : t i₀ * (X i₀ - (W - r)) ≤ ∑ i, t i * (X i - (W - r)) :=
    Finset.single_le_sum (fun i _ => hterm i) (Finset.mem_univ i₀)
  have hpos : 0 < t i₀ * (X i₀ - (W - r)) := mul_pos hi₀ (by linarith [hQ i₀])
  have e : ∑ i, t i * (X i - (W - r)) = ∑ i, t i * X i - (W - r) * ∑ i, t i := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
  have hXs : 0 ≤ ∑ i, t i * X i := Finset.sum_nonneg fun i _ => mul_nonneg (ht i) (hX i)
  nlinarith

/-- **Cone lemma.** A configuration with r ≥ 73/200 whose defects are antitone along the chain lies in the cone-simplex:
barycentric coordinates β with Gm p = Σ β_v E_v and r ≤ Σ β_v r_v. -/
theorem cone_bary (p : Fin 4 → E) (w : Fin 4 → ℝ) (o : E) (r : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hw : ∀ a, 0 < w a) (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o)
    (hr0 : 73/200 ≤ r) (ch rk : Fin 6 → Fin 6) (hcr : ∀ e, ch (rk e) = e) (lam : Fin 6 → ℝ)
    (hlam : ∀ i, 0 < lam i) (rv : Fin 7 → ℝ) (hrv : ∀ i : Fin 6, rv i.succ < 73/200)
    (hphi : ∀ v (g : Fin 3 → ℝ),
      2 * ∑ j, g j * gramR (vdefR rk lam v) j j - qf3 (gramR (vdefR rk lam v)) g g ≤ 4 * rv v)
    (hanti : ∀ i : Fin 5, sv p (ch i.succ) ≤ sv p (ch i.castSucc)) :
    ∃ β : Fin 7 → ℝ, (∀ v, 0 ≤ β v) ∧ ∑ v, β v = 1 ∧
      (Gm p = fun j l => ∑ v, β v * gramR (vdefR rk lam v) j l) ∧ r ≤ ∑ v, β v * rv v := by
  set s := sv p with hsdef
  have hs0 : ∀ e, 0 ≤ s e := fun e => sv_nonneg p hd e
  set t := tcoord ch lam s with htdef
  have ht0 : ∀ i, 0 ≤ t i := tcoord_nonneg ch lam hlam s hs0 hanti
  have hs : ∀ e, s e = ∑ i, t i * vdefR rk lam i.succ e := cone_coords ch rk hcr lam hlam s
  set P : Fin 6 → ℝ := fun k => w (pa6 k) * w (pb6 k) with hP
  set W := ∑ k, P k with hW
  set X : Fin 6 → ℝ := fun i => ∑ k, P k * vdefR rk lam i.succ k with hX
  have hX0 : ∀ i, 0 ≤ X i := fun i => Finset.sum_nonneg fun k _ =>
    mul_nonneg (mul_nonneg (hw _).le (hw _).le) (vdefR_nonneg rk lam hlam _ _)
  -- r = W - Σ t_i X_i
  have hrJ : r = ∑ k, P k * (1 - s k) := by
    rw [jung_pairs4 p w o r hr hw1 ho]
    refine Finset.sum_congr rfl fun k _ => ?_
    simp only [hP, hsdef, sv]
    ring
  have hrW : r = W - ∑ i, t i * X i := by
    rw [hrJ]
    have e1 : ∑ k, P k * (1 - s k) = W - ∑ k, P k * s k := by
      rw [hW, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun k _ => by ring
    have e2 : ∑ k, P k * s k = ∑ i, t i * X i := by
      simp only [hs, hX, Finset.mul_sum]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun k _ => by ring
    rw [e1, e2]
  -- the outer vertices: W - X_i ≤ r_{i+1} < r
  have hQ : ∀ i, W - X i < r := by
    intro i
    set q : Fin 4 → Fin 4 → ℝ := fun a b => 1 - vdefR rk lam i.succ (pairIdx6 a b) with hq
    have hqs : ∀ a b, q a b = q b a := fun a b => by simp only [hq, pairIdx6_symm a b]
    have hJ := jung_phi q hqs w hw1
    have hpk : ∀ k : Fin 6, pairIdx6 (pa6 k) (pb6 k) = k := by decide
    have e1 : ∑ k, w (pa6 k) * w (pb6 k) * q (pa6 k) (pb6 k) = W - X i := by
      simp only [hq, hpk, hW, hX, hP]
      rw [← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun k _ => by ring
    have hph := hphi i.succ (fun j => 2 * w j.succ)
    have e2 : 2 * ∑ j, (2 * w j.succ) * gramR (vdefR rk lam i.succ) j j
        - qf3 (gramR (vdefR rk lam i.succ)) (fun j => 2 * w j.succ) (fun j => 2 * w j.succ)
        = 4 * (∑ j, w j.succ * gram3 q j j - qf3 (gram3 q) (fun j => w j.succ) (fun j => w j.succ)) := by
      simp only [gramR, hq, qf3, Fin.sum_univ_three]
      ring
    rw [e2, ← hJ, e1] at hph
    linarith [hrv i]
  have hT := sum_le_one_of t X W r ht0 hX0 hrW hQ
  -- barycentric coordinates
  set β : Fin 7 → ℝ := Fin.cons (1 - ∑ i, t i) t with hβ
  have hβ0 : ∀ v, 0 ≤ β v := fun v => by
    refine Fin.cases ?_ (fun i => ?_) v
    · simp only [hβ, Fin.cons_zero]; linarith
    · simp only [hβ, Fin.cons_succ]; exact ht0 i
  have hβ1 : ∑ v, β v = 1 := by rw [Fin.sum_univ_succ]; simp only [hβ, Fin.cons_zero, Fin.cons_succ]; ring
  have hGm : Gm p = fun j l => ∑ v, β v * gramR (vdefR rk lam v) j l := by
    have hsum : (fun e => ∑ v, β v * vdefR rk lam v e) = s := by
      funext e
      rw [Fin.sum_univ_succ, hs e]
      simp only [hβ, Fin.cons_zero, Fin.cons_succ, vdefR_zero, mul_zero, zero_add]
    rw [Gm_eq_gramR, ← hsdef, ← hsum]
    exact gramR_bary β hβ1 _
  exact ⟨β, hβ0, hβ1, hGm, r_le_bary_P p w o r hr hw1 ho β hβ0 _ rv hGm hphi⟩

end T4P
