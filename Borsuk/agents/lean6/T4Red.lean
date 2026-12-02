import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.LinearCombination

/-! # T4Red: Theorem T4 (agent crux, T4_note.md) reduced to a direction certificate (agent lean6)

T4Cell r₀ C (deep cap + four contact cylinders of a 4-contact configuration have diameter < 1) follows from
DirGood4 for every direction (d, d_z) ≠ 0 and both cells, with the 7 vertex Gram matrices of the defect simplex
conv{0, D e_k} (Lemma S4: total defect ≤ D when 3 - 8r₀ ≤ D(4r₀ - 1)), the vertex circumradius bounds r_v
(no E⁻¹: crux's θ₀²F/(4Θ) equals θ₀² r/Θ), Lemma D4 (weak duality, coordinate free) and Cauchy–Schwarz.
Plan and certificate semantics: T4_LEAN_PLAN.md. -/

open scoped InnerProductSpace

namespace T4Red

-- BEGIN T4 SHARED HEADER (agent lean6; T4_LEAN_PLAN.md). capBody, cylBody, T4Cell: same text as Settle4 (Route6.lean).
abbrev E := EuclideanSpace ℝ (Fin 4)
def capBody (p : Fin 4 → E) (o n : E) (r C : ℝ) : Set E :=
  {x | dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧ ⟪x - o, n⟫_ℝ ≤ C}
def cylBody (p : Fin 4 → E) (o n : E) (r C : ℝ) (i : Fin 4) : Set E :=
  {x | dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧ C ≤ ⟪x - o, n⟫_ℝ ∧ ⟪x - o, n⟫_ℝ ≤ 1/2 ∧
    ∀ j, 0 ≤ ⟪x - o, p i - p j⟫_ℝ}
def T4Cell (r₀ C : ℝ) : Prop := ∀ (p : Fin 4 → E) (w : Fin 4 → ℝ) (o n : E) (r : ℝ),
  (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ‖n‖ = 1 → (∀ a, ⟪p a - o, n⟫_ℝ = 0) →
  Metric.diam (capBody p o n r C) < 1 ∧ ∀ i, Metric.diam (cylBody p o n r C i) < 1
/-- Bilinear form of a 3×3 matrix. -/
def qf3 (M : Fin 3 → Fin 3 → ℝ) (x y : Fin 3 → ℝ) : ℝ := ∑ j, ∑ l, x j * M j l * y l
/-- The six pairs of the four contacts. -/
def pa6 : Fin 6 → Fin 4 := ![0, 0, 0, 1, 1, 2]
def pb6 : Fin 6 → Fin 4 := ![1, 2, 3, 2, 3, 3]
/-- Squared distances at the 7 vertices of the defect simplex conv{0, D e_k}: v = 0 regular, v = k+1 pair k short. -/
noncomputable def qv4 (D : ℝ) (v : Fin 7) (a b : Fin 4) : ℝ :=
  if h : v = 0 then 1 else
    if (a = pa6 (v.pred h) ∧ b = pb6 (v.pred h)) ∨ (a = pb6 (v.pred h) ∧ b = pa6 (v.pred h)) then 1 - D else 1
/-- Gram matrix of e_j = p_{j+1} - p_0 from squared distances. -/
noncomputable def gram3 (q : Fin 4 → Fin 4 → ℝ) (j k : Fin 3) : ℝ :=
  if j = k then q 0 j.succ else (q 0 j.succ + q 0 k.succ - q j.succ k.succ) / 2
noncomputable def vert3 (D : ℝ) (v : Fin 7) : Fin 3 → Fin 3 → ℝ := gram3 (qv4 D v)
/-- Upper bound of the circumradius² at the vertices (3/8 regular; (3+D)/(4(2+D)) one short edge). -/
noncomputable def rvert (D : ℝ) (v : Fin 7) : ℝ := if v = 0 then 3/8 else (3 + D) / (4 * (2 + D))
/-- Heights of the z-constraints: CYL (cyl = true) C ≤ z ≤ 1/2, CAP z ≤ C. -/
noncomputable def zT (cyl : Bool) (C : ℝ) : ℝ := if cyl then 1/2 else C
noncomputable def zB (cyl : Bool) (C : ℝ) : ℝ := if cyl then C else 0
/-- w = d + ν - 2θ_{2..4}. Multipliers: θ 0 circumball, θ 1 contact p 0, θ (j+2) contact p (j+1). -/
def wv (d ν : Fin 3 → ℝ) (θ : Fin 5 → ℝ) (j : Fin 3) : ℝ := d j + ν j - 2 * θ j.succ.succ
def th' (θ : Fin 5 → ℝ) : ℝ := θ 1 + θ 2 + θ 3 + θ 4
/-- Lemma D4 bound (crux's G with θ₀²F/(4Θ) = θ₀² r/Θ). -/
noncomputable def Gb (M : Fin 3 → Fin 3 → ℝ) (r zt zb : ℝ) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ)
    (ν : Fin 3 → ℝ) (μt μb : ℝ) : ℝ :=
  (qf3 M (wv d ν θ) (wv d ν θ) + 2 * th' θ * ∑ j, wv d ν θ j * M j j + 4 * th' θ ^ 2 * r
      + (dz - μt + μb) ^ 2) / (4 * ∑ k, θ k)
    + θ 0 * r + th' θ * (1 - r) + μt * zt - μb * zb
/-- Valid multipliers (CAP: no bisector and no lower z-multiplier); Θ = 0 only with w = 0 and ζ = 0. -/
def Valid (cyl : Bool) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ) (ν : Fin 3 → ℝ) (μt μb : ℝ) : Prop :=
  (∀ k, 0 ≤ θ k) ∧ (∀ j, 0 ≤ ν j) ∧ 0 ≤ μt ∧ 0 ≤ μb ∧ (cyl = false → (∀ j, ν j = 0) ∧ μb = 0) ∧
    (0 < ∑ k, θ k ∨ ((∀ j, wv d ν θ j = 0) ∧ dz - μt + μb = 0))
/-- A good direction (d, d_z) for the cell: shared multipliers for ±(d, d_z) and unit vectors c_v of the forms
diag(E_v, 1) with Gb_v(δ) + Gb_v(-δ) < ⟨c_v, δ⟩ at all 7 vertices. -/
def DirGood4 (D C : ℝ) (cyl : Bool) (d : Fin 3 → ℝ) (dz : ℝ) : Prop :=
  ∃ (θ₁ : Fin 5 → ℝ) (ν₁ : Fin 3 → ℝ) (μt₁ μb₁ : ℝ) (θ₂ : Fin 5 → ℝ) (ν₂ : Fin 3 → ℝ) (μt₂ μb₂ : ℝ),
    Valid cyl d dz θ₁ ν₁ μt₁ μb₁ ∧ Valid cyl (fun j => -d j) (-dz) θ₂ ν₂ μt₂ μb₂ ∧
    ∃ (c : Fin 7 → Fin 3 → ℝ) (cz : Fin 7 → ℝ), ∀ v,
      qf3 (vert3 D v) (c v) (c v) + cz v ^ 2 ≤ 1 ∧
      Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) d dz θ₁ ν₁ μt₁ μb₁
        + Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) (fun j => -d j) (-dz) θ₂ ν₂ μt₂ μb₂
        < qf3 (vert3 D v) (c v) d + cz v * dz
-- END T4 SHARED HEADER

-- BEGIN lean6 T4Red BODY

/-! Auxiliary lemmas live in namespace `T4Red.L6`. -/

namespace L6

/-! ## 1. Bilinear forms on ℝ³ (and on ℝ³ × ℝ with the form diag(M, 1)) -/

theorem qf3_sum (β : Fin 7 → ℝ) (Ev : Fin 7 → Fin 3 → Fin 3 → ℝ) (x y : Fin 3 → ℝ) :
    qf3 (fun j l => ∑ v, β v * Ev v j l) x y = ∑ v, β v * qf3 (Ev v) x y := by
  simp only [qf3, Fin.sum_univ_three, Finset.mul_sum, Finset.sum_mul, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun v _ => ?_
  ring

theorem qf3_smul_right (M : Fin 3 → Fin 3 → ℝ) (x y : Fin 3 → ℝ) (t : ℝ) :
    qf3 M x (fun j => t * y j) = t * qf3 M x y := by
  simp only [qf3, Fin.sum_univ_three]
  ring

theorem qf3_smul_smul (M : Fin 3 → Fin 3 → ℝ) (x : Fin 3 → ℝ) (t : ℝ) :
    qf3 M (fun j => t * x j) (fun j => t * x j) = t ^ 2 * qf3 M x x := by
  simp only [qf3, Fin.sum_univ_three]
  ring

theorem qf3_sub_sub (M : Fin 3 → Fin 3 → ℝ) (x y : Fin 3 → ℝ) (t : ℝ) :
    qf3 M (fun j => t * x j - y j) (fun j => t * x j - y j)
      = t ^ 2 * qf3 M x x - t * qf3 M x y - t * qf3 M y x + qf3 M y y := by
  simp only [qf3, Fin.sum_univ_three]
  ring

theorem qf3_symm (M : Fin 3 → Fin 3 → ℝ) (hM : ∀ j k, M j k = M k j) (x y : Fin 3 → ℝ) :
    qf3 M x y = qf3 M y x := by
  simp only [qf3, Fin.sum_univ_three, hM 1 0, hM 2 0, hM 2 1]
  ring

/-- Cauchy–Schwarz for diag(M, 1): if (c, c_z) is in the unit ball, (cᵀMd + c_z d_z)² ≤ dᵀMd + d_z². -/
theorem cs4 (M : Fin 3 → Fin 3 → ℝ) (hM : ∀ j k, M j k = M k j) (hpsd : ∀ x, 0 ≤ qf3 M x x)
    (c d : Fin 3 → ℝ) (cz dz : ℝ) (hc : qf3 M c c + cz ^ 2 ≤ 1) :
    (qf3 M c d + cz * dz) ^ 2 ≤ qf3 M d d + dz ^ 2 := by
  have h := hpsd (fun j => (qf3 M c d + cz * dz) * c j - d j)
  rw [qf3_sub_sub, qf3_symm M hM d c] at h
  have h2 := sq_nonneg ((qf3 M c d + cz * dz) * cz - dz)
  nlinarith [mul_nonneg (sub_nonneg.mpr hc) (sq_nonneg (qf3 M c d + cz * dz))]

/-- Variance bound: (Σ β m)² ≤ Σ β m² for β in the simplex. -/
theorem sq_sum_le (β m : Fin 7 → ℝ) (hβ0 : ∀ v, 0 ≤ β v) (hβ1 : ∑ v, β v = 1) :
    (∑ v, β v * m v) ^ 2 ≤ ∑ v, β v * m v ^ 2 := by
  obtain ⟨M, hM⟩ : ∃ M, M = ∑ v, β v * m v := ⟨_, rfl⟩
  rw [← hM]
  have h : 0 ≤ ∑ v, β v * (m v - M) ^ 2 := Finset.sum_nonneg fun v _ => mul_nonneg (hβ0 v) (sq_nonneg _)
  have e : ∑ v, β v * (m v - M) ^ 2 = ∑ v, β v * m v ^ 2 - 2 * M * ∑ v, β v * m v + M ^ 2 * ∑ v, β v := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun v _ => by ring
  rw [e, hβ1, ← hM] at h
  nlinarith

/-! ## 2. Vertex Gram matrices -/

@[simp] theorem qv4_zero (D : ℝ) (a b : Fin 4) : qv4 D 0 a b = 1 := by simp [qv4]

@[simp] theorem qv4_succ (D : ℝ) (k : Fin 6) (a b : Fin 4) :
    qv4 D k.succ a b = if (a = pa6 k ∧ b = pb6 k) ∨ (a = pb6 k ∧ b = pa6 k) then 1 - D else 1 := by
  simp [qv4, Fin.succ_ne_zero]

theorem qv4_symm (D : ℝ) (v : Fin 7) (a b : Fin 4) : qv4 D v a b = qv4 D v b a := by
  unfold qv4
  split_ifs <;> first | rfl | (exfalso; tauto)

theorem gram3_symm (q : Fin 4 → Fin 4 → ℝ) (hq : ∀ a b, q a b = q b a) (j k : Fin 3) :
    gram3 q j k = gram3 q k j := by
  unfold gram3
  split_ifs with h1 h2 h2
  · subst h1; rfl
  · exact absurd h1.symm h2
  · exact absurd h2.symm h1
  · rw [hq j.succ k.succ]; ring

theorem vert3_symm (D : ℝ) (v : Fin 7) (j k : Fin 3) : vert3 D v j k = vert3 D v k j :=
  gram3_symm _ (qv4_symm D v) j k

/-- Uniform positive definiteness: xᵀE_v x = ½(Σx)² + ½Σx² + D λ_aλ_b ≥ (1-D)/2 Σx² (0 ≤ D ≤ 1). -/
theorem vert3_pd (D : ℝ) (h0 : 0 ≤ D) (h1 : D ≤ 1) (v : Fin 7) (x : Fin 3 → ℝ) :
    (1 - D) / 2 * ∑ j, x j ^ 2 ≤ qf3 (vert3 D v) x x := by
  have h1D : 0 ≤ 1 - D := by linarith
  have aS := mul_nonneg h1D (sq_nonneg (x 0 + x 1 + x 2))
  have aS' := mul_nonneg h0 (sq_nonneg (x 0 + x 1 + x 2))
  have aS'' := sq_nonneg (x 0 + x 1 + x 2)
  have a0 := mul_nonneg h0 (sq_nonneg (x 0))
  have a1 := mul_nonneg h0 (sq_nonneg (x 1))
  have a2 := mul_nonneg h0 (sq_nonneg (x 2))
  have m0 := mul_nonneg h0 (sq_nonneg (x 0 - (x 0 + x 1 + x 2)))
  have m1 := mul_nonneg h0 (sq_nonneg (x 1 - (x 0 + x 1 + x 2)))
  have m2 := mul_nonneg h0 (sq_nonneg (x 2 - (x 0 + x 1 + x 2)))
  have b01 := mul_nonneg h0 (sq_nonneg (x 0 + x 1))
  have b02 := mul_nonneg h0 (sq_nonneg (x 0 + x 2))
  have b12 := mul_nonneg h0 (sq_nonneg (x 1 + x 2))
  refine Fin.cases ?_ (fun k => ?_) v
  · simp [vert3, gram3, qf3, Fin.sum_univ_three]
    linarith
  · simp only [vert3, qf3, Fin.sum_univ_three, gram3, qv4_succ]
    fin_cases k <;> simp [pa6, pb6] <;> linarith

theorem vert3_psd (D : ℝ) (h0 : 0 ≤ D) (h1 : D ≤ 1) (v : Fin 7) (x : Fin 3 → ℝ) :
    0 ≤ qf3 (vert3 D v) x x :=
  le_trans (mul_nonneg (by linarith) (Finset.sum_nonneg fun j _ => sq_nonneg (x j))) (vert3_pd D h0 h1 v x)

/-! ## 3. Frame of the contact p 0 -/

/-- e_j = p_{j+1} - p_0. -/
def ev (p : Fin 4 → E) (j : Fin 3) : E := p j.succ - p 0

/-- Gram matrix of the e_j. -/
noncomputable def Gm (p : Fin 4 → E) (j l : Fin 3) : ℝ := ⟪ev p j, ev p l⟫_ℝ

/-- Bisector coordinates a_j(x) = ⟨x - o, p_0 - p_{j+1}⟩ (≥ 0 on the Voronoi cell of p 0). -/
noncomputable def aco (p : Fin 4 → E) (o x : E) (j : Fin 3) : ℝ := ⟪x - o, p 0 - p j.succ⟫_ℝ

theorem inner_comb (p : Fin 4 → E) (c d : Fin 3 → ℝ) :
    ⟪∑ j, c j • ev p j, ∑ l, d l • ev p l⟫_ℝ = qf3 (Gm p) c d := by
  unfold qf3 Gm
  rw [sum_inner]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [real_inner_smul_left, inner_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [real_inner_smul_right]
  ring

theorem norm_comb_sq (p : Fin 4 → E) (c : Fin 3 → ℝ) : ‖∑ j, c j • ev p j‖ ^ 2 = qf3 (Gm p) c c := by
  rw [← real_inner_self_eq_norm_sq, inner_comb]

theorem norm_add3 (a b c : E) :
    ‖a + b + c‖ ^ 2 = ‖a‖ ^ 2 + ‖b‖ ^ 2 + ‖c‖ ^ 2 + 2 * ⟪a, b⟫_ℝ + 2 * ⟪a, c⟫_ℝ + 2 * ⟪b, c⟫_ℝ := by
  rw [norm_add_sq_real, norm_add_sq_real, inner_add_left]
  ring

theorem s30 : (0 : Fin 3).succ = 1 := rfl
theorem s31 : (1 : Fin 3).succ = 2 := rfl
theorem s32 : (2 : Fin 3).succ = 3 := rfl
theorem ss0 : (0 : Fin 3).succ.succ = (2 : Fin 5) := rfl
theorem ss1 : (1 : Fin 3).succ.succ = (3 : Fin 5) := rfl
theorem ss2 : (2 : Fin 3).succ.succ = (4 : Fin 5) := rfl
theorem t41 : (1 : Fin 4).succ = (2 : Fin 5) := rfl
theorem t42 : (2 : Fin 4).succ = (3 : Fin 5) := rfl
theorem t43 : (3 : Fin 4).succ = (4 : Fin 5) := rfl

/-! ## 4. Lemma D4 (weak duality, coordinate free) -/

/-- **Lemma D4.** For x in the body (circumball, unit balls around the contacts, and the constraints carried
by ν, μt, μb) and multipliers θ ≥ 0 with Θ > 0 or w = ζ = 0: ⟨d, a(x)⟩ + d_z z(x) ≤ Gb(Gram; d, d_z). -/
theorem lemmaD4 (p : Fin 4 → E) (o n x : E) (r zt zb : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hn : ‖n‖ = 1) (hpn : ∀ a, ⟪p a - o, n⟫_ℝ = 0)
    (hxo : dist x o ^ 2 ≤ r) (hxp : ∀ a, dist x (p a) ≤ 1)
    (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ) (ν : Fin 3 → ℝ) (μt μb : ℝ) (hθ : ∀ k, 0 ≤ θ k)
    (hν : ∀ j, 0 ≤ ν j * aco p o x j) (ht : 0 ≤ μt * (zt - ⟪x - o, n⟫_ℝ))
    (hb : 0 ≤ μb * (⟪x - o, n⟫_ℝ - zb))
    (hΘ : 0 < ∑ k, θ k ∨ ((∀ j, wv d ν θ j = 0) ∧ dz - μt + μb = 0)) :
    ∑ j, d j * aco p o x j + dz * ⟪x - o, n⟫_ℝ ≤ Gb (Gm p) r zt zb d dz θ ν μt μb := by
  have hPr : ∀ a, ‖p a - o‖ ^ 2 = r := fun a => by rw [← dist_eq_norm]; exact hr a
  have hXr : ‖x - o‖ ^ 2 ≤ r := by rw [← dist_eq_norm]; exact hxo
  have hexp : ∀ a, ‖x - p a‖ ^ 2 = ‖x - o‖ ^ 2 - 2 * ⟪x - o, p a - o⟫_ℝ + r := fun a => by
    have e : x - p a = (x - o) - (p a - o) := by abel
    rw [e, norm_sub_sq_real, hPr a]
  have hXP : ∀ a, ‖x - p a‖ ^ 2 ≤ 1 := fun a => by
    rw [← dist_eq_norm]; exact pow_le_one₀ dist_nonneg (hxp a)
  have hev : ∀ j, ev p j = (p j.succ - o) - (p 0 - o) := fun j => by simp only [ev]; abel
  have haco : ∀ j, aco p o x j = ⟪x - o, p 0 - o⟫_ℝ - ⟪x - o, p j.succ - o⟫_ℝ := fun j => by
    unfold aco; rw [← inner_sub_right]; congr 1; abel
  have hevP : ∀ j, ⟪ev p j, p 0 - o⟫_ℝ = -(Gm p j j) / 2 := fun j => by
    have h1 : Gm p j j = ‖p j.succ - o‖ ^ 2 - 2 * ⟪p j.succ - o, p 0 - o⟫_ℝ + ‖p 0 - o‖ ^ 2 := by
      rw [Gm, real_inner_self_eq_norm_sq, hev, norm_sub_sq_real]
    have h2 : ⟪ev p j, p 0 - o⟫_ℝ = ⟪p j.succ - o, p 0 - o⟫_ℝ - ‖p 0 - o‖ ^ 2 := by
      rw [hev, inner_sub_left, real_inner_self_eq_norm_sq]
    rw [hPr, hPr] at h1
    rw [h2, hPr]
    linarith
  have hevn : ∀ j, ⟪ev p j, n⟫_ℝ = 0 := fun j => by rw [hev, inner_sub_left, hpn, hpn, sub_zero]
  have hevx : ∀ j, ⟪x - o, ev p j⟫_ℝ = ⟪x - o, p j.succ - o⟫_ℝ - ⟪x - o, p 0 - o⟫_ℝ := fun j => by
    rw [hev, inner_sub_right]
  have hθ0 : 0 ≤ ∑ k, θ k := Finset.sum_nonneg fun k _ => hθ k
  -- the vector U of the completed square
  set U : E := -(∑ j, wv d ν θ j • ev p j) + (2 * th' θ) • (p 0 - o) + (dz - μt + μb) • n with hU
  have hXU : ⟪x - o, U⟫_ℝ = -(∑ j, wv d ν θ j * (⟪x - o, p j.succ - o⟫_ℝ - ⟪x - o, p 0 - o⟫_ℝ))
      + 2 * th' θ * ⟪x - o, p 0 - o⟫_ℝ + (dz - μt + μb) * ⟪x - o, n⟫_ℝ := by
    simp only [hU, inner_add_right, inner_neg_right, inner_sum, real_inner_smul_right, hevx]
  -- the Lagrangian identity
  have hkey : ∑ j, d j * aco p o x j + dz * ⟪x - o, n⟫_ℝ
      + (∑ j, ν j * aco p o x j + θ 0 * (r - ‖x - o‖ ^ 2) + θ 1 * (1 - ‖x - p 0‖ ^ 2)
        + θ 2 * (1 - ‖x - p 1‖ ^ 2) + θ 3 * (1 - ‖x - p 2‖ ^ 2) + θ 4 * (1 - ‖x - p 3‖ ^ 2)
        + μt * (zt - ⟪x - o, n⟫_ℝ) + μb * (⟪x - o, n⟫_ℝ - zb))
      = -(∑ k, θ k) * ‖x - o‖ ^ 2 + ⟪x - o, U⟫_ℝ
        + (θ 0 * r + th' θ * (1 - r) + μt * zt - μb * zb) := by
    rw [hXU, hexp 0, hexp 1, hexp 2, hexp 3]
    simp only [haco, Fin.sum_univ_three, Fin.sum_univ_five, wv, th', ss0, ss1, ss2, s30, s31, s32, t41, t42,
      t43]
    ring
  have hnn : 0 ≤ ∑ j, ν j * aco p o x j + θ 0 * (r - ‖x - o‖ ^ 2) + θ 1 * (1 - ‖x - p 0‖ ^ 2)
        + θ 2 * (1 - ‖x - p 1‖ ^ 2) + θ 3 * (1 - ‖x - p 2‖ ^ 2) + θ 4 * (1 - ‖x - p 3‖ ^ 2)
        + μt * (zt - ⟪x - o, n⟫_ℝ) + μb * (⟪x - o, n⟫_ℝ - zb) := by
    have h1 : 0 ≤ ∑ j, ν j * aco p o x j := Finset.sum_nonneg fun j _ => hν j
    have h2 := mul_nonneg (hθ 0) (sub_nonneg.mpr hXr)
    have h3 := mul_nonneg (hθ 1) (sub_nonneg.mpr (hXP 0))
    have h4 := mul_nonneg (hθ 2) (sub_nonneg.mpr (hXP 1))
    have h5 := mul_nonneg (hθ 3) (sub_nonneg.mpr (hXP 2))
    have h6 := mul_nonneg (hθ 4) (sub_nonneg.mpr (hXP 3))
    linarith
  -- completing the square
  have hsq : -(∑ k, θ k) * ‖x - o‖ ^ 2 + ⟪x - o, U⟫_ℝ ≤ ‖U‖ ^ 2 / (4 * ∑ k, θ k) := by
    by_cases hpos : 0 < ∑ k, θ k
    · have h := norm_sub_sq_real ((2 * ∑ k, θ k) • (x - o)) U
      rw [norm_smul, real_inner_smul_left, Real.norm_eq_abs, abs_of_pos (by linarith)] at h
      have h0 : 0 ≤ ‖(2 * ∑ k, θ k) • (x - o) - U‖ ^ 2 := sq_nonneg _
      rw [le_div_iff₀ (by linarith)]
      nlinarith
    · have hz : ∑ k, θ k = 0 := le_antisymm (not_lt.mp hpos) hθ0
      have hθz : ∀ k, θ k = 0 := fun k =>
        (Finset.sum_eq_zero_iff_of_nonneg (fun k _ => hθ k)).mp hz k (Finset.mem_univ k)
      obtain ⟨hw0, hζ0⟩ := hΘ.resolve_left hpos
      have hU0 : U = 0 := by
        rw [hU]
        simp [hw0, hζ0, th', hθz]
      rw [hU0, hz]
      simp
  -- ‖U‖²
  have hA : ⟪∑ j, wv d ν θ j • ev p j, p 0 - o⟫_ℝ = -(∑ j, wv d ν θ j * Gm p j j) / 2 := by
    rw [sum_inner]
    simp only [real_inner_smul_left, hevP, Fin.sum_univ_three]
    ring
  have hAn : ⟪∑ j, wv d ν θ j • ev p j, n⟫_ℝ = 0 := by
    rw [sum_inner]
    simp only [real_inner_smul_left, hevn, mul_zero, Finset.sum_const_zero]
  have n1 : ‖-(∑ j, wv d ν θ j • ev p j)‖ ^ 2 = qf3 (Gm p) (wv d ν θ) (wv d ν θ) := by
    rw [norm_neg, norm_comb_sq]
  have n2 : ‖(2 * th' θ) • (p 0 - o)‖ ^ 2 = 4 * th' θ ^ 2 * r := by
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, hPr 0]; ring
  have n3 : ‖(dz - μt + μb) • n‖ ^ 2 = (dz - μt + μb) ^ 2 := by
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, hn, one_pow, mul_one]
  have i1 : ⟪-(∑ j, wv d ν θ j • ev p j), (2 * th' θ) • (p 0 - o)⟫_ℝ
      = th' θ * ∑ j, wv d ν θ j * Gm p j j := by
    rw [inner_neg_left, real_inner_smul_right, hA]; ring
  have i2 : ⟪-(∑ j, wv d ν θ j • ev p j), (dz - μt + μb) • n⟫_ℝ = 0 := by
    rw [inner_neg_left, real_inner_smul_right, hAn]; ring
  have i3 : ⟪(2 * th' θ) • (p 0 - o), (dz - μt + μb) • n⟫_ℝ = 0 := by
    rw [real_inner_smul_left, real_inner_smul_right, hpn 0]; ring
  have hU2 : ‖U‖ ^ 2 = qf3 (Gm p) (wv d ν θ) (wv d ν θ) + 2 * th' θ * ∑ j, wv d ν θ j * Gm p j j
      + 4 * th' θ ^ 2 * r + (dz - μt + μb) ^ 2 := by
    rw [hU, norm_add3, n1, n2, n3, i1, i2, i3]
    ring
  have hGb : Gb (Gm p) r zt zb d dz θ ν μt μb = ‖U‖ ^ 2 / (4 * ∑ k, θ k)
      + (θ 0 * r + th' θ * (1 - r) + μt * zt - μb * zb) := by
    rw [hU2]; unfold Gb; ring
  linarith [hkey, hnn, hsq, hGb]

/-! ## 5. Jung identity and the defect simplex (Lemma S4) -/

/-- Jung identity: Σ_b w_b Σ_a w_a |p_a - p_b|² = 2r. -/
theorem jung_sum4 (p : Fin 4 → E) (w : Fin 4 → ℝ) (o : E) (r : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o) :
    ∑ b, w b * ∑ a, w a * dist (p a) (p b) ^ 2 = 2 * r := by
  have h0 : ∑ a, w a • (p a - o) = 0 := by
    simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hw1, one_smul, ho, sub_self]
  have key : ∀ q : E, ∑ a, w a * dist (p a) q ^ 2 = r + dist o q ^ 2 := fun q => by
    have hsplit : ∀ a, dist (p a) q ^ 2 = r + 2 * ⟪p a - o, o - q⟫_ℝ + dist o q ^ 2 := fun a => by
      have e : p a - q = (p a - o) + (o - q) := by abel
      rw [dist_eq_norm (p a) q, e, norm_add_sq_real, ← dist_eq_norm (p a) o, hr, ← dist_eq_norm o q]
    have hinner : ∑ a, w a * ⟪p a - o, o - q⟫_ℝ = 0 := by
      have : ∑ a, w a * ⟪p a - o, o - q⟫_ℝ = ⟪∑ a, w a • (p a - o), o - q⟫_ℝ := by
        rw [sum_inner]
        exact Finset.sum_congr rfl fun a _ => (real_inner_smul_left _ _ _).symm
      rw [this, h0, inner_zero_left]
    simp only [hsplit, mul_add, Finset.sum_add_distrib, ← Finset.sum_mul, hw1, one_mul]
    have : ∑ a, w a * (2 * ⟪p a - o, o - q⟫_ℝ) = 2 * ∑ a, w a * ⟪p a - o, o - q⟫_ℝ := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun a _ => by ring
    rw [this, hinner]
    ring
  simp only [key]
  have hro : ∀ b, dist o (p b) ^ 2 = r := fun b => by rw [dist_comm]; exact hr b
  simp only [hro]
  rw [← Finset.sum_mul, hw1]
  ring

/-- Symmetric sums with zero diagonal as sums over the 6 pairs. -/
theorem sum_pairs6 (f : Fin 4 → Fin 4 → ℝ) (hs : ∀ a b, f a b = f b a) (h0 : ∀ a, f a a = 0) :
    ∑ b, ∑ a, f a b = 2 * ∑ k, f (pa6 k) (pb6 k) := by
  have e10 := hs 1 0
  have e20 := hs 2 0
  have e30 := hs 3 0
  have e21 := hs 2 1
  have e31 := hs 3 1
  have e32 := hs 3 2
  simp [Fin.sum_univ_succ, pa6, pb6, h0]
  linarith

theorem jung_pairs4 (p : Fin 4 → E) (w : Fin 4 → ℝ) (o : E) (r : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o) :
    r = ∑ k, w (pa6 k) * w (pb6 k) * dist (p (pa6 k)) (p (pb6 k)) ^ 2 := by
  have h := jung_sum4 p w o r hr hw1 ho
  have h2 := sum_pairs6 (fun a b => w a * w b * dist (p a) (p b) ^ 2)
    (fun a b => by rw [dist_comm (p a) (p b)]; ring) (fun a => by simp)
  have h3 : ∑ b, w b * ∑ a, w a * dist (p a) (p b) ^ 2 = ∑ b, ∑ a, w a * w b * dist (p a) (p b) ^ 2 := by
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun a _ => by ring
  rw [h3] at h
  linarith

theorem csum4 (w : Fin 4 → ℝ) (hw1 : ∑ a, w a = 1) :
    ∑ k, w (pa6 k) * w (pb6 k) = (1 - ∑ a, w a ^ 2) / 2 := by
  simp only [Fin.sum_univ_four] at hw1 ⊢
  simp [Fin.sum_univ_succ, pa6, pb6]
  linear_combination ((w 0 + w 1 + w 2 + w 3 + 1) / 2) * hw1

theorem sumsq4 (w : Fin 4 → ℝ) (hw1 : ∑ a, w a = 1) : 1 / 4 ≤ ∑ a, w a ^ 2 := by
  simp only [Fin.sum_univ_four] at hw1 ⊢
  have h2 : (w 0 + w 1 + w 2 + w 3) ^ 2 = 1 := by rw [hw1]; norm_num
  nlinarith [sq_nonneg (w 0 - w 1), sq_nonneg (w 0 - w 2), sq_nonneg (w 0 - w 3), sq_nonneg (w 1 - w 2),
    sq_nonneg (w 1 - w 3), sq_nonneg (w 2 - w 3)]

/-- Lemma S4 polynomial: on Σw = 1, 0 ≤ T ≤ 1:
(3+T) - 4(2+T)((1 - Σw²)/2 - T w_a w_b) = ((2+T)(w_a+w_b) - 1)² + (2+T)(1-T)(w_a-w_b)² + (2+T)(w_c-w_d)²
(py/sos_check.py). -/
theorem poly4 (wa wb wc wd T : ℝ) (hs : wa + wb + wc + wd = 1) (hT0 : 0 ≤ T) (hT1 : T ≤ 1) :
    ((1 - (wa ^ 2 + wb ^ 2 + wc ^ 2 + wd ^ 2)) / 2 - T * (wa * wb)) * (4 * (2 + T)) ≤ 3 + T := by
  have key : 3 + T - ((1 - (wa ^ 2 + wb ^ 2 + wc ^ 2 + wd ^ 2)) / 2 - T * (wa * wb)) * (4 * (2 + T))
      = ((2 + T) * (wa + wb) - 1) ^ 2 + (2 + T) * (1 - T) * (wa - wb) ^ 2 + (2 + T) * (wc - wd) ^ 2 := by
    linear_combination (-(T + 2) * (wa + wb - wc - wd - 1)) * hs
  have h1 : 0 ≤ (2 + T) * (1 - T) := mul_nonneg (by linarith) (by linarith)
  have hnn : 0 ≤ ((2 + T) * (wa + wb) - 1) ^ 2 + (2 + T) * (1 - T) * (wa - wb) ^ 2
      + (2 + T) * (wc - wd) ^ 2 :=
    add_nonneg (add_nonneg (sq_nonneg _) (mul_nonneg h1 (sq_nonneg _))) (mul_nonneg (by linarith) (sq_nonneg _))
  linarith

theorem poly_pair4 (w : Fin 4 → ℝ) (hw1 : ∑ a, w a = 1) (k : Fin 6) (T : ℝ) (h0 : 0 ≤ T) (h1 : T ≤ 1) :
    ((1 - ∑ a, w a ^ 2) / 2 - T * (w (pa6 k) * w (pb6 k))) * (4 * (2 + T)) ≤ 3 + T := by
  have hs : w 0 + w 1 + w 2 + w 3 = 1 := by simpa [Fin.sum_univ_four] using hw1
  have key : ∀ a b c d : Fin 4, w a + w b + w c + w d = 1 →
      w a ^ 2 + w b ^ 2 + w c ^ 2 + w d ^ 2 = ∑ i, w i ^ 2 →
      ((1 - ∑ i, w i ^ 2) / 2 - T * (w a * w b)) * (4 * (2 + T)) ≤ 3 + T := by
    intro a b c d hs' hq
    rw [← hq]
    exact poly4 _ _ _ _ T hs' h0 h1
  fin_cases k
  · exact key 0 1 2 3 (by linarith) (by simp [Fin.sum_univ_four])
  · exact key 0 2 1 3 (by linarith) (by simp [Fin.sum_univ_four]; ring)
  · exact key 0 3 1 2 (by linarith) (by simp [Fin.sum_univ_four]; ring)
  · exact key 1 2 0 3 (by linarith) (by simp [Fin.sum_univ_four]; ring)
  · exact key 1 3 0 2 (by linarith) (by simp [Fin.sum_univ_four]; ring)
  · exact key 2 3 0 1 (by linarith) (by simp [Fin.sum_univ_four]; ring)

/-- Defect s_k = 1 - |p_a - p_b|² of pair k. -/
noncomputable def sv (p : Fin 4 → E) (k : Fin 6) : ℝ := 1 - dist (p (pa6 k)) (p (pb6 k)) ^ 2

theorem sv_nonneg (p : Fin 4 → E) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (k : Fin 6) : 0 ≤ sv p k :=
  sub_nonneg.mpr (pow_le_one₀ dist_nonneg (hd _ _))

/-- **Lemma S4.** Σ s_k ≤ D whenever r ≥ r₀ > 1/3 and 3 - 8 r₀ ≤ D (4 r₀ - 1). -/
theorem total_defect4 (p : Fin 4 → E) (w : Fin 4 → ℝ) (o : E) (r r₀ D : ℝ)
    (hr : ∀ a, dist (p a) o ^ 2 = r) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hw : ∀ a, 0 < w a)
    (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o) (hr0 : r₀ ≤ r) (h13 : 1/3 < r₀)
    (hD : 3 - 8 * r₀ ≤ D * (4 * r₀ - 1)) : ∑ k, sv p k ≤ D := by
  have hJ := jung_pairs4 p w o r hr hw1 ho
  have hC := csum4 w hw1
  have hrc : r = ∑ k, w (pa6 k) * w (pb6 k) - ∑ k, w (pa6 k) * w (pb6 k) * sv p k := by
    rw [hJ, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun k _ => by simp only [sv]; ring
  obtain ⟨k₀, -, hk₀⟩ := Finset.exists_min_image Finset.univ (fun k => w (pa6 k) * w (pb6 k))
    Finset.univ_nonempty
  have hlow : w (pa6 k₀) * w (pb6 k₀) * ∑ k, sv p k ≤ ∑ k, w (pa6 k) * w (pb6 k) * sv p k := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun k _ =>
      mul_le_mul_of_nonneg_right (hk₀ k (Finset.mem_univ k)) (sv_nonneg p hd k)
  have hc0 : 0 ≤ w (pa6 k₀) * w (pb6 k₀) := mul_nonneg (hw _).le (hw _).le
  have hT0 : 0 ≤ ∑ k, sv p k := Finset.sum_nonneg fun k _ => sv_nonneg p hd k
  have hrle : r ≤ (1 - ∑ a, w a ^ 2) / 2 - (∑ k, sv p k) * (w (pa6 k₀) * w (pb6 k₀)) := by
    rw [hrc, hC]; linarith
  by_cases hT1 : ∑ k, sv p k ≤ 1
  · have h1 := poly_pair4 w hw1 k₀ (∑ k, sv p k) hT0 hT1
    have h8 : (0:ℝ) ≤ 4 * (2 + ∑ k, sv p k) := by linarith
    have h3 : r * (4 * (2 + ∑ k, sv p k)) ≤ 3 + ∑ k, sv p k :=
      le_trans (mul_le_mul_of_nonneg_right hrle h8) h1
    have h5 := mul_le_mul_of_nonneg_right hr0 h8
    have h4 : (∑ k, sv p k) * (4 * r₀ - 1) ≤ D * (4 * r₀ - 1) := by nlinarith
    exact le_of_mul_le_mul_right h4 (by linarith)
  · have hT1' := not_le.mp hT1
    have h1 := poly_pair4 w hw1 k₀ 1 zero_le_one le_rfl
    have h2 : r ≤ (1 - ∑ a, w a ^ 2) / 2 - 1 * (w (pa6 k₀) * w (pb6 k₀)) := by nlinarith
    nlinarith

/-! ## 6. Barycentric coordinates in the defect simplex; Gram and circumradius at the vertices -/

/-- β_0 = 1 - Σs/D, β_{k+1} = s_k/D. -/
noncomputable def bary (p : Fin 4 → E) (D : ℝ) : Fin 7 → ℝ :=
  Fin.cons (1 - (∑ k, sv p k) / D) (fun k => sv p k / D)

theorem bary_sum (p : Fin 4 → E) (D : ℝ) : ∑ v, bary p D v = 1 := by
  rw [Fin.sum_univ_succ]
  simp only [bary, Fin.cons_zero, Fin.cons_succ]
  rw [← Finset.sum_div]
  ring

theorem bary_nonneg (p : Fin 4 → E) (D : ℝ) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hD0 : 0 < D)
    (hT : ∑ k, sv p k ≤ D) (v : Fin 7) : 0 ≤ bary p D v := by
  refine Fin.cases ?_ (fun k => ?_) v
  · simp only [bary, Fin.cons_zero]
    rw [sub_nonneg, div_le_one hD0]
    exact hT
  · simp only [bary, Fin.cons_succ]
    exact div_nonneg (sv_nonneg p hd k) hD0.le

def pairIdx6 : Fin 4 → Fin 4 → Fin 6 :=
  ![![0, 0, 1, 2], ![0, 0, 3, 4], ![1, 3, 0, 5], ![2, 4, 5, 0]]

theorem pair_match6 : ∀ a b : Fin 4, a ≠ b → ∀ k : Fin 6,
    ((a = pa6 k ∧ b = pb6 k) ∨ (a = pb6 k ∧ b = pa6 k)) ↔ k = pairIdx6 a b := by decide

theorem pair_ends6 : ∀ a b : Fin 4, a ≠ b →
    (pa6 (pairIdx6 a b) = a ∧ pb6 (pairIdx6 a b) = b) ∨ (pa6 (pairIdx6 a b) = b ∧ pb6 (pairIdx6 a b) = a) := by
  decide

/-- Off the diagonal the squared distances are the β-combination of the vertex squared distances. -/
theorem q_decomp4 (p : Fin 4 → E) (D : ℝ) (hD : D ≠ 0) (a b : Fin 4) (hab : a ≠ b) :
    ∑ v, bary p D v * qv4 D v a b = dist (p a) (p b) ^ 2 := by
  rw [Fin.sum_univ_succ]
  simp only [bary, Fin.cons_zero, Fin.cons_succ, qv4_zero, qv4_succ]
  have h1 : ∀ k : Fin 6, sv p k / D * (if (a = pa6 k ∧ b = pb6 k) ∨ (a = pb6 k ∧ b = pa6 k) then 1 - D else 1)
      = sv p k / D - (if k = pairIdx6 a b then sv p k else 0) := by
    intro k
    have hm := pair_match6 a b hab k
    split_ifs with h3 h4 h4
    · rw [mul_sub, mul_one, div_mul_cancel₀ _ hD]
    · exact absurd (hm.mp h3) h4
    · exact absurd (hm.mpr h4) h3
    · ring
  simp only [h1, Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  have h2 : sv p (pairIdx6 a b) = 1 - dist (p a) (p b) ^ 2 := by
    unfold sv
    rcases pair_ends6 a b hab with ⟨e1, e2⟩ | ⟨e1, e2⟩
    · rw [e1, e2]
    · rw [e1, e2, dist_comm]
  rw [h2, ← Finset.sum_div]
  ring

theorem gram3_lin (β : Fin 7 → ℝ) (f : Fin 7 → Fin 4 → Fin 4 → ℝ) (j k : Fin 3) :
    gram3 (fun a b => ∑ v, β v * f v a b) j k = ∑ v, β v * gram3 (f v) j k := by
  unfold gram3
  split_ifs
  · rfl
  · rw [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.sum_div]
    exact Finset.sum_congr rfl fun v _ => by ring

theorem gram3_congr (q q' : Fin 4 → Fin 4 → ℝ) (h : ∀ a b, a ≠ b → q a b = q' a b) (j k : Fin 3) :
    gram3 q j k = gram3 q' j k := by
  unfold gram3
  have hj : (0 : Fin 4) ≠ j.succ := (Fin.succ_ne_zero j).symm
  have hk : (0 : Fin 4) ≠ k.succ := (Fin.succ_ne_zero k).symm
  split_ifs with hjk
  · exact h _ _ hj
  · have hjk' : j.succ ≠ k.succ := fun e => hjk (Fin.succ_injective _ e)
    rw [h _ _ hj, h _ _ hk, h _ _ hjk']

theorem Gm_eq_gram3 (p : Fin 4 → E) (j k : Fin 3) :
    Gm p j k = gram3 (fun a b => dist (p a) (p b) ^ 2) j k := by
  unfold Gm gram3 ev
  beta_reduce
  split_ifs with h
  · subst h
    rw [real_inner_self_eq_norm_sq, dist_comm, dist_eq_norm]
  · have h1 := norm_sub_sq_real (p j.succ - p 0) (p k.succ - p 0)
    have h2 : (p j.succ - p 0) - (p k.succ - p 0) = p j.succ - p k.succ := by abel
    rw [h2] at h1
    simp only [dist_eq_norm]
    rw [norm_sub_rev (p 0) (p j.succ), norm_sub_rev (p 0) (p k.succ)]
    linarith

/-- The Gram matrix of the configuration is Σ_v β_v E_v. -/
theorem Gm_decomp (p : Fin 4 → E) (D : ℝ) (hD : D ≠ 0) (j k : Fin 3) :
    Gm p j k = ∑ v, bary p D v * vert3 D v j k := by
  rw [Gm_eq_gram3]
  unfold vert3
  rw [← gram3_lin]
  exact gram3_congr _ _ (fun a b hab => (q_decomp4 p D hD a b hab).symm) j k

/-- At each vertex, Σ_{a<b} w_a w_b q^v_ab ≤ r_v (Σ w = 1). -/
theorem vert_r_bound (w : Fin 4 → ℝ) (hw1 : ∑ a, w a = 1) (D : ℝ) (hD0 : 0 ≤ D) (hD1 : D ≤ 1)
    (v : Fin 7) : ∑ k, w (pa6 k) * w (pb6 k) * qv4 D v (pa6 k) (pb6 k) ≤ rvert D v := by
  have hc := csum4 w hw1
  have hpm : ∀ k k' : Fin 6, ((pa6 k = pa6 k' ∧ pb6 k = pb6 k') ∨ (pa6 k = pb6 k' ∧ pb6 k = pa6 k')) ↔
      k = k' := by decide
  refine Fin.cases ?_ (fun k' => ?_) v
  · have h := sumsq4 w hw1
    have hr0 : rvert D 0 = 3/8 := by simp [rvert]
    simp only [qv4_zero, mul_one]
    rw [hc, hr0]
    linarith
  · have hb := poly_pair4 w hw1 k' D hD0 hD1
    have hrk : rvert D k'.succ = (3 + D) / (4 * (2 + D)) := by simp [rvert, Fin.succ_ne_zero]
    have e : ∑ k, w (pa6 k) * w (pb6 k) * qv4 D k'.succ (pa6 k) (pb6 k)
        = ∑ k, w (pa6 k) * w (pb6 k) - D * (w (pa6 k') * w (pb6 k')) := by
      simp only [qv4_succ, hpm]
      have h1 : ∀ k, w (pa6 k) * w (pb6 k) * (if k = k' then 1 - D else 1)
          = w (pa6 k) * w (pb6 k) - (if k = k' then D * (w (pa6 k) * w (pb6 k)) else 0) := fun k => by
        split_ifs <;> ring
      simp only [h1, Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    rw [e, hc, hrk]
    rw [le_div_iff₀ (by linarith)]
    linarith

/-- r ≤ Σ_v β_v r_v. -/
theorem r_le_bary (p : Fin 4 → E) (w : Fin 4 → ℝ) (o : E) (r D : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o)
    (hD0 : 0 < D) (hD1 : D ≤ 1) (hT : ∑ k, sv p k ≤ D) : r ≤ ∑ v, bary p D v * rvert D v := by
  have hJ := jung_pairs4 p w o r hr hw1 ho
  have hpair : ∀ k : Fin 6, pa6 k ≠ pb6 k := by decide
  have e : r = ∑ v, bary p D v * ∑ k, w (pa6 k) * w (pb6 k) * qv4 D v (pa6 k) (pb6 k) := by
    rw [hJ]
    have h1 : ∀ k, dist (p (pa6 k)) (p (pb6 k)) ^ 2 = ∑ v, bary p D v * qv4 D v (pa6 k) (pb6 k) :=
      fun k => (q_decomp4 p D hD0.ne' (pa6 k) (pb6 k) (hpair k)).symm
    simp only [h1, Finset.mul_sum]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun v _ => Finset.sum_congr rfl fun k _ => by ring
  rw [e]
  exact Finset.sum_le_sum fun v _ =>
    mul_le_mul_of_nonneg_left (vert_r_bound w hw1 D hD0.le hD1 v) (bary_nonneg p D hd hD0 hT v)

/-! ## 7. The bound Gb: affine in (Gram, r), monotone in r, homogeneous -/

theorem Gb_bary (β : Fin 7 → ℝ) (hβ : ∑ v, β v = 1) (M : Fin 7 → Fin 3 → Fin 3 → ℝ) (rv : Fin 7 → ℝ)
    (zt zb : ℝ) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ) (ν : Fin 3 → ℝ) (μt μb : ℝ) :
    Gb (fun j l => ∑ v, β v * M v j l) (∑ v, β v * rv v) zt zb d dz θ ν μt μb
      = ∑ v, β v * Gb (M v) (rv v) zt zb d dz θ ν μt μb := by
  unfold Gb
  rw [qf3_sum]
  simp only [div_eq_mul_inv, Fin.sum_univ_seven, Fin.sum_univ_three] at hβ ⊢
  linear_combination (-((dz - μt + μb) ^ 2 * (4 * ∑ k, θ k)⁻¹ + th' θ + μt * zt - μb * zb)) * hβ

theorem Gb_mono_r (M : Fin 3 → Fin 3 → ℝ) (r r' zt zb : ℝ) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ)
    (ν : Fin 3 → ℝ) (μt μb : ℝ) (hθ : ∀ k, 0 ≤ θ k) (hrr : r ≤ r') :
    Gb M r zt zb d dz θ ν μt μb ≤ Gb M r' zt zb d dz θ ν μt μb := by
  have hdiff : Gb M r' zt zb d dz θ ν μt μb - Gb M r zt zb d dz θ ν μt μb
      = (r' - r) * (4 * th' θ ^ 2 / (4 * ∑ k, θ k) + θ 0 - th' θ) := by
    unfold Gb; ring
  have hsum : ∑ k, θ k = θ 0 + th' θ := by simp [Fin.sum_univ_five, th']; ring
  have hcoef : 0 ≤ 4 * th' θ ^ 2 / (4 * ∑ k, θ k) + θ 0 - th' θ := by
    rcases (Finset.sum_nonneg fun k _ => hθ k : 0 ≤ ∑ k, θ k).lt_or_eq with hpos | hz
    · rw [hsum] at hpos ⊢
      have hne : θ 0 + th' θ ≠ 0 := hpos.ne'
      have e : 4 * th' θ ^ 2 / (4 * (θ 0 + th' θ)) + θ 0 - th' θ = θ 0 ^ 2 / (θ 0 + th' θ) := by
        field_simp
        ring
      rw [e]
      exact div_nonneg (sq_nonneg _) hpos.le
    · have hθz : ∀ k, θ k = 0 := fun k =>
        (Finset.sum_eq_zero_iff_of_nonneg (fun k _ => hθ k)).mp hz.symm k (Finset.mem_univ k)
      simp [th', hθz]
  nlinarith [mul_nonneg (sub_nonneg.mpr hrr) hcoef]

theorem Gb_smul (M : Fin 3 → Fin 3 → ℝ) (r zt zb : ℝ) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ)
    (ν : Fin 3 → ℝ) (μt μb t : ℝ) (ht : 0 < t) :
    Gb M r zt zb (fun j => t * d j) (t * dz) (fun k => t * θ k) (fun j => t * ν j) (t * μt) (t * μb)
      = t * Gb M r zt zb d dz θ ν μt μb := by
  have ht0 : t ≠ 0 := ht.ne'
  by_cases hz : ∑ k, θ k = 0
  · have hz' : ∑ k, t * θ k = 0 := by rw [← Finset.mul_sum, hz, mul_zero]
    simp only [Gb, hz, hz', mul_zero, div_zero, zero_add, wv, th', Fin.sum_univ_three, qf3]
    ring
  · have hz' : ∑ k, t * θ k = t * ∑ k, θ k := by rw [Finset.mul_sum]
    simp only [Gb, hz', wv, th', Fin.sum_univ_three, qf3]
    field_simp

end L6


namespace L6

/-! ## 8. The main lemma for one cell -/

theorem zT_true (C : ℝ) : zT true C = 1/2 := by simp [zT]
theorem zT_false (C : ℝ) : zT false C = C := by simp [zT]
theorem zB_true (C : ℝ) : zB true C = C := by simp [zB]
theorem zB_false (C : ℝ) : zB false C = 0 := by simp [zB]

/-- Facts that Lemma D4 needs for a point of the cylinder of p 0 (cyl = true). -/
theorem cyl_facts (p : Fin 4 → E) (o n : E) (r C : ℝ) (x : E) (hx : x ∈ cylBody p o n r C 0) :
    dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧ ∀ (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ)
      (ν : Fin 3 → ℝ) (μt μb : ℝ), Valid true d dz θ ν μt μb → (∀ j, 0 ≤ ν j * aco p o x j) ∧
        0 ≤ μt * (zT true C - ⟪x - o, n⟫_ℝ) ∧ 0 ≤ μb * (⟪x - o, n⟫_ℝ - zB true C) := by
  obtain ⟨h1, h2, h3, h4, h5⟩ := hx
  refine ⟨h1, h2, fun d dz θ ν μt μb hv => ⟨fun j => mul_nonneg (hv.2.1 j) (h5 j.succ), ?_, ?_⟩⟩
  · rw [zT_true]; exact mul_nonneg hv.2.2.1 (by linarith)
  · rw [zB_true]; exact mul_nonneg hv.2.2.2.1 (by linarith)

/-- Facts that Lemma D4 needs for a point of the deep cap (cyl = false). -/
theorem cap_facts (p : Fin 4 → E) (o n : E) (r C : ℝ) (x : E) (hx : x ∈ capBody p o n r C) :
    dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧ ∀ (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ)
      (ν : Fin 3 → ℝ) (μt μb : ℝ), Valid false d dz θ ν μt μb → (∀ j, 0 ≤ ν j * aco p o x j) ∧
        0 ≤ μt * (zT false C - ⟪x - o, n⟫_ℝ) ∧ 0 ≤ μb * (⟪x - o, n⟫_ℝ - zB false C) := by
  obtain ⟨h1, h2, h3⟩ := hx
  refine ⟨h1, h2, fun d dz θ ν μt μb hv => ?_⟩
  obtain ⟨hν0, hμb0⟩ := hv.2.2.2.2.1 rfl
  refine ⟨fun j => by rw [hν0 j, zero_mul], ?_, by rw [hμb0, zero_mul]⟩
  rw [zT_false]; exact mul_nonneg hv.2.2.1 (by linarith)

/-- e_0, e_1, e_2, n is a basis: every vector is Σ g_j e_j + g_z n. -/
theorem coords4 (p : Fin 4 → E) (n : E) (hn : ‖n‖ = 1) (hevn : ∀ j, ⟪ev p j, n⟫_ℝ = 0) (κ : ℝ) (hκ : 0 < κ)
    (hpd : ∀ g : Fin 3 → ℝ, κ * ∑ j, g j ^ 2 ≤ qf3 (Gm p) g g) (z : E) :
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
    have hsum : ∑ j : Fin 3, a j.castSucc ^ 2 = 0 := by
      have h1 := hpd (fun j => a j.castSucc)
      have hnn : 0 ≤ ∑ j : Fin 3, a j.castSucc ^ 2 := Finset.sum_nonneg fun j _ => sq_nonneg _
      rw [h0] at h1
      nlinarith
    refine Fin.lastCases ?_ (fun j => ?_) i
    · exact h3
    · have h := (Finset.sum_eq_zero_iff_of_nonneg (fun j _ => sq_nonneg (a (Fin.castSucc j)))).mp hsum j
        (Finset.mem_univ j)
      exact (pow_eq_zero_iff two_ne_zero).mp h
  have hspan := hli.span_eq_top_of_card_eq_finrank (by simp)
  have hz : z ∈ Submodule.span ℝ (Set.range f) := by rw [hspan]; exact Submodule.mem_top
  obtain ⟨a, ha⟩ := (Submodule.mem_span_range_iff_exists_fun ℝ).mp hz
  refine ⟨fun j => a j.castSucc, a (Fin.last 3), ?_⟩
  rw [← ha]
  conv_rhs => rw [Fin.sum_univ_castSucc]
  simp only [f, Fin.snoc_castSucc, Fin.snoc_last]

/-- **Main lemma.** Two points of one cell (cylinder of p 0 or deep cap) are at distance < 1. -/
theorem cell_dist_lt (r₀ C D : ℝ) (h13 : 1/3 < r₀) (hD0 : 0 < D) (hD1 : D < 1)
    (hD : 3 - 8 * r₀ ≤ D * (4 * r₀ - 1)) (cyl : Bool)
    (hdir : ∀ (d : Fin 3 → ℝ) (dz : ℝ), (d ≠ 0 ∨ dz ≠ 0) → DirGood4 D C cyl d dz)
    (p : Fin 4 → E) (w : Fin 4 → ℝ) (o n : E) (r : ℝ)
    (hr : ∀ a, dist (p a) o ^ 2 = r) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hw : ∀ a, 0 < w a)
    (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o) (hr0 : r₀ ≤ r) (hn : ‖n‖ = 1)
    (hpn : ∀ a, ⟪p a - o, n⟫_ℝ = 0) (S : Set E)
    (hS : ∀ x ∈ S, dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧
      ∀ (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ) (ν : Fin 3 → ℝ) (μt μb : ℝ), Valid cyl d dz θ ν μt μb →
        (∀ j, 0 ≤ ν j * aco p o x j) ∧ 0 ≤ μt * (zT cyl C - ⟪x - o, n⟫_ℝ) ∧
          0 ≤ μb * (⟪x - o, n⟫_ℝ - zB cyl C))
    (x y : E) (hx : x ∈ S) (hy : y ∈ S) : dist x y < 1 := by
  have hT := total_defect4 p w o r r₀ D hr hd hw hw1 ho hr0 h13 hD
  have hβ1 : ∑ v, bary p D v = 1 := bary_sum p D
  have hβ0 : ∀ v, 0 ≤ bary p D v := bary_nonneg p D hd hD0 hT
  have hG : Gm p = fun j l => ∑ v, bary p D v * vert3 D v j l := by
    funext j l; exact Gm_decomp p D hD0.ne' j l
  have hrb := r_le_bary p w o r D hr hd hw1 ho hD0 hD1.le hT
  have hpd : ∀ g : Fin 3 → ℝ, (1 - D) / 2 * ∑ j, g j ^ 2 ≤ qf3 (Gm p) g g := by
    intro g
    rw [hG, qf3_sum]
    calc (1 - D) / 2 * ∑ j, g j ^ 2 = ∑ v, bary p D v * ((1 - D) / 2 * ∑ j, g j ^ 2) := by
          rw [← Finset.sum_mul, hβ1, one_mul]
      _ ≤ ∑ v, bary p D v * qf3 (vert3 D v) g g :=
          Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (vert3_pd D hD0.le hD1.le v g) (hβ0 v)
  have hevn : ∀ j, ⟪ev p j, n⟫_ℝ = 0 := fun j => by
    have e : ev p j = (p j.succ - o) - (p 0 - o) := by simp only [ev]; abel
    rw [e, inner_sub_left, hpn, hpn, sub_zero]
  obtain ⟨d, gz, hg⟩ := coords4 p n hn hevn ((1 - D) / 2) (by linarith) hpd (y - x)
  have hyx : ∑ j, d j • ev p j - (-gz) • n = y - x := by rw [neg_smul, sub_neg_eq_add]; exact hg
  by_cases hxy : x = y
  · rw [hxy, dist_self]; norm_num
  have hd0 : d ≠ 0 ∨ -gz ≠ 0 := by
    by_contra hc
    push_neg at hc
    apply hxy
    rw [hc.1, hc.2] at hyx
    simp only [Pi.zero_apply, zero_smul, Finset.sum_const_zero, sub_zero] at hyx
    exact (sub_eq_zero.mp hyx.symm).symm
  obtain ⟨θ₁, ν₁, μt₁, μb₁, θ₂, ν₂, μt₂, μb₂, hv1, hv2, c, cz, hc⟩ := hdir d (-gz) hd0
  obtain ⟨hxo, hxp, hxm⟩ := hS x hx
  obtain ⟨hyo, hyp, hym⟩ := hS y hy
  obtain ⟨hx1, hx2, hx3⟩ := hxm d (-gz) θ₁ ν₁ μt₁ μb₁ hv1
  obtain ⟨hy1, hy2, hy3⟩ := hym (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂ hv2
  have hDx := lemmaD4 p o n x r (zT cyl C) (zB cyl C) hr hn hpn hxo hxp d (-gz) θ₁ ν₁ μt₁ μb₁ hv1.1
    hx1 hx2 hx3 hv1.2.2.2.2.2
  have hDy := lemmaD4 p o n y r (zT cyl C) (zB cyl C) hr hn hpn hyo hyp (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂
    hv2.1 hy1 hy2 hy3 hv2.2.2.2.2.2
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
  have hG1 : Gb (Gm p) r (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁
      ≤ ∑ v, bary p D v * Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁ := by
    calc Gb (Gm p) r (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁
        ≤ Gb (Gm p) (∑ v, bary p D v * rvert D v) (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁ :=
          Gb_mono_r _ _ _ _ _ _ _ _ _ _ _ hv1.1 hrb
      _ = _ := by rw [hG]; exact Gb_bary (bary p D) hβ1 (vert3 D) (rvert D) _ _ _ _ _ _ _ _
  have hG2 : Gb (Gm p) r (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂
      ≤ ∑ v, bary p D v * Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz))
          θ₂ ν₂ μt₂ μb₂ := by
    calc Gb (Gm p) r (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂
        ≤ Gb (Gm p) (∑ v, bary p D v * rvert D v) (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz))
            θ₂ ν₂ μt₂ μb₂ := Gb_mono_r _ _ _ _ _ _ _ _ _ _ _ hv2.1 hrb
      _ = _ := by rw [hG]; exact Gb_bary (bary p D) hβ1 (vert3 D) (rvert D) _ _ _ _ _ _ _ _
  -- the certificate inequality, averaged over the vertices
  have hlt : ∑ v, bary p D v * (Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁
        + Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂)
      < ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz)) := by
    obtain ⟨v₀, hv₀⟩ := Finite.exists_min (fun v => (qf3 (vert3 D v) (c v) d + cz v * (-gz))
      - (Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁
        + Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂))
    have hε := sub_pos.mpr (hc v₀).2
    have h1 : ∑ v, bary p D v * ((qf3 (vert3 D v₀) (c v₀) d + cz v₀ * (-gz))
          - (Gb (vert3 D v₀) (rvert D v₀) (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁
            + Gb (vert3 D v₀) (rvert D v₀) (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂))
        ≤ ∑ v, bary p D v * ((qf3 (vert3 D v) (c v) d + cz v * (-gz))
          - (Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁
            + Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂)) :=
      Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hv₀ v) (hβ0 v)
    rw [← Finset.sum_mul, hβ1, one_mul] at h1
    have e : ∑ v, bary p D v * ((qf3 (vert3 D v) (c v) d + cz v * (-gz))
          - (Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁
            + Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂))
        = ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz))
          - ∑ v, bary p D v * (Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁
            + Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂) := by
      rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
    linarith
  have hsplit : ∑ v, bary p D v * (Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁
        + Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂)
      = ∑ v, bary p D v * Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) d (-gz) θ₁ ν₁ μt₁ μb₁
        + ∑ v, bary p D v * Gb (vert3 D v) (rvert D v) (zT cyl C) (zB cyl C) (fun j => -d j) (-(-gz))
            θ₂ ν₂ μt₂ μb₂ := by
    rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
  have h1 : dist x y ^ 2 < ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz)) := by
    rw [hid]; linarith
  have hcs : ∀ v, (qf3 (vert3 D v) (c v) d + cz v * (-gz)) ^ 2 ≤ qf3 (vert3 D v) d d + (-gz) ^ 2 :=
    fun v => cs4 (vert3 D v) (vert3_symm D v) (vert3_psd D hD0.le hD1.le v) (c v) d (cz v) (-gz) (hc v).1
  have hn2 : ∑ v, bary p D v * (qf3 (vert3 D v) d d + (-gz) ^ 2) = dist x y ^ 2 := by
    rw [hN, hG, qf3_sum]
    have e : ∑ v, bary p D v * (qf3 (vert3 D v) d d + (-gz) ^ 2)
        = ∑ v, bary p D v * qf3 (vert3 D v) d d + (∑ v, bary p D v) * (-gz) ^ 2 := by
      rw [Finset.sum_mul, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
    rw [e, hβ1, one_mul]
  have h2 : (∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz))) ^ 2 ≤ dist x y ^ 2 := by
    calc (∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz))) ^ 2
        ≤ ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz)) ^ 2 := sq_sum_le _ _ hβ0 hβ1
      _ ≤ ∑ v, bary p D v * (qf3 (vert3 D v) d d + (-gz) ^ 2) :=
          Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hcs v) (hβ0 v)
      _ = dist x y ^ 2 := hn2
  have hδ := dist_nonneg (x := x) (y := y)
  have hM : 0 < ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz)) := by
    nlinarith [sq_nonneg (dist x y)]
  have hMd : ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz)) ≤ dist x y :=
    (pow_le_pow_iff_left₀ hM.le hδ two_ne_zero).mp h2
  nlinarith

/-! ## 9. From one cell to T4Cell; compactness -/

theorem cylBody_closed (p : Fin 4 → E) (o n : E) (r C : ℝ) (i : Fin 4) : IsClosed (cylBody p o n r C i) := by
  simp only [cylBody, Set.setOf_and, Set.setOf_forall]
  refine (isClosed_le (by fun_prop) (by fun_prop)).inter
    ((isClosed_iInter fun a => isClosed_le (by fun_prop) (by fun_prop)).inter
      ((isClosed_le (by fun_prop) (by fun_prop)).inter
        ((isClosed_le (by fun_prop) (by fun_prop)).inter
          (isClosed_iInter fun j => isClosed_le (by fun_prop) (by fun_prop)))))

theorem capBody_closed (p : Fin 4 → E) (o n : E) (r C : ℝ) : IsClosed (capBody p o n r C) := by
  simp only [capBody, Set.setOf_and, Set.setOf_forall]
  exact (isClosed_le (by fun_prop) (by fun_prop)).inter
    ((isClosed_iInter fun a => isClosed_le (by fun_prop) (by fun_prop)).inter
      (isClosed_le (by fun_prop) (by fun_prop)))

theorem diam_lt_one_of (S : Set E) (hS : IsCompact S) (h : ∀ x ∈ S, ∀ y ∈ S, dist x y < 1) :
    Metric.diam S < 1 := by
  rcases S.eq_empty_or_nonempty with hS0 | hne
  · rw [hS0, Metric.diam_empty]; norm_num
  obtain ⟨z, hz, hmax⟩ := (hS.prod hS).exists_isMaxOn (hne.prod hne) continuous_dist.continuousOn
  have hle : ∀ x ∈ S, ∀ y ∈ S, dist x y ≤ dist z.1 z.2 := fun x hx y hy =>
    isMaxOn_iff.mp hmax (x, y) (Set.mk_mem_prod hx hy)
  exact lt_of_le_of_lt (Metric.diam_le_of_forall_dist_le dist_nonneg hle) (h z.1 hz.1 z.2 hz.2)

theorem cylBody_compact (p : Fin 4 → E) (o n : E) (r C : ℝ) (i : Fin 4) : IsCompact (cylBody p o n r C i) :=
  Metric.isCompact_of_isClosed_isBounded (cylBody_closed p o n r C i)
    (Metric.isBounded_closedBall.subset fun _ hx => Metric.mem_closedBall.mpr (hx.2.1 0))

theorem capBody_compact (p : Fin 4 → E) (o n : E) (r C : ℝ) : IsCompact (capBody p o n r C) :=
  Metric.isCompact_of_isClosed_isBounded (capBody_closed p o n r C)
    (Metric.isBounded_closedBall.subset fun _ hx => Metric.mem_closedBall.mpr (hx.2.1 0))

/-! ## 10. Directions: scaling and the cube boundary -/

theorem valid_smul (cyl : Bool) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ) (ν : Fin 3 → ℝ) (μt μb t : ℝ)
    (ht : 0 < t) (h : Valid cyl d dz θ ν μt μb) :
    Valid cyl (fun j => t * d j) (t * dz) (fun k => t * θ k) (fun j => t * ν j) (t * μt) (t * μb) := by
  obtain ⟨h1, h2, h3, h4, h5, h6⟩ := h
  refine ⟨fun k => mul_nonneg ht.le (h1 k), fun j => mul_nonneg ht.le (h2 j), mul_nonneg ht.le h3,
    mul_nonneg ht.le h4, fun hc => ⟨fun j => by simp only [(h5 hc).1 j, mul_zero], by rw [(h5 hc).2, mul_zero]⟩, ?_⟩
  rcases h6 with hΘ | ⟨hw, hζ⟩
  · left; rw [← Finset.mul_sum]; exact mul_pos ht hΘ
  · right
    refine ⟨fun j => ?_, by linear_combination t * hζ⟩
    have h := hw j
    simp only [wv] at h ⊢
    linear_combination t * h

theorem dirGood4_smul (D C : ℝ) (cyl : Bool) (d : Fin 3 → ℝ) (dz t : ℝ) (ht : 0 < t)
    (h : DirGood4 D C cyl d dz) : DirGood4 D C cyl (fun j => t * d j) (t * dz) := by
  obtain ⟨θ₁, ν₁, μt₁, μb₁, θ₂, ν₂, μt₂, μb₂, hv1, hv2, c, cz, hc⟩ := h
  have e1 : (fun j => -(t * d j)) = (fun j => t * -d j) := by funext j; ring
  have e2 : -(t * dz) = t * -dz := by ring
  refine ⟨fun k => t * θ₁ k, fun j => t * ν₁ j, t * μt₁, t * μb₁, fun k => t * θ₂ k, fun j => t * ν₂ j,
    t * μt₂, t * μb₂, valid_smul cyl d dz θ₁ ν₁ μt₁ μb₁ t ht hv1, ?_, c, cz, fun v => ⟨(hc v).1, ?_⟩⟩
  · beta_reduce
    rw [e1, e2]
    exact valid_smul cyl (fun j => -d j) (-dz) θ₂ ν₂ μt₂ μb₂ t ht hv2
  · beta_reduce
    rw [e1, e2, Gb_smul _ _ _ _ _ _ _ _ _ _ t ht, Gb_smul _ _ _ _ (fun j => -d j) _ _ _ _ _ t ht,
      qf3_smul_right]
    have := (hc v).2
    nlinarith

/-- Any scaling-invariant property of directions that holds on T(∂[-1,1]⁴) holds for all d ≠ 0 (T surjective).
(Copied from agent lean5's P7Red.L5.cover_of_scale.) -/
theorem cover_of_scale (P : (Fin 4 → ℝ) → Prop) (hP : ∀ d t, 0 < t → P d → P (fun j => t * d j))
    (T : Matrix (Fin 4) (Fin 4) ℝ) (hT : Function.Surjective T.mulVec)
    (hcov : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) → P (T.mulVec u)) :
    ∀ d : Fin 4 → ℝ, d ≠ 0 → P d := by
  intro d hd
  obtain ⟨u', hu'⟩ := hT d
  obtain ⟨k, -, hk⟩ := Finset.exists_max_image Finset.univ (fun j => |u' j|) Finset.univ_nonempty
  have hpos : 0 < |u' k| := by
    by_contra hneg
    apply hd
    rw [← hu']
    have hz : u' = 0 := by
      funext j
      have h1 := hk j (Finset.mem_univ j)
      have h2 : |u' j| = 0 := le_antisymm (le_trans h1 (not_lt.mp hneg)) (abs_nonneg _)
      exact abs_eq_zero.mp h2
    rw [hz, Matrix.mulVec_zero]
  have hu : ∀ j, |(|u' k|)⁻¹ * u' j| ≤ 1 := fun j => by
    rw [abs_mul, abs_inv, abs_abs, inv_mul_le_iff₀ hpos, mul_one]
    exact hk j (Finset.mem_univ j)
  have hk1 : |(|u' k|)⁻¹ * u' k| = 1 := by
    rw [abs_mul, abs_inv, abs_abs, inv_mul_cancel₀ hpos.ne']
  have h := hcov (fun j => (|u' k|)⁻¹ * u' j) hu ⟨k, hk1⟩
  have e : T.mulVec (fun j => (|u' k|)⁻¹ * u' j) = fun j => (|u' k|)⁻¹ * d j := by
    have : (fun j => (|u' k|)⁻¹ * u' j) = (|u' k|)⁻¹ • u' := rfl
    rw [this, Matrix.mulVec_smul, hu']
    rfl
  rw [e] at h
  have h2 := hP _ (|u' k|) hpos h
  have e2 : (fun j => |u' k| * ((|u' k|)⁻¹ * d j)) = d := by
    funext j; exact mul_inv_cancel_left₀ hpos.ne' (d j)
  rw [e2] at h2
  exact h2

theorem surj_of_rightInv (T Ti : Matrix (Fin 4) (Fin 4) ℝ) (h : T * Ti = 1) : Function.Surjective T.mulVec :=
  fun d => ⟨Ti.mulVec d, by rw [Matrix.mulVec_mulVec, h, Matrix.one_mulVec]⟩

end L6

open L6

/-! ## 11. Deliverables -/

/-- **Reduction theorem.** If every direction (d, d_z) ≠ 0 is good for both cells, T4Cell r₀ C holds. -/
theorem T4Cell_of_dirGood (r₀ C D : ℝ) (h13 : 1/3 < r₀) (hD0 : 0 < D) (hD1 : D < 1)
    (hD : 3 - 8 * r₀ ≤ D * (4 * r₀ - 1))
    (hdir : ∀ (cyl : Bool) (d : Fin 3 → ℝ) (dz : ℝ), (d ≠ 0 ∨ dz ≠ 0) → DirGood4 D C cyl d dz) :
    T4Cell r₀ C := by
  intro p w o n r hr hd hw hw1 ho hr0 hn hpn
  refine ⟨diam_lt_one_of _ (capBody_compact p o n r C) fun x hx y hy =>
    cell_dist_lt r₀ C D h13 hD0 hD1 hD false (hdir false) p w o n r hr hd hw hw1 ho hr0 hn hpn
      (capBody p o n r C) (fun z hz => cap_facts p o n r C z hz) x y hx hy, fun i => ?_⟩
  have hcell : cylBody (fun a => p (Equiv.swap 0 i a)) o n r C 0 = cylBody p o n r C i := by
    ext x
    simp only [cylBody, Set.mem_ofPred_eq, Equiv.swap_apply_left]
    constructor
    · rintro ⟨h1, h2, h3, h4, h5⟩
      refine ⟨h1, fun a => ?_, h3, h4, fun j => ?_⟩
      · have h := h2 (Equiv.swap 0 i a); rwa [Equiv.swap_apply_self] at h
      · have h := h5 (Equiv.swap 0 i j); rwa [Equiv.swap_apply_self] at h
    · rintro ⟨h1, h2, h3, h4, h5⟩
      exact ⟨h1, fun a => h2 _, h3, h4, fun j => h5 _⟩
  rw [← hcell]
  exact diam_lt_one_of _ (cylBody_compact _ o n r C 0) fun x hx y hy =>
    cell_dist_lt r₀ C D h13 hD0 hD1 hD true (hdir true) (fun a => p (Equiv.swap 0 i a))
      (fun a => w (Equiv.swap 0 i a)) o n r (fun a => hr _) (fun a b => hd _ _) (fun a => hw _)
      ((Equiv.sum_comp (Equiv.swap 0 i) w).trans hw1)
      ((Equiv.sum_comp (Equiv.swap 0 i) (fun a => w a • p a)).trans ho) hr0 hn (fun a => hpn _)
      (cylBody _ o n r C 0) (fun z hz => cyl_facts _ o n r C z hz) x y hx hy

/-- **Direction cover.** Directions T u, u on the boundary of the cube, cover all (d, d_z) ≠ 0. -/
theorem dirGood4_of_cover (D C : ℝ) (cyl : Bool) (T : Matrix (Fin 4) (Fin 4) ℝ)
    (hT : Function.Surjective T.mulVec)
    (hcov : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
      DirGood4 D C cyl (fun j => T.mulVec u j.castSucc) (T.mulVec u (Fin.last 3))) :
    ∀ (d : Fin 3 → ℝ) (dz : ℝ), (d ≠ 0 ∨ dz ≠ 0) → DirGood4 D C cyl d dz := by
  have key := cover_of_scale (fun δ => DirGood4 D C cyl (fun j => δ j.castSucc) (δ (Fin.last 3)))
    (fun δ t ht h => dirGood4_smul D C cyl _ _ t ht h) T hT hcov
  intro d dz hne
  have h := key (Fin.snoc (α := fun _ => ℝ) d dz) ?_
  · simpa only [Fin.snoc_castSucc, Fin.snoc_last] using h
  · intro h0
    rcases hne with hd | hdz
    · apply hd
      funext j
      have := congrFun h0 j.castSucc
      simpa only [Fin.snoc_castSucc, Pi.zero_apply] using this
    · apply hdz
      have := congrFun h0 (Fin.last 3)
      simpa only [Fin.snoc_last, Pi.zero_apply] using this

/-- **T4Cell from a certificate cover** (the form the checker discharges). -/
theorem T4Cell_of_cover (r₀ C D : ℝ) (h13 : 1/3 < r₀) (hD0 : 0 < D) (hD1 : D < 1)
    (hD : 3 - 8 * r₀ ≤ D * (4 * r₀ - 1)) (T : Matrix (Fin 4) (Fin 4) ℝ) (hT : Function.Surjective T.mulVec)
    (hcov : ∀ (cyl : Bool) (u : Fin 4 → ℝ), (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
      DirGood4 D C cyl (fun j => T.mulVec u j.castSucc) (T.mulVec u (Fin.last 3))) : T4Cell r₀ C :=
  T4Cell_of_dirGood r₀ C D h13 hD0 hD1 hD fun cyl => dirGood4_of_cover D C cyl T hT (hcov cyl)

-- END lean6 T4Red BODY

end T4Red

#print axioms T4Red.T4Cell_of_dirGood
#print axioms T4Red.dirGood4_of_cover
#print axioms T4Red.T4Cell_of_cover
