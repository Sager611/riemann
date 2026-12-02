import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Rat.Floor
import Mathlib.Algebra.Order.Floor.Ring

/-! # P7Cell in Lean: assembled by Borsuk/agents/lean5/assemble_p7.py (shared header + lean5 reduction + lean4 checker) -/

open scoped InnerProductSpace

namespace P7Red

abbrev E := EuclideanSpace ℝ (Fin 4)
def contactCell (p : Fin 5 → E) (i : Fin 5) : Set E :=
  {x | ∀ j, dist x (p i) ≤ dist x (p j) ∧ dist x (p j) ≤ 1}
def P7Cell (r₀ : ℝ) : Prop := ∀ (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ),
  (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ∀ i, Metric.diam (contactCell p i) < 1
def qf (M : Fin 4 → Fin 4 → ℝ) (x y : Fin 4 → ℝ) : ℝ := ∑ j, ∑ l, x j * M j l * y l
def pa : Fin 10 → Fin 5 := ![0, 0, 0, 0, 1, 1, 1, 2, 2, 3]
def pb : Fin 10 → Fin 5 := ![1, 2, 3, 4, 2, 3, 4, 3, 4, 4]
noncomputable def qv (D : ℝ) (v : Fin 11) (a b : Fin 5) : ℝ :=
  if h : v = 0 then 1 else
    if (a = pa (v.pred h) ∧ b = pb (v.pred h)) ∨ (a = pb (v.pred h) ∧ b = pa (v.pred h)) then 1 - D else 1
noncomputable def gramOf (q : Fin 5 → Fin 5 → ℝ) (j k : Fin 4) : ℝ :=
  if j = k then q 0 j.succ else (q 0 j.succ + q 0 k.succ - q j.succ k.succ) / 2
noncomputable def vertR (D : ℝ) (v : Fin 11) : Fin 4 → Fin 4 → ℝ := gramOf (qv D v)
noncomputable def Gb (M : Fin 4 → Fin 4 → ℝ) (d ν θ : Fin 4 → ℝ) : ℝ :=
  qf M (fun j => d j + ν j - 2 * θ j) (fun j => d j + ν j - 2 * θ j) / (4 * ∑ j, θ j)
    + (∑ j, (d j + ν j - 2 * θ j) * M j j) / 2 + ∑ j, θ j
def Valid (ν θ : Fin 4 → ℝ) : Prop := (∀ j, 0 ≤ ν j) ∧ (∀ j, 0 ≤ θ j) ∧ 0 < ∑ j, θ j
def DirGood (Ev : Fin 11 → Fin 4 → Fin 4 → ℝ) (d : Fin 4 → ℝ) : Prop :=
  ∃ ν₁ θ₁ ν₂ θ₂ : Fin 4 → ℝ, Valid ν₁ θ₁ ∧ Valid ν₂ θ₂ ∧ ∃ c : Fin 11 → Fin 4 → ℝ, ∀ v,
    qf (Ev v) (c v) (c v) ≤ 1 ∧ Gb (Ev v) d ν₁ θ₁ + Gb (Ev v) (fun j => -d j) ν₂ θ₂ < qf (Ev v) (c v) d

-- BEGIN lean5 BODY

/-! ## 0. Generalized validity (rule B; not part of INTERFACE v1) -/

/-- Valid multipliers for direction d: ν ≥ 0, θ ≥ 0, and Θ = Σθ > 0 or ω = d + ν - 2θ = 0. -/
def ValidFor (d ν θ : Fin 4 → ℝ) : Prop :=
  (∀ j, 0 ≤ ν j) ∧ (∀ j, 0 ≤ θ j) ∧ (0 < ∑ j, θ j ∨ ∀ j, d j + ν j - 2 * θ j = 0)

/-- `DirGood` with `ValidFor` in place of `Valid`. -/
def DirGoodB (Ev : Fin 11 → Fin 4 → Fin 4 → ℝ) (d : Fin 4 → ℝ) : Prop :=
  ∃ ν₁ θ₁ ν₂ θ₂ : Fin 4 → ℝ, ValidFor d ν₁ θ₁ ∧ ValidFor (fun j => -d j) ν₂ θ₂ ∧ ∃ c : Fin 11 → Fin 4 → ℝ, ∀ v,
    qf (Ev v) (c v) (c v) ≤ 1 ∧ Gb (Ev v) d ν₁ θ₁ + Gb (Ev v) (fun j => -d j) ν₂ θ₂ < qf (Ev v) (c v) d

theorem Valid.validFor {ν θ : Fin 4 → ℝ} (h : Valid ν θ) (d : Fin 4 → ℝ) : ValidFor d ν θ :=
  ⟨h.1, h.2.1, Or.inl h.2.2⟩

theorem DirGood.dirGoodB {Ev : Fin 11 → Fin 4 → Fin 4 → ℝ} {d : Fin 4 → ℝ} (h : DirGood Ev d) :
    DirGoodB Ev d := by
  obtain ⟨ν₁, θ₁, ν₂, θ₂, h1, h2, c, hc⟩ := h
  exact ⟨ν₁, θ₁, ν₂, θ₂, h1.validFor d, h2.validFor _, c, hc⟩

/-! Auxiliary lemmas live in namespace `P7Red.L5` (no name clashes with other bodies after `open P7Red`). -/

namespace L5

/-! ## 1. Bilinear-form algebra -/

theorem qf_sum (β : Fin 11 → ℝ) (Ev : Fin 11 → Fin 4 → Fin 4 → ℝ) (x y : Fin 4 → ℝ) :
    qf (fun j l => ∑ v, β v * Ev v j l) x y = ∑ v, β v * qf (Ev v) x y := by
  simp only [qf, Fin.sum_univ_four, Finset.mul_sum, Finset.sum_mul, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun v _ => ?_
  ring

theorem qf_smul_right (M : Fin 4 → Fin 4 → ℝ) (x y : Fin 4 → ℝ) (t : ℝ) :
    qf M x (fun j => t * y j) = t * qf M x y := by
  simp only [qf, Fin.sum_univ_four]
  ring

theorem qf_smul_smul (M : Fin 4 → Fin 4 → ℝ) (x : Fin 4 → ℝ) (t : ℝ) :
    qf M (fun j => t * x j) (fun j => t * x j) = t ^ 2 * qf M x x := by
  simp only [qf, Fin.sum_univ_four]
  ring

theorem qf_sub_sub (M : Fin 4 → Fin 4 → ℝ) (x y : Fin 4 → ℝ) (t : ℝ) :
    qf M (fun j => t * x j - y j) (fun j => t * x j - y j)
      = t ^ 2 * qf M x x - t * qf M x y - t * qf M y x + qf M y y := by
  simp only [qf, Fin.sum_univ_four]
  ring

theorem qf_symm (M : Fin 4 → Fin 4 → ℝ) (hM : ∀ j k, M j k = M k j) (x y : Fin 4 → ℝ) :
    qf M x y = qf M y x := by
  simp only [qf, Fin.sum_univ_four, hM 1 0, hM 2 0, hM 3 0, hM 2 1, hM 3 1, hM 3 2]
  ring

/-- Cauchy–Schwarz in the form needed: c ᵀMc ≤ 1 ⇒ (cᵀMd)² ≤ dᵀMd (M symmetric PSD). -/
theorem cs_lite (M : Fin 4 → Fin 4 → ℝ) (hM : ∀ j k, M j k = M k j) (hpsd : ∀ x, 0 ≤ qf M x x)
    (c d : Fin 4 → ℝ) (hc : qf M c c ≤ 1) : qf M c d ^ 2 ≤ qf M d d := by
  have h := hpsd (fun j => qf M c d * c j - d j)
  rw [qf_sub_sub, qf_symm M hM d c] at h
  nlinarith [mul_nonneg (sub_nonneg.mpr hc) (sq_nonneg (qf M c d))]

theorem sum_affine (β : Fin 11 → ℝ) (hβ : ∑ v, β v = 1) (A B : Fin 11 → ℝ) (c₁ c₂ Θ : ℝ) :
    ∑ v, β v * (A v / c₁ + B v / c₂ + Θ) = (∑ v, β v * A v) / c₁ + (∑ v, β v * B v) / c₂ + Θ := by
  calc ∑ v, β v * (A v / c₁ + B v / c₂ + Θ) = ∑ v, (β v * A v / c₁ + β v * B v / c₂ + β v * Θ) :=
        Finset.sum_congr rfl fun v _ => by ring
    _ = (∑ v, β v * A v) / c₁ + (∑ v, β v * B v) / c₂ + (∑ v, β v) * Θ := by
        rw [Finset.sum_add_distrib, Finset.sum_add_distrib, Finset.sum_div, Finset.sum_div, Finset.sum_mul]
    _ = _ := by rw [hβ, one_mul]

/-- Lemma-D bound is affine in M (shared multipliers). -/
theorem Gb_sum (β : Fin 11 → ℝ) (hβ : ∑ v, β v = 1) (Ev : Fin 11 → Fin 4 → Fin 4 → ℝ)
    (d ν θ : Fin 4 → ℝ) :
    Gb (fun j l => ∑ v, β v * Ev v j l) d ν θ = ∑ v, β v * Gb (Ev v) d ν θ := by
  unfold Gb
  rw [qf_sum]
  have hB : ∑ j, (d j + ν j - 2 * θ j) * ∑ v, β v * Ev v j j
      = ∑ v, β v * ∑ j, (d j + ν j - 2 * θ j) * Ev v j j := by
    simp only [Fin.sum_univ_four, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun v _ => ?_
    ring
  rw [hB]
  exact (sum_affine β hβ (fun v => qf (Ev v) (fun j => d j + ν j - 2 * θ j) (fun j => d j + ν j - 2 * θ j))
    (fun v => ∑ j, (d j + ν j - 2 * θ j) * Ev v j j) (4 * ∑ j, θ j) 2 (∑ j, θ j)).symm

/-- If ω = 0 the Lemma-D bound is Θ. -/
theorem Gb_of_omega (M : Fin 4 → Fin 4 → ℝ) (d ν θ : Fin 4 → ℝ) (hω : ∀ j, d j + ν j - 2 * θ j = 0) :
    Gb M d ν θ = ∑ j, θ j := by
  unfold Gb
  simp [qf, hω]

/-- Lemma-D bound is 1-homogeneous in (d, ν, θ). -/
theorem Gb_smul (M : Fin 4 → Fin 4 → ℝ) (d ν θ : Fin 4 → ℝ) (t : ℝ) (ht : 0 < t)
    (hv : 0 < ∑ j, θ j ∨ ∀ j, d j + ν j - 2 * θ j = 0) :
    Gb M (fun j => t * d j) (fun j => t * ν j) (fun j => t * θ j) = t * Gb M d ν θ := by
  rcases hv with hΘ | hω
  · unfold Gb
    beta_reduce
    have e : (fun j => t * d j + t * ν j - 2 * (t * θ j)) = (fun j => t * (d j + ν j - 2 * θ j)) := by
      funext j; ring
    have e2 : ∑ j, (t * d j + t * ν j - 2 * (t * θ j)) * M j j
        = t * ∑ j, (d j + ν j - 2 * θ j) * M j j := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
    rw [e, qf_smul_smul, e2, ← Finset.mul_sum]
    field_simp
  · have hω' : ∀ j, t * d j + t * ν j - 2 * (t * θ j) = 0 := fun j => by
      linear_combination t * hω j
    rw [Gb_of_omega M d ν θ hω, Gb_of_omega M _ _ _ hω', Finset.mul_sum]

/-! ## 2. Vertex Gram matrices -/

@[simp] theorem qv_zero (D : ℝ) (a b : Fin 5) : qv D 0 a b = 1 := by simp [qv]

@[simp] theorem qv_succ (D : ℝ) (k : Fin 10) (a b : Fin 5) :
    qv D k.succ a b = if (a = pa k ∧ b = pb k) ∨ (a = pb k ∧ b = pa k) then 1 - D else 1 := by
  simp [qv, Fin.succ_ne_zero]

theorem qv_symm (D : ℝ) (v : Fin 11) (a b : Fin 5) : qv D v a b = qv D v b a := by
  unfold qv
  split_ifs <;> first | rfl | (exfalso; tauto)

theorem gramOf_symm (q : Fin 5 → Fin 5 → ℝ) (hq : ∀ a b, q a b = q b a) (j k : Fin 4) :
    gramOf q j k = gramOf q k j := by
  unfold gramOf
  split_ifs with h1 h2 h2
  · subst h1; rfl
  · exact absurd h1.symm h2
  · exact absurd h2.symm h1
  · rw [hq j.succ k.succ]; ring

theorem vert_symm (D : ℝ) (v : Fin 11) (j k : Fin 4) : vertR D v j k = vertR D v k j :=
  gramOf_symm _ (qv_symm D v) j k

/-- Uniform positive definiteness of the vertex Gram matrices for 0 ≤ D ≤ 1. -/
theorem vert_pd (D : ℝ) (h0 : 0 ≤ D) (h1 : D ≤ 1) (v : Fin 11) (x : Fin 4 → ℝ) :
    (1 - D) / 2 * ∑ j, x j ^ 2 ≤ qf (vertR D v) x x := by
  have hS := sq_nonneg (x 0 + x 1 + x 2 + x 3)
  have h1D : 0 ≤ 1 - D := by linarith
  have a0 := mul_nonneg h0 (sq_nonneg (x 0))
  have a1 := mul_nonneg h0 (sq_nonneg (x 1))
  have a2 := mul_nonneg h0 (sq_nonneg (x 2))
  have a3 := mul_nonneg h0 (sq_nonneg (x 3))
  have aS := mul_nonneg h1D hS
  have m0 := mul_nonneg h0 (sq_nonneg (x 0 - (x 0 + x 1 + x 2 + x 3)))
  have m1 := mul_nonneg h0 (sq_nonneg (x 1 - (x 0 + x 1 + x 2 + x 3)))
  have m2 := mul_nonneg h0 (sq_nonneg (x 2 - (x 0 + x 1 + x 2 + x 3)))
  have m3 := mul_nonneg h0 (sq_nonneg (x 3 - (x 0 + x 1 + x 2 + x 3)))
  have b01 := mul_nonneg h0 (sq_nonneg (x 0 + x 1))
  have b02 := mul_nonneg h0 (sq_nonneg (x 0 + x 2))
  have b03 := mul_nonneg h0 (sq_nonneg (x 0 + x 3))
  have b12 := mul_nonneg h0 (sq_nonneg (x 1 + x 2))
  have b13 := mul_nonneg h0 (sq_nonneg (x 1 + x 3))
  have b23 := mul_nonneg h0 (sq_nonneg (x 2 + x 3))
  refine Fin.cases ?_ (fun k => ?_) v
  · simp [vertR, gramOf, qf, Fin.sum_univ_four]
    linarith
  · simp only [vertR, qf, Fin.sum_univ_four, gramOf, qv_succ]
    fin_cases k <;> simp [pa, pb] <;> linarith

theorem vert_psd (D : ℝ) (h0 : 0 ≤ D) (h1 : D ≤ 1) (v : Fin 11) (x : Fin 4 → ℝ) :
    0 ≤ qf (vertR D v) x x :=
  le_trans (mul_nonneg (by linarith) (Finset.sum_nonneg fun j _ => sq_nonneg (x j))) (vert_pd D h0 h1 v x)

/-! ## 3. Cell-0 frame: a-coordinates, Gram identities, Lemma D (S5, S6) -/

/-- e_j = p_{j+1} - p_0. -/
def ev (p : Fin 5 → E) (j : Fin 4) : E := p j.succ - p 0

/-- Gram matrix of the e_j. -/
noncomputable def Gm (p : Fin 5 → E) (j l : Fin 4) : ℝ := ⟪ev p j, ev p l⟫_ℝ

/-- a-coordinates of x in the cell-0 frame: a_j = (|x - p_{j+1}|² - |x - p_0|²)/2. -/
noncomputable def aco (p : Fin 5 → E) (x : E) (j : Fin 4) : ℝ :=
  (dist x (p j.succ) ^ 2 - dist x (p 0) ^ 2) / 2

theorem inner_comb (p : Fin 5 → E) (c d : Fin 4 → ℝ) :
    ⟪∑ j, c j • ev p j, ∑ l, d l • ev p l⟫_ℝ = qf (Gm p) c d := by
  unfold qf Gm
  rw [sum_inner]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [real_inner_smul_left, inner_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [real_inner_smul_right]
  ring

theorem norm_comb_sq (p : Fin 5 → E) (c : Fin 4 → ℝ) : ‖∑ j, c j • ev p j‖ ^ 2 = qf (Gm p) c c := by
  rw [← real_inner_self_eq_norm_sq, inner_comb]

theorem aco_eq (p : Fin 5 → E) (x : E) (j : Fin 4) :
    aco p x j = ‖ev p j‖ ^ 2 / 2 - ⟪x - p 0, ev p j⟫_ℝ := by
  have h : x - p j.succ = (x - p 0) - ev p j := by simp only [ev]; abel
  unfold aco
  rw [dist_eq_norm, dist_eq_norm, h, norm_sub_sq_real]
  ring

theorem mem_cell0 {p : Fin 5 → E} {x : E} (hx : x ∈ contactCell p 0) (j : Fin 4) :
    0 ≤ aco p x j ∧ ‖x - p 0‖ ^ 2 - 2 * ⟪x - p 0, ev p j⟫_ℝ + ‖ev p j‖ ^ 2 ≤ 1 := by
  have hx' : ∀ i, dist x (p 0) ≤ dist x (p i) ∧ dist x (p i) ≤ 1 := hx
  obtain ⟨h1, h2⟩ := hx' j.succ
  constructor
  · unfold aco
    have := pow_le_pow_left₀ dist_nonneg h1 2
    linarith
  · have h : x - p j.succ = (x - p 0) - ev p j := by simp only [ev]; abel
    have h3 : dist x (p j.succ) ^ 2 ≤ 1 := pow_le_one₀ dist_nonneg h2
    rw [dist_eq_norm, h, norm_sub_sq_real] at h3
    linarith

/-- **Lemma D** (S6, weak duality): for x in the cell and valid multipliers, ⟨d, a(x)⟩ ≤ G(Gram; d, ν, θ). -/
theorem lemmaD (p : Fin 5 → E) (x : E) (hx : x ∈ contactCell p 0) (d ν θ : Fin 4 → ℝ)
    (hv : ValidFor d ν θ) : ∑ j, d j * aco p x j ≤ Gb (Gm p) d ν θ := by
  obtain ⟨hν, hθ, hΘω⟩ := hv
  have hc := fun j => mem_cell0 hx j
  have s1 : ∑ j, d j * aco p x j ≤ ∑ j, (d j * aco p x j + ν j * aco p x j
      + θ j * (1 - (‖x - p 0‖ ^ 2 - 2 * ⟪x - p 0, ev p j⟫_ℝ + ‖ev p j‖ ^ 2))) := by
    apply Finset.sum_le_sum
    intro j _
    have h1 := mul_nonneg (hν j) (hc j).1
    have h2 := mul_nonneg (hθ j) (sub_nonneg.mpr (hc j).2)
    linarith
  have s2 : ∑ j, (d j * aco p x j + ν j * aco p x j
      + θ j * (1 - (‖x - p 0‖ ^ 2 - 2 * ⟪x - p 0, ev p j⟫_ℝ + ‖ev p j‖ ^ 2)))
      = (∑ j, (d j + ν j - 2 * θ j) * ‖ev p j‖ ^ 2) / 2
        - ⟪x - p 0, ∑ j, (d j + ν j - 2 * θ j) • ev p j⟫_ℝ + ∑ j, θ j - (∑ j, θ j) * ‖x - p 0‖ ^ 2 := by
    simp only [aco_eq, inner_sum, real_inner_smul_right]
    simp only [Fin.sum_univ_four]
    ring
  rcases hΘω with hΘ | hω
  · have s3 : -⟪x - p 0, ∑ j, (d j + ν j - 2 * θ j) • ev p j⟫_ℝ - (∑ j, θ j) * ‖x - p 0‖ ^ 2
        ≤ ‖∑ j, (d j + ν j - 2 * θ j) • ev p j‖ ^ 2 / (4 * ∑ j, θ j) := by
      have h := norm_add_sq_real ((2 * ∑ j, θ j) • (x - p 0)) (∑ j, (d j + ν j - 2 * θ j) • ev p j)
      rw [norm_smul, real_inner_smul_left, Real.norm_eq_abs, abs_of_pos (by linarith)] at h
      have h0 : 0 ≤ ‖(2 * ∑ j, θ j) • (x - p 0) + ∑ j, (d j + ν j - 2 * θ j) • ev p j‖ ^ 2 := sq_nonneg _
      rw [le_div_iff₀ (by linarith)]
      nlinarith
    have s4 : ‖∑ j, (d j + ν j - 2 * θ j) • ev p j‖ ^ 2 = qf (Gm p) (fun j => d j + ν j - 2 * θ j)
        (fun j => d j + ν j - 2 * θ j) := norm_comb_sq p _
    have s5 : ∑ j, (d j + ν j - 2 * θ j) * ‖ev p j‖ ^ 2 = ∑ j, (d j + ν j - 2 * θ j) * Gm p j j :=
      Finset.sum_congr rfl fun j _ => by rw [Gm, real_inner_self_eq_norm_sq]
    unfold Gb
    rw [← s4, ← s5]
    linarith
  · have hΘ0 : 0 ≤ ∑ j, θ j := Finset.sum_nonneg fun j _ => hθ j
    have hW : ∑ j, (d j + ν j - 2 * θ j) • ev p j = 0 := by simp [hω]
    have hS : ∑ j, (d j + ν j - 2 * θ j) * ‖ev p j‖ ^ 2 = 0 := by simp [hω]
    rw [Gb_of_omega (Gm p) d ν θ hω]
    rw [hW, hS, inner_zero_right] at s2
    nlinarith [mul_nonneg hΘ0 (sq_nonneg ‖x - p 0‖)]

/-- Distance identity: if Σ d_j e_j = y - x then |x - y|² = ⟨d, a(x)⟩ + ⟨-d, a(y)⟩. -/
theorem dist_identity (p : Fin 5 → E) (x y : E) (d : Fin 4 → ℝ) (hd : ∑ j, d j • ev p j = y - x) :
    dist x y ^ 2 = ∑ j, d j * aco p x j + ∑ j, (-d j) * aco p y j := by
  have h : ∑ j, d j * aco p x j + ∑ j, (-d j) * aco p y j = ⟪y - x, ∑ j, d j • ev p j⟫_ℝ := by
    simp only [aco_eq, inner_sum, real_inner_smul_right]
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    have : ⟪y - x, ev p j⟫_ℝ = ⟪y - p 0, ev p j⟫_ℝ - ⟪x - p 0, ev p j⟫_ℝ := by
      rw [← inner_sub_left]; congr 1; abel
    rw [this]; ring
  rw [h, hd, real_inner_self_eq_norm_sq, dist_comm, dist_eq_norm]

/-- The Gram matrix is `gramOf` of the squared distances. -/
theorem Gm_eq_gramOf (p : Fin 5 → E) (j k : Fin 4) :
    Gm p j k = gramOf (fun a b => dist (p a) (p b) ^ 2) j k := by
  unfold Gm gramOf ev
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

/-! ## 4. The configuration simplex (S1–S4) -/

/-- Defect s_k = 1 - |p_a - p_b|² of pair k. -/
noncomputable def sv (p : Fin 5 → E) (k : Fin 10) : ℝ := 1 - dist (p (pa k)) (p (pb k)) ^ 2

/-- Barycentric coordinates of s in Δ = conv{0, D e_k}: β_0 = 1 - Σs/D, β_{k+1} = s_k/D. -/
noncomputable def bary (p : Fin 5 → E) (D : ℝ) : Fin 11 → ℝ :=
  Fin.cons (1 - (∑ k, sv p k) / D) (fun k => sv p k / D)

theorem sv_nonneg (p : Fin 5 → E) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (k : Fin 10) : 0 ≤ sv p k :=
  sub_nonneg.mpr (pow_le_one₀ dist_nonneg (hd _ _))

theorem bary_sum (p : Fin 5 → E) (D : ℝ) : ∑ v, bary p D v = 1 := by
  rw [Fin.sum_univ_succ]
  simp only [bary, Fin.cons_zero, Fin.cons_succ]
  rw [← Finset.sum_div]
  ring

theorem bary_nonneg (p : Fin 5 → E) (D : ℝ) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hD0 : 0 < D)
    (hT : ∑ k, sv p k ≤ D) (v : Fin 11) : 0 ≤ bary p D v := by
  refine Fin.cases ?_ (fun k => ?_) v
  · simp only [bary, Fin.cons_zero]
    rw [sub_nonneg, div_le_one hD0]
    exact hT
  · simp only [bary, Fin.cons_succ]
    exact div_nonneg (sv_nonneg p hd k) hD0.le

def pairIdx : Fin 5 → Fin 5 → Fin 10 :=
  ![![0, 0, 1, 2, 3], ![0, 0, 4, 5, 6], ![1, 4, 0, 7, 8], ![2, 5, 7, 0, 9], ![3, 6, 8, 9, 0]]

theorem pair_match : ∀ a b : Fin 5, a ≠ b → ∀ k : Fin 10,
    ((a = pa k ∧ b = pb k) ∨ (a = pb k ∧ b = pa k)) ↔ k = pairIdx a b := by decide

theorem pair_ends : ∀ a b : Fin 5, a ≠ b →
    (pa (pairIdx a b) = a ∧ pb (pairIdx a b) = b) ∨ (pa (pairIdx a b) = b ∧ pb (pairIdx a b) = a) := by
  decide

/-- The squared distances are the β-combination of the vertex squared distances (off the diagonal). -/
theorem q_decomp (p : Fin 5 → E) (D : ℝ) (hD : D ≠ 0) (a b : Fin 5) (hab : a ≠ b) :
    ∑ v, bary p D v * qv D v a b = dist (p a) (p b) ^ 2 := by
  rw [Fin.sum_univ_succ]
  simp only [bary, Fin.cons_zero, Fin.cons_succ, qv_zero, qv_succ]
  have h1 : ∀ k : Fin 10, sv p k / D * (if (a = pa k ∧ b = pb k) ∨ (a = pb k ∧ b = pa k) then 1 - D else 1)
      = sv p k / D - (if k = pairIdx a b then sv p k else 0) := by
    intro k
    have hm := pair_match a b hab k
    split_ifs with h3 h4 h4
    · rw [mul_sub, mul_one, div_mul_cancel₀ _ hD]
    · exact absurd (hm.mp h3) h4
    · exact absurd (hm.mpr h4) h3
    · ring
  simp only [h1, Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  have h2 : sv p (pairIdx a b) = 1 - dist (p a) (p b) ^ 2 := by
    unfold sv
    rcases pair_ends a b hab with ⟨e1, e2⟩ | ⟨e1, e2⟩
    · rw [e1, e2]
    · rw [e1, e2, dist_comm]
  rw [h2, ← Finset.sum_div]
  ring

theorem gramOf_lin (β : Fin 11 → ℝ) (f : Fin 11 → Fin 5 → Fin 5 → ℝ) (j k : Fin 4) :
    gramOf (fun a b => ∑ v, β v * f v a b) j k = ∑ v, β v * gramOf (f v) j k := by
  unfold gramOf
  split_ifs
  · rfl
  · rw [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.sum_div]
    exact Finset.sum_congr rfl fun v _ => by ring

theorem gramOf_congr (q q' : Fin 5 → Fin 5 → ℝ) (h : ∀ a b, a ≠ b → q a b = q' a b) (j k : Fin 4) :
    gramOf q j k = gramOf q' j k := by
  unfold gramOf
  have hj : (0 : Fin 5) ≠ j.succ := (Fin.succ_ne_zero j).symm
  have hk : (0 : Fin 5) ≠ k.succ := (Fin.succ_ne_zero k).symm
  split_ifs with hjk
  · exact h _ _ hj
  · have hjk' : j.succ ≠ k.succ := fun e => hjk (Fin.succ_injective _ e)
    rw [h _ _ hj, h _ _ hk, h _ _ hjk']

/-- **S4.** The Gram matrix of the configuration is Σ_v β_v E_v. -/
theorem Gm_decomp (p : Fin 5 → E) (D : ℝ) (hD : D ≠ 0) (j k : Fin 4) :
    Gm p j k = ∑ v, bary p D v * vertR D v j k := by
  rw [Gm_eq_gramOf]
  unfold vertR
  rw [← gramOf_lin]
  exact gramOf_congr _ _ (fun a b hab => (q_decomp p D hD a b hab).symm) j k

/-! ## 5. Jung identity and total defect (S1, S2; P7_note Lemmas E, S) -/

/-- Jung identity: Σ_b w_b Σ_a w_a |p_a - p_b|² = 2r. -/
theorem jung_sum (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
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

/-- Symmetric sums with zero diagonal as sums over the 10 pairs. -/
theorem sum_pairs (f : Fin 5 → Fin 5 → ℝ) (hs : ∀ a b, f a b = f b a) (h0 : ∀ a, f a a = 0) :
    ∑ b, ∑ a, f a b = 2 * ∑ k, f (pa k) (pb k) := by
  have e10 := hs 1 0
  have e20 := hs 2 0
  have e30 := hs 3 0
  have e40 := hs 4 0
  have e21 := hs 2 1
  have e31 := hs 3 1
  have e41 := hs 4 1
  have e32 := hs 3 2
  have e42 := hs 4 2
  have e43 := hs 4 3
  simp [Fin.sum_univ_succ, pa, pb, h0]
  linarith

theorem jung_pairs (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o) :
    r = ∑ k, w (pa k) * w (pb k) * dist (p (pa k)) (p (pb k)) ^ 2 := by
  have h := jung_sum p w o r hr hw1 ho
  have h2 := sum_pairs (fun a b => w a * w b * dist (p a) (p b) ^ 2)
    (fun a b => by rw [dist_comm (p a) (p b)]; ring) (fun a => by simp)
  have h3 : ∑ b, w b * ∑ a, w a * dist (p a) (p b) ^ 2 = ∑ b, ∑ a, w a * w b * dist (p a) (p b) ^ 2 := by
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun a _ => by ring
  rw [h3] at h
  linarith

theorem csum (w : Fin 5 → ℝ) (hw1 : ∑ a, w a = 1) :
    ∑ k, w (pa k) * w (pb k) = (1 - ∑ a, w a ^ 2) / 2 := by
  simp only [Fin.sum_univ_five] at hw1 ⊢
  simp [Fin.sum_univ_succ, pa, pb]
  linear_combination ((w 0 + w 1 + w 2 + w 3 + w 4 + 1) / 2) * hw1

/-- Lemma E polynomial inequality (pair (0,1)): Σx = 1, 0 ≤ T ≤ 1 ⇒ ((1 - Σx²)/2 - T x₀x₁)(5 + 3T) ≤ 2 + T.
Certificate: (5+3T)·gap = (1-T)/2 (A² + B²) + T/2 (A + B)² + ΣC²/2 + (T+1)(3T+5)(Σx - 1),
A = (5+3T)x₀ - 1, B = (5+3T)x₁ - 1, C_c = (5+3T)x_c - (1+T) (py/poly_defect.py). -/
theorem poly_defect (x0 x1 x2 x3 x4 T : ℝ) (hs : x0 + x1 + x2 + x3 + x4 = 1) (hT0 : 0 ≤ T) (hT1 : T ≤ 1) :
    ((1 - (x0 ^ 2 + x1 ^ 2 + x2 ^ 2 + x3 ^ 2 + x4 ^ 2)) / 2 - T * (x0 * x1)) * (5 + 3 * T) ≤ 2 + T := by
  have key : (5 + 3 * T) * (2 + T - ((1 - (x0 ^ 2 + x1 ^ 2 + x2 ^ 2 + x3 ^ 2 + x4 ^ 2)) / 2
        - T * (x0 * x1)) * (5 + 3 * T))
      = (1 - T) / 2 * (((5 + 3 * T) * x0 - 1) ^ 2 + ((5 + 3 * T) * x1 - 1) ^ 2)
        + T / 2 * ((5 + 3 * T) * x0 - 1 + ((5 + 3 * T) * x1 - 1)) ^ 2
        + (((5 + 3 * T) * x2 - (1 + T)) ^ 2 + ((5 + 3 * T) * x3 - (1 + T)) ^ 2
          + ((5 + 3 * T) * x4 - (1 + T)) ^ 2) / 2 := by
    linear_combination (T + 1) * (3 * T + 5) * hs
  have h1 : 0 ≤ (1 - T) / 2 := by linarith
  have h2 : 0 ≤ T / 2 := by linarith
  have hnn : 0 ≤ (1 - T) / 2 * (((5 + 3 * T) * x0 - 1) ^ 2 + ((5 + 3 * T) * x1 - 1) ^ 2)
        + T / 2 * ((5 + 3 * T) * x0 - 1 + ((5 + 3 * T) * x1 - 1)) ^ 2
        + (((5 + 3 * T) * x2 - (1 + T)) ^ 2 + ((5 + 3 * T) * x3 - (1 + T)) ^ 2
          + ((5 + 3 * T) * x4 - (1 + T)) ^ 2) / 2 :=
    add_nonneg (add_nonneg (mul_nonneg h1 (by positivity)) (mul_nonneg h2 (sq_nonneg _))) (by positivity)
  rw [← key] at hnn
  have hm : 0 < 5 + 3 * T := by linarith
  nlinarith

theorem poly_pair (w : Fin 5 → ℝ) (hw1 : ∑ a, w a = 1) (k : Fin 10) (T : ℝ) (h0 : 0 ≤ T) (h1 : T ≤ 1) :
    ((1 - ∑ a, w a ^ 2) / 2 - T * (w (pa k) * w (pb k))) * (5 + 3 * T) ≤ 2 + T := by
  have hs : w 0 + w 1 + w 2 + w 3 + w 4 = 1 := by simpa [Fin.sum_univ_five] using hw1
  have key : ∀ a b c d e : Fin 5, w a + w b + w c + w d + w e = 1 →
      w a ^ 2 + w b ^ 2 + w c ^ 2 + w d ^ 2 + w e ^ 2 = ∑ i, w i ^ 2 →
      ((1 - ∑ i, w i ^ 2) / 2 - T * (w a * w b)) * (5 + 3 * T) ≤ 2 + T := by
    intro a b c d e hs' hq
    rw [← hq]
    exact poly_defect _ _ _ _ _ T hs' h0 h1
  fin_cases k
  · exact key 0 1 2 3 4 (by linarith) (by simp [Fin.sum_univ_five])
  · exact key 0 2 1 3 4 (by linarith) (by simp [Fin.sum_univ_five]; ring)
  · exact key 0 3 1 2 4 (by linarith) (by simp [Fin.sum_univ_five]; ring)
  · exact key 0 4 1 2 3 (by linarith) (by simp [Fin.sum_univ_five]; ring)
  · exact key 1 2 0 3 4 (by linarith) (by simp [Fin.sum_univ_five]; ring)
  · exact key 1 3 0 2 4 (by linarith) (by simp [Fin.sum_univ_five]; ring)
  · exact key 1 4 0 2 3 (by linarith) (by simp [Fin.sum_univ_five]; ring)
  · exact key 2 3 0 1 4 (by linarith) (by simp [Fin.sum_univ_five]; ring)
  · exact key 2 4 0 1 3 (by linarith) (by simp [Fin.sum_univ_five]; ring)
  · exact key 3 4 0 1 2 (by linarith) (by simp [Fin.sum_univ_five]; ring)

/-- **S2 (total defect, Lemma S).** Σ_k s_k ≤ D. -/
theorem total_defect (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r r₀ D : ℝ)
    (hr : ∀ a, dist (p a) o ^ 2 = r) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hw : ∀ a, 0 < w a)
    (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o) (hr0 : r₀ ≤ r) (h38 : 3/8 < r₀)
    (hD : 2 - 5 * r₀ ≤ D * (3 * r₀ - 1)) (hD0 : 0 ≤ D) : ∑ k, sv p k ≤ D := by
  have hJ := jung_pairs p w o r hr hw1 ho
  have hC := csum w hw1
  have hrc : r = ∑ k, w (pa k) * w (pb k) - ∑ k, w (pa k) * w (pb k) * sv p k := by
    rw [hJ, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun k _ => by simp only [sv]; ring
  obtain ⟨k₀, -, hk₀⟩ := Finset.exists_min_image Finset.univ (fun k => w (pa k) * w (pb k))
    Finset.univ_nonempty
  have hlow : w (pa k₀) * w (pb k₀) * ∑ k, sv p k ≤ ∑ k, w (pa k) * w (pb k) * sv p k := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun k _ =>
      mul_le_mul_of_nonneg_right (hk₀ k (Finset.mem_univ k)) (sv_nonneg p hd k)
  have hc0 : 0 ≤ w (pa k₀) * w (pb k₀) := mul_nonneg (hw _).le (hw _).le
  have hT0 : 0 ≤ ∑ k, sv p k := Finset.sum_nonneg fun k _ => sv_nonneg p hd k
  have hrle : r ≤ (1 - ∑ a, w a ^ 2) / 2 - (∑ k, sv p k) * (w (pa k₀) * w (pb k₀)) := by
    rw [hrc, hC]; linarith
  by_cases hT1 : ∑ k, sv p k ≤ 1
  · have h1 := poly_pair w hw1 k₀ (∑ k, sv p k) hT0 hT1
    have h3 : r * (5 + 3 * ∑ k, sv p k) ≤ 2 + ∑ k, sv p k :=
      le_trans (mul_le_mul_of_nonneg_right hrle (by linarith)) h1
    have h4 : 2 - 5 * r ≤ D * (3 * r - 1) := by nlinarith [mul_nonneg hD0 (sub_nonneg.mpr hr0)]
    have h5 : 0 < 3 * r - 1 := by linarith
    by_contra hcon
    have hcon' := not_le.mp hcon
    nlinarith [mul_pos (sub_pos.mpr hcon') h5]
  · have hT1' := not_le.mp hT1
    have h1 := poly_pair w hw1 k₀ 1 zero_le_one le_rfl
    have h2 : r ≤ (1 - ∑ a, w a ^ 2) / 2 - w (pa k₀) * w (pb k₀) := by nlinarith
    nlinarith

/-! ## 6. Cell 0: conclusion (S11) -/

theorem linIndep_of_pd (p : Fin 5 → E) (κ : ℝ) (hκ : 0 < κ)
    (hpd : ∀ g : Fin 4 → ℝ, κ * ∑ j, g j ^ 2 ≤ qf (Gm p) g g) : LinearIndependent ℝ (ev p) := by
  rw [Fintype.linearIndependent_iff]
  intro g hg i
  have h0 : qf (Gm p) g g = 0 := by rw [← norm_comb_sq, hg]; simp
  have h1 := hpd g
  have hnn : 0 ≤ ∑ j, g j ^ 2 := Finset.sum_nonneg fun j _ => sq_nonneg (g j)
  have h2 : ∑ j, g j ^ 2 = 0 := by nlinarith
  have h3 := (Finset.sum_eq_zero_iff_of_nonneg (fun j _ => sq_nonneg (g j))).mp h2 i (Finset.mem_univ i)
  exact (pow_eq_zero_iff two_ne_zero).mp h3

theorem coords (p : Fin 5 → E) (hli : LinearIndependent ℝ (ev p)) (z : E) :
    ∃ d : Fin 4 → ℝ, ∑ j, d j • ev p j = z := by
  have hspan := hli.span_eq_top_of_card_eq_finrank (by simp)
  have hz : z ∈ Submodule.span ℝ (Set.range (ev p)) := by rw [hspan]; exact Submodule.mem_top
  exact (Submodule.mem_span_range_iff_exists_fun ℝ).mp hz

/-- Variance bound (replaces the concavity step S8): (Σ β m)² ≤ Σ β m² for β in the simplex. -/
theorem sq_sum_le (β m : Fin 11 → ℝ) (hβ0 : ∀ v, 0 ≤ β v) (hβ1 : ∑ v, β v = 1) :
    (∑ v, β v * m v) ^ 2 ≤ ∑ v, β v * m v ^ 2 := by
  obtain ⟨M, hM⟩ : ∃ M, M = ∑ v, β v * m v := ⟨_, rfl⟩
  rw [← hM]
  have h : 0 ≤ ∑ v, β v * (m v - M) ^ 2 := Finset.sum_nonneg fun v _ => mul_nonneg (hβ0 v) (sq_nonneg _)
  have e : ∑ v, β v * (m v - M) ^ 2 = ∑ v, β v * m v ^ 2 - 2 * M * ∑ v, β v * m v + M ^ 2 * ∑ v, β v := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun v _ => by ring
  rw [e, hβ1, ← hM] at h
  nlinarith

/-- **Main lemma, cell 0.** Two points of the contact cell of p 0 are at distance < 1. -/
theorem cell0_dist_lt (r₀ D : ℝ) (h38 : 3/8 < r₀) (hD0 : 0 < D) (hD1 : D < 1)
    (hD : 2 - 5 * r₀ ≤ D * (3 * r₀ - 1)) (hdir : ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGoodB (vertR D) d)
    (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ)
    (hr : ∀ a, dist (p a) o ^ 2 = r) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hw : ∀ a, 0 < w a)
    (hw1 : ∑ a, w a = 1) (ho : ∑ a, w a • p a = o) (hr0 : r₀ ≤ r)
    (x y : E) (hx : x ∈ contactCell p 0) (hy : y ∈ contactCell p 0) : dist x y < 1 := by
  have hT := total_defect p w o r r₀ D hr hd hw hw1 ho hr0 h38 hD hD0.le
  have hβ1 : ∑ v, bary p D v = 1 := bary_sum p D
  have hβ0 : ∀ v, 0 ≤ bary p D v := bary_nonneg p D hd hD0 hT
  have hG : Gm p = fun j l => ∑ v, bary p D v * vertR D v j l := by
    funext j l; exact Gm_decomp p D hD0.ne' j l
  have hpd : ∀ g : Fin 4 → ℝ, (1 - D) / 2 * ∑ j, g j ^ 2 ≤ qf (Gm p) g g := by
    intro g
    rw [hG, qf_sum]
    calc (1 - D) / 2 * ∑ j, g j ^ 2 = ∑ v, bary p D v * ((1 - D) / 2 * ∑ j, g j ^ 2) := by
          rw [← Finset.sum_mul, hβ1, one_mul]
      _ ≤ ∑ v, bary p D v * qf (vertR D v) g g :=
          Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (vert_pd D hD0.le hD1.le v g) (hβ0 v)
  obtain ⟨d, hdxy⟩ := coords p (linIndep_of_pd p ((1 - D) / 2) (by linarith) hpd) (y - x)
  by_cases hxy : x = y
  · rw [hxy, dist_self]; norm_num
  have hd0 : d ≠ 0 := by
    rintro rfl
    apply hxy
    simp only [Pi.zero_apply, zero_smul, Finset.sum_const_zero] at hdxy
    exact (sub_eq_zero.mp hdxy.symm).symm
  obtain ⟨ν₁, θ₁, ν₂, θ₂, hv1, hv2, c, hc⟩ := hdir d hd0
  have hDx := lemmaD p x hx d ν₁ θ₁ hv1
  have hDy := lemmaD p y hy (fun j => -d j) ν₂ θ₂ hv2
  have hid := dist_identity p x y d hdxy
  have hG1 : Gb (Gm p) d ν₁ θ₁ = ∑ v, bary p D v * Gb (vertR D v) d ν₁ θ₁ := by
    rw [hG]; exact Gb_sum _ hβ1 (vertR D) d ν₁ θ₁
  have hG2 : Gb (Gm p) (fun j => -d j) ν₂ θ₂
      = ∑ v, bary p D v * Gb (vertR D v) (fun j => -d j) ν₂ θ₂ := by
    rw [hG]; exact Gb_sum _ hβ1 (vertR D) _ ν₂ θ₂
  have hlt : ∑ v, bary p D v * (Gb (vertR D v) d ν₁ θ₁ + Gb (vertR D v) (fun j => -d j) ν₂ θ₂)
      < ∑ v, bary p D v * qf (vertR D v) (c v) d := by
    obtain ⟨v₀, hv₀⟩ := Finite.exists_min (fun v => qf (vertR D v) (c v) d
      - (Gb (vertR D v) d ν₁ θ₁ + Gb (vertR D v) (fun j => -d j) ν₂ θ₂))
    have hε := sub_pos.mpr (hc v₀).2
    have h1 : ∑ v, bary p D v * (qf (vertR D v₀) (c v₀) d
        - (Gb (vertR D v₀) d ν₁ θ₁ + Gb (vertR D v₀) (fun j => -d j) ν₂ θ₂))
        ≤ ∑ v, bary p D v * (qf (vertR D v) (c v) d
        - (Gb (vertR D v) d ν₁ θ₁ + Gb (vertR D v) (fun j => -d j) ν₂ θ₂)) :=
      Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hv₀ v) (hβ0 v)
    rw [← Finset.sum_mul, hβ1, one_mul] at h1
    have e : ∑ v, bary p D v * (qf (vertR D v) (c v) d
        - (Gb (vertR D v) d ν₁ θ₁ + Gb (vertR D v) (fun j => -d j) ν₂ θ₂))
        = ∑ v, bary p D v * qf (vertR D v) (c v) d
          - ∑ v, bary p D v * (Gb (vertR D v) d ν₁ θ₁ + Gb (vertR D v) (fun j => -d j) ν₂ θ₂) := by
      rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
    linarith
  have hsplit : ∑ v, bary p D v * (Gb (vertR D v) d ν₁ θ₁ + Gb (vertR D v) (fun j => -d j) ν₂ θ₂)
      = ∑ v, bary p D v * Gb (vertR D v) d ν₁ θ₁
        + ∑ v, bary p D v * Gb (vertR D v) (fun j => -d j) ν₂ θ₂ := by
    rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
  have h1 : dist x y ^ 2 < ∑ v, bary p D v * qf (vertR D v) (c v) d := by
    rw [hid]; linarith
  have hcs : ∀ v, qf (vertR D v) (c v) d ^ 2 ≤ qf (vertR D v) d d := fun v =>
    cs_lite (vertR D v) (vert_symm D v) (vert_psd D hD0.le hD1.le v) (c v) d (hc v).1
  have hn : ∑ v, bary p D v * qf (vertR D v) d d = dist x y ^ 2 := by
    rw [← qf_sum (bary p D) (vertR D) d d, ← hG, ← norm_comb_sq, hdxy, dist_comm, dist_eq_norm]
  have h2 : (∑ v, bary p D v * qf (vertR D v) (c v) d) ^ 2 ≤ dist x y ^ 2 := by
    calc (∑ v, bary p D v * qf (vertR D v) (c v) d) ^ 2
        ≤ ∑ v, bary p D v * qf (vertR D v) (c v) d ^ 2 := sq_sum_le _ _ hβ0 hβ1
      _ ≤ ∑ v, bary p D v * qf (vertR D v) d d :=
          Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hcs v) (hβ0 v)
      _ = dist x y ^ 2 := hn
  have hδ := dist_nonneg (x := x) (y := y)
  have hM : 0 < ∑ v, bary p D v * qf (vertR D v) (c v) d := by nlinarith [sq_nonneg (dist x y)]
  have hMd : ∑ v, bary p D v * qf (vertR D v) (c v) d ≤ dist x y :=
    (pow_le_pow_iff_left₀ hM.le hδ two_ne_zero).mp h2
  nlinarith

/-! ## 7. From cell 0 to all cells; compactness -/

theorem cell_isCompact (p : Fin 5 → E) (i : Fin 5) : IsCompact (contactCell p i) := by
  apply Metric.isCompact_of_isClosed_isBounded
  · have : contactCell p i = ⋂ j, ({x | dist x (p i) ≤ dist x (p j)} ∩ {x | dist x (p j) ≤ 1}) := by
      ext x
      simp only [contactCell, Set.mem_ofPred_eq, Set.mem_iInter, Set.mem_inter_iff]
    rw [this]
    exact isClosed_iInter fun j =>
      (isClosed_le (by fun_prop) (by fun_prop)).inter (isClosed_le (by fun_prop) (by fun_prop))
  · exact Metric.isBounded_closedBall.subset fun x hx => Metric.mem_closedBall.mpr (hx i).2

theorem diam_lt_one_of (S : Set E) (hS : IsCompact S) (h : ∀ x ∈ S, ∀ y ∈ S, dist x y < 1) :
    Metric.diam S < 1 := by
  rcases S.eq_empty_or_nonempty with hS0 | hne
  · rw [hS0, Metric.diam_empty]; norm_num
  obtain ⟨z, hz, hmax⟩ := (hS.prod hS).exists_isMaxOn (hne.prod hne) continuous_dist.continuousOn
  have hle : ∀ x ∈ S, ∀ y ∈ S, dist x y ≤ dist z.1 z.2 := fun x hx y hy =>
    isMaxOn_iff.mp hmax (x, y) (Set.mk_mem_prod hx hy)
  exact lt_of_le_of_lt (Metric.diam_le_of_forall_dist_le dist_nonneg hle) (h z.1 hz.1 z.2 hz.2)

theorem P7Cell_of_cell0 (r₀ : ℝ) (h0 : ∀ (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ),
    (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
    ∑ a, w a • p a = o → r₀ ≤ r → Metric.diam (contactCell p 0) < 1) : P7Cell r₀ := by
  intro p w o r hr hd hw hw1 ho hr0 i
  have hcell : contactCell (fun a => p (Equiv.swap 0 i a)) 0 = contactCell p i := by
    ext x
    simp only [contactCell, Set.mem_ofPred_eq, Equiv.swap_apply_left]
    constructor
    · intro h j
      have := h (Equiv.swap 0 i j)
      rwa [Equiv.swap_apply_self] at this
    · intro h j
      exact h _
  rw [← hcell]
  exact h0 (fun a => p (Equiv.swap 0 i a)) (fun a => w (Equiv.swap 0 i a)) o r (fun a => hr _)
    (fun a b => hd _ _) (fun a => hw _) ((Equiv.sum_comp (Equiv.swap 0 i) w).trans hw1)
    ((Equiv.sum_comp (Equiv.swap 0 i) (fun a => w a • p a)).trans ho) hr0

/-! ## 8. Directions: from the cube boundary to all d ≠ 0 (S10) -/

theorem validFor_smul (d ν θ : Fin 4 → ℝ) (t : ℝ) (ht : 0 < t) (h : ValidFor d ν θ) :
    ValidFor (fun j => t * d j) (fun j => t * ν j) (fun j => t * θ j) := by
  obtain ⟨a, b, hc⟩ := h
  refine ⟨fun j => mul_nonneg ht.le (a j), fun j => mul_nonneg ht.le (b j), ?_⟩
  rcases hc with hΘ | hω
  · left; rw [← Finset.mul_sum]; exact mul_pos ht hΘ
  · right; intro j; linear_combination t * hω j

theorem valid_smul (ν θ : Fin 4 → ℝ) (t : ℝ) (ht : 0 < t) (h : Valid ν θ) :
    Valid (fun j => t * ν j) (fun j => t * θ j) :=
  ⟨fun j => mul_nonneg ht.le (h.1 j), fun j => mul_nonneg ht.le (h.2.1 j),
    by rw [← Finset.mul_sum]; exact mul_pos ht h.2.2⟩

/-- The per-vertex inequality scales with t > 0 (multipliers scaled by t, the same c_v). -/
theorem ineq_smul (M : Fin 4 → Fin 4 → ℝ) (d ν₁ θ₁ ν₂ θ₂ c : Fin 4 → ℝ) (t : ℝ) (ht : 0 < t)
    (h1 : 0 < ∑ j, θ₁ j ∨ ∀ j, d j + ν₁ j - 2 * θ₁ j = 0)
    (h2 : 0 < ∑ j, θ₂ j ∨ ∀ j, -d j + ν₂ j - 2 * θ₂ j = 0)
    (h : Gb M d ν₁ θ₁ + Gb M (fun j => -d j) ν₂ θ₂ < qf M c d) :
    Gb M (fun j => t * d j) (fun j => t * ν₁ j) (fun j => t * θ₁ j)
      + Gb M (fun j => -(t * d j)) (fun j => t * ν₂ j) (fun j => t * θ₂ j) < qf M c (fun j => t * d j) := by
  have g1 := Gb_smul M d ν₁ θ₁ t ht h1
  have g2 := Gb_smul M (fun j => -d j) ν₂ θ₂ t ht h2
  have q1 := qf_smul_right M c d t
  beta_reduce at g2
  have e3 : (fun j => -(t * d j)) = (fun j => t * -d j) := by funext j; ring
  rw [e3, g1, g2, q1, ← mul_add]
  exact mul_lt_mul_of_pos_left h ht

theorem dirGoodB_smul (Ev : Fin 11 → Fin 4 → Fin 4 → ℝ) (d : Fin 4 → ℝ) (t : ℝ) (ht : 0 < t)
    (h : DirGoodB Ev d) : DirGoodB Ev (fun j => t * d j) := by
  obtain ⟨ν₁, θ₁, ν₂, θ₂, hv1, hv2, c, hc⟩ := h
  have hv2' := validFor_smul _ ν₂ θ₂ t ht hv2
  have e3 : (fun j => t * -d j) = (fun j => -(t * d j)) := by funext j; ring
  beta_reduce at hv2'
  rw [e3] at hv2'
  exact ⟨fun j => t * ν₁ j, fun j => t * θ₁ j, fun j => t * ν₂ j, fun j => t * θ₂ j,
    validFor_smul d ν₁ θ₁ t ht hv1, hv2', c, fun v => ⟨(hc v).1,
      ineq_smul (Ev v) d ν₁ θ₁ ν₂ θ₂ (c v) t ht hv1.2.2 hv2.2.2 (hc v).2⟩⟩

theorem dirGood_smul (Ev : Fin 11 → Fin 4 → Fin 4 → ℝ) (d : Fin 4 → ℝ) (t : ℝ) (ht : 0 < t)
    (h : DirGood Ev d) : DirGood Ev (fun j => t * d j) := by
  obtain ⟨ν₁, θ₁, ν₂, θ₂, hv1, hv2, c, hc⟩ := h
  exact ⟨fun j => t * ν₁ j, fun j => t * θ₁ j, fun j => t * ν₂ j, fun j => t * θ₂ j,
    valid_smul ν₁ θ₁ t ht hv1, valid_smul ν₂ θ₂ t ht hv2, c, fun v => ⟨(hc v).1,
      ineq_smul (Ev v) d ν₁ θ₁ ν₂ θ₂ (c v) t ht (Or.inl hv1.2.2) (Or.inl hv2.2.2) (hc v).2⟩⟩

/-- Any property of directions that is invariant under positive scaling and holds on T(∂[-1,1]⁴) holds
for every d ≠ 0 (T surjective). -/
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

end L5

open L5

/-! ## 9. Deliverables (INTERFACE v1 §2) and rule-B variants -/

/-- **Reduction theorem (rule-B form).** -/
theorem P7Cell_of_dirGoodB (r₀ D : ℝ) (h38 : 3/8 < r₀) (hD0 : 0 < D) (hD1 : D < 1)
    (hD : 2 - 5 * r₀ ≤ D * (3 * r₀ - 1)) (hdir : ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGoodB (vertR D) d) :
    P7Cell r₀ :=
  P7Cell_of_cell0 r₀ fun p w o r hr hd hw hw1 ho hr0 =>
    diam_lt_one_of _ (cell_isCompact p 0) fun x hx y hy =>
      cell0_dist_lt r₀ D h38 hD0 hD1 hD hdir p w o r hr hd hw hw1 ho hr0 x y hx hy

/-- **Reduction theorem** (INTERFACE v1 deliverable). -/
theorem P7Cell_of_dirGood (r₀ D : ℝ) (h38 : 3/8 < r₀) (hD0 : 0 < D) (hD1 : D < 1)
    (hD : 2 - 5 * r₀ ≤ D * (3 * r₀ - 1))
    (hdir : ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGood (vertR D) d) : P7Cell r₀ :=
  P7Cell_of_dirGoodB r₀ D h38 hD0 hD1 hD fun d hd => (hdir d hd).dirGoodB

/-- **Direction cover** (INTERFACE v1 deliverable). -/
theorem dirGood_of_cover (D : ℝ) (T : Matrix (Fin 4) (Fin 4) ℝ) (hT : Function.Surjective T.mulVec)
    (hcov : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) → DirGood (vertR D) (T.mulVec u)) :
    ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGood (vertR D) d :=
  cover_of_scale (DirGood (vertR D)) (fun d t ht h => dirGood_smul (vertR D) d t ht h) T hT hcov

/-- Direction cover, rule-B form. -/
theorem dirGoodB_of_cover (D : ℝ) (T : Matrix (Fin 4) (Fin 4) ℝ) (hT : Function.Surjective T.mulVec)
    (hcov : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) → DirGoodB (vertR D) (T.mulVec u)) :
    ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGoodB (vertR D) d :=
  cover_of_scale (DirGoodB (vertR D)) (fun d t ht h => dirGoodB_smul (vertR D) d t ht h) T hT hcov

/-- Assembly test: T = I - J/7 (lean4's P7Chk.Tmat) is surjective (T⁻¹ = I + J/3). -/
theorem Tmat_example_surj :
    Function.Surjective (Matrix.of fun i j : Fin 4 => (if i = j then (1 : ℝ) else 0) - 1/7).mulVec := by
  refine surj_of_rightInv _ (Matrix.of fun i j : Fin 4 => (if i = j then (1 : ℝ) else 0) + 1/3) ?_
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four] <;> norm_num

/-- **Assembly test** (INTERFACE §2 with lean4's deliverables as hypotheses): P7Cell (1957/5000). -/
theorem P7Cell_1957_of_cover (Tmat : Matrix (Fin 4) (Fin 4) ℝ) (Tmat_surj : Function.Surjective Tmat.mulVec)
    (cover_1957 : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
      DirGood (vertR (215/871)) (Tmat.mulVec u)) : P7Cell (1957/5000) :=
  P7Cell_of_dirGood (1957/5000) (215/871) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (dirGood_of_cover _ Tmat Tmat_surj cover_1957)

-- END lean5 BODY

end P7Red

/-! ## Checker: generic structures (evaluated over ℚ, reasoned about over ℝ) -/

namespace P7Chk

structure V3 (α : Type) where
  x0 : α
  x1 : α
  x2 : α

structure V4 (α : Type) where
  x0 : α
  x1 : α
  x2 : α
  x3 : α

structure M4 (α : Type) where
  r0 : V4 α
  r1 : V4 α
  r2 : V4 α
  r3 : V4 α

/-- Multipliers of one leaf: (ν⁺, θ⁺) for direction d, (ν⁻, θ⁻) for -d. -/
structure Mult (α : Type) where
  nu1 : V4 α
  th1 : V4 α
  nu2 : V4 α
  th2 : V4 α

/-- Facet data: fixed coordinate k, its sign s, the three free columns of T. -/
structure Facet (α : Type) where
  k : Fin 4
  s : Bool
  c0 : V4 α
  c1 : V4 α
  c2 : V4 α

section Ops
variable {α : Type} [Field α] [LinearOrder α]

def V3.get (v : V3 α) : Fin 3 → α
  | 0 => v.x0
  | 1 => v.x1
  | 2 => v.x2
def V4.get (v : V4 α) : Fin 4 → α
  | 0 => v.x0
  | 1 => v.x1
  | 2 => v.x2
  | 3 => v.x3
def M4.row (M : M4 α) : Fin 4 → V4 α
  | 0 => M.r0
  | 1 => M.r1
  | 2 => M.r2
  | 3 => M.r3
def M4.get (M : M4 α) (j l : Fin 4) : α := (M.row j).get l
def V4.ofFn (f : Fin 4 → α) : V4 α := ⟨f 0, f 1, f 2, f 3⟩
def M4.ofFn (f : Fin 4 → Fin 4 → α) : M4 α := ⟨V4.ofFn (f 0), V4.ofFn (f 1), V4.ofFn (f 2), V4.ofFn (f 3)⟩

def V4.dot (x y : V4 α) : α := x.x0 * y.x0 + x.x1 * y.x1 + x.x2 * y.x2 + x.x3 * y.x3
def V4.sum (x : V4 α) : α := x.x0 + x.x1 + x.x2 + x.x3
def V4.add (x y : V4 α) : V4 α := ⟨x.x0 + y.x0, x.x1 + y.x1, x.x2 + y.x2, x.x3 + y.x3⟩
def V4.sub (x y : V4 α) : V4 α := ⟨x.x0 - y.x0, x.x1 - y.x1, x.x2 - y.x2, x.x3 - y.x3⟩
def V4.smul (a : α) (x : V4 α) : V4 α := ⟨a * x.x0, a * x.x1, a * x.x2, a * x.x3⟩
def V4.hmul (x y : V4 α) : V4 α := ⟨x.x0 * y.x0, x.x1 * y.x1, x.x2 * y.x2, x.x3 * y.x3⟩
def V4.abs (x : V4 α) : V4 α := ⟨|x.x0|, |x.x1|, |x.x2|, |x.x3|⟩
def V4.neg (x : V4 α) : V4 α := ⟨-x.x0, -x.x1, -x.x2, -x.x3⟩
def M4.mulV (M : M4 α) (x : V4 α) : V4 α := ⟨M.r0.dot x, M.r1.dot x, M.r2.dot x, M.r3.dot x⟩
def M4.diag (M : M4 α) : V4 α := ⟨M.r0.x0, M.r1.x1, M.r2.x2, M.r3.x3⟩
/-- Mask: 0 where ν_j ≥ rad_j (the multiplier follows d), else 1. -/
def maskV (rad ν : V4 α) : V4 α :=
  ⟨if rad.x0 ≤ ν.x0 then 0 else 1, if rad.x1 ≤ ν.x1 then 0 else 1,
   if rad.x2 ≤ ν.x2 then 0 else 1, if rad.x3 ≤ ν.x3 then 0 else 1⟩

/-- Q·x for Q = P1 E P1/(4Θ1) + P2 E P2/(4Θ2). -/
def Qmul (E : M4 α) (P1 P2 : V4 α) (Θ1 Θ2 : α) (x : V4 α) : V4 α :=
  ((P1.hmul (E.mulV (P1.hmul x))).smul (1 / (4 * Θ1))).add ((P2.hmul (E.mulV (P2.hmul x))).smul (1 / (4 * Θ2)))

def lcW1 (d0 : V4 α) (m : Mult α) : V4 α := (d0.add m.nu1).sub (m.th1.smul 2)
def lcW2 (d0 : V4 α) (m : Mult α) : V4 α := (d0.neg.add m.nu2).sub (m.th2.smul 2)
/-- Patch radius of z_j = Σ_i δ_i c_i(j), |δ_i| ≤ σ_i. -/
def lcRad (F : Facet α) (σ : V3 α) : V4 α := ((F.c0.abs.smul σ.x0).add (F.c1.abs.smul σ.x1)).add (F.c2.abs.smul σ.x2)
/-- Value of the bound at the patch centre. -/
def lcA (E : M4 α) (d0 : V4 α) (m : Mult α) (n : α) : α :=
  (lcW1 d0 m).dot (E.mulV (lcW1 d0 m)) / (4 * m.th1.sum) + (lcW1 d0 m).dot E.diag / 2 + m.th1.sum +
  ((lcW2 d0 m).dot (E.mulV (lcW2 d0 m)) / (4 * m.th2.sum) + (lcW2 d0 m).dot E.diag / 2 + m.th2.sum) -
  d0.dot (E.mulV d0) / n
/-- Gradient in z. -/
def lcG (E : M4 α) (F : Facet α) (σ : V3 α) (d0 : V4 α) (m : Mult α) (n : α) : V4 α :=
  (((maskV (lcRad F σ) m.nu1).hmul (((E.mulV (lcW1 d0 m)).smul (1 / (2 * m.th1.sum))).add (E.diag.smul (1 / 2)))).sub
    ((maskV (lcRad F σ) m.nu2).hmul (((E.mulV (lcW2 d0 m)).smul (1 / (2 * m.th2.sum))).add (E.diag.smul (1 / 2))))).sub
    ((E.mulV d0).smul (1 / n))
/-- Hessian in z applied to x. -/
def lcQ (E : M4 α) (F : Facet α) (σ : V3 α) (m : Mult α) (x : V4 α) : V4 α :=
  Qmul E (maskV (lcRad F σ) m.nu1) (maskV (lcRad F σ) m.nu2) m.th1.sum m.th2.sum x

/-- The leaf bound at one vertex Gram matrix E: A + lin + quad (d0 = T·centre, σ = half-widths, n ≥ ‖d0‖_E). -/
def leafCore (E : M4 α) (F : Facet α) (d0 : V4 α) (σ : V3 α) (m : Mult α) (n : α) : α :=
  let g := lcG E F σ d0 m n
  let q0 := lcQ E F σ m F.c0
  let q1 := lcQ E F σ m F.c1
  let q2 := lcQ E F σ m F.c2
  lcA E d0 m n + (σ.x0 * |F.c0.dot g| + σ.x1 * |F.c1.dot g| + σ.x2 * |F.c2.dot g|) +
    (σ.x0 * σ.x0 * |F.c0.dot q0| + σ.x0 * σ.x1 * |F.c0.dot q1| + σ.x0 * σ.x2 * |F.c0.dot q2| +
      (σ.x1 * σ.x0 * |F.c1.dot q0| + σ.x1 * σ.x1 * |F.c1.dot q1| + σ.x1 * σ.x2 * |F.c1.dot q2|) +
      (σ.x2 * σ.x0 * |F.c2.dot q0| + σ.x2 * σ.x1 * |F.c2.dot q1| + σ.x2 * σ.x2 * |F.c2.dot q2|))

def V4.nonneg (x : V4 α) : Prop := 0 ≤ x.x0 ∧ 0 ≤ x.x1 ∧ 0 ≤ x.x2 ∧ 0 ≤ x.x3

instance (x : V4 α) : Decidable x.nonneg := by unfold V4.nonneg; infer_instance

/-- T = I - J/7 as a map. -/
def Tmul (x : V4 α) : V4 α :=
  let s := (-1 / 7) * x.sum
  ⟨x.x0 + s, x.x1 + s, x.x2 + s, x.x3 + s⟩

def sgn (s : Bool) : α := if s then 1 else -1

/-- Full 4-vector from the free coordinates c and v_k = x. -/
def V4.ins (k : Fin 4) (x : α) (c : V3 α) : V4 α :=
  match k with
  | 0 => ⟨x, c.x0, c.x1, c.x2⟩
  | 1 => ⟨c.x0, x, c.x1, c.x2⟩
  | 2 => ⟨c.x0, c.x1, x, c.x2⟩
  | 3 => ⟨c.x0, c.x1, c.x2, x⟩

def cL (ax : Fin 3) (c σ : V3 α) : V3 α :=
  match ax with
  | 0 => ⟨c.x0 - σ.x0 / 2, c.x1, c.x2⟩
  | 1 => ⟨c.x0, c.x1 - σ.x1 / 2, c.x2⟩
  | 2 => ⟨c.x0, c.x1, c.x2 - σ.x2 / 2⟩
def cR (ax : Fin 3) (c σ : V3 α) : V3 α :=
  match ax with
  | 0 => ⟨c.x0 + σ.x0 / 2, c.x1, c.x2⟩
  | 1 => ⟨c.x0, c.x1 + σ.x1 / 2, c.x2⟩
  | 2 => ⟨c.x0, c.x1, c.x2 + σ.x2 / 2⟩
def sH (ax : Fin 3) (σ : V3 α) : V3 α :=
  match ax with
  | 0 => ⟨σ.x0 / 2, σ.x1, σ.x2⟩
  | 1 => ⟨σ.x0, σ.x1 / 2, σ.x2⟩
  | 2 => ⟨σ.x0, σ.x1, σ.x2 / 2⟩

/-- Column j of T = I - J/7. -/
def Tcol (j : Fin 4) : V4 α := V4.ofFn (fun i => if i = j then 6 / 7 else -1 / 7)

def mkFacet (k : Fin 4) (s : Bool) : Facet α := ⟨k, s, Tcol (k.succAbove 0), Tcol (k.succAbove 1), Tcol (k.succAbove 2)⟩

end Ops

/-- Certificate tree (binary splits). -/
inductive CTree where
  | leaf (m : Mult ℚ)
  | node (ax : Fin 3) (l r : CTree)

/-- Vertex Gram matrices over ℚ: same case structure as P7Red.qv / gramOf. -/
def qvQ (D : ℚ) (v : Fin 11) (a b : Fin 5) : ℚ :=
  if h : v = 0 then 1 else
    if (a = P7Red.pa (v.pred h) ∧ b = P7Red.pb (v.pred h)) ∨ (a = P7Red.pb (v.pred h) ∧ b = P7Red.pa (v.pred h))
    then 1 - D else 1
def gramQ (q : Fin 5 → Fin 5 → ℚ) (j k : Fin 4) : ℚ :=
  if j = k then q 0 j.succ else (q 0 j.succ + q 0 k.succ - q j.succ k.succ) / 2
def vertQ (D : ℚ) (v : Fin 11) : Fin 4 → Fin 4 → ℚ := gramQ (qvQ D v)

def p30 : ℚ := 2 ^ 30
def p60 : ℚ := 4 ^ 30
/-- Rational upper bound of √N for N ≥ 0. -/
def sqrtUp (N : ℚ) : ℚ := ((Nat.sqrt (⌈N * p60⌉).toNat + 1 : ℕ) : ℚ) / p30

def leafVal (E : M4 ℚ) (F : Facet ℚ) (d0 : V4 ℚ) (σ : V3 ℚ) (m : Mult ℚ) : ℚ :=
  leafCore E F d0 σ m (sqrtUp (d0.dot (E.mulV d0)))

def leafOK (Vs : Array (M4 ℚ)) (η : ℚ) (F : Facet ℚ) (c σ : V3 ℚ) (m : Mult ℚ) : Bool :=
  let d0 := Tmul (V4.ins F.k (sgn F.s) c)
  decide m.nu1.nonneg && decide m.th1.nonneg && decide m.nu2.nonneg && decide m.th2.nonneg &&
  decide (0 < m.th1.sum) && decide (0 < m.th2.sum) && Vs.all (fun E => decide (leafVal E F d0 σ m ≤ -η))

def treeOK (Vs : Array (M4 ℚ)) (η : ℚ) (F : Facet ℚ) : V3 ℚ → V3 ℚ → CTree → Bool
  | c, σ, .leaf m => leafOK Vs η F c σ m
  | c, σ, .node ax l r => treeOK Vs η F (cL ax c σ) (sH ax σ) l && treeOK Vs η F (cR ax c σ) (sH ax σ) r

def facetK (f : Fin 8) : Fin 4 := ⟨f.val / 2, by omega⟩
def facetS (f : Fin 8) : Bool := f.val % 2 == 0

def vertArr (D : ℚ) : Array (M4 ℚ) := Array.ofFn (fun v : Fin 11 => M4.ofFn (vertQ D v))

def certOK (D η : ℚ) (ts : Fin 8 → CTree) : Bool :=
  let Vs := vertArr D
  (List.finRange 8).all fun f => treeOK Vs η (mkFacet (facetK f) (facetS f)) ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ (ts f)

/-! ## Parser: "N ax" | "L" + 16 integers (numerators over 2^24); facets 0..7 in preorder -/

def toQ (t : String) : ℚ := ((t.toInt?.getD 0 : ℤ) : ℚ) / 2 ^ 24

def parseTree : ℕ → List String → Option (CTree × List String)
  | 0, _ => none
  | fuel + 1, "N" :: ax :: rest => do
      let a ← ax.toNat?
      let (l, r1) ← parseTree fuel rest
      let (r, r2) ← parseTree fuel r1
      if h : a < 3 then pure (.node ⟨a, h⟩ l r, r2) else none
  | _ + 1, "L" :: rest =>
      match rest with
      | a0 :: a1 :: a2 :: a3 :: b0 :: b1 :: b2 :: b3 :: c0 :: c1 :: c2 :: c3 :: e0 :: e1 :: e2 :: e3 :: rest' =>
        some (.leaf ⟨⟨toQ a0, toQ a1, toQ a2, toQ a3⟩, ⟨toQ b0, toQ b1, toQ b2, toQ b3⟩,
          ⟨toQ c0, toQ c1, toQ c2, toQ c3⟩, ⟨toQ e0, toQ e1, toQ e2, toQ e3⟩⟩, rest')
      | _ => none
  | _ + 1, _ => none

def parseFacets : ℕ → List String → Option (List CTree)
  | 0, _ => some []
  | n + 1, ts => do
      let (t, rest) ← parseTree ts.length ts
      let more ← parseFacets n rest
      pure (t :: more)

def leafDummy : CTree := .leaf ⟨⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩

def certTreesL (data : String) : List CTree :=
  (parseFacets 8 ((data.splitOn " ").filter (· ≠ ""))).getD []

def certTrees (data : String) (f : Fin 8) : CTree := (certTreesL data).getD f.val leafDummy

end P7Chk

/-! ## Soundness: checker success ⇒ DirGood on the cube surface -/

namespace P7Chk
open P7Red

/-! ### Casts ℚ → ℝ -/

noncomputable def V3.cast (v : V3 ℚ) : V3 ℝ := ⟨v.x0, v.x1, v.x2⟩
noncomputable def V4.cast (v : V4 ℚ) : V4 ℝ := ⟨v.x0, v.x1, v.x2, v.x3⟩
noncomputable def M4.cast (M : M4 ℚ) : M4 ℝ := ⟨M.r0.cast, M.r1.cast, M.r2.cast, M.r3.cast⟩
noncomputable def Mult.cast (m : Mult ℚ) : Mult ℝ := ⟨m.nu1.cast, m.th1.cast, m.nu2.cast, m.th2.cast⟩
noncomputable def Facet.cast (F : Facet ℚ) : Facet ℝ := ⟨F.k, F.s, F.c0.cast, F.c1.cast, F.c2.cast⟩

@[simp] theorem Mult.cast_nu1 (m : Mult ℚ) : m.cast.nu1 = m.nu1.cast := rfl
@[simp] theorem Mult.cast_th1 (m : Mult ℚ) : m.cast.th1 = m.th1.cast := rfl
@[simp] theorem Mult.cast_nu2 (m : Mult ℚ) : m.cast.nu2 = m.nu2.cast := rfl
@[simp] theorem Mult.cast_th2 (m : Mult ℚ) : m.cast.th2 = m.th2.cast := rfl
@[simp] theorem Facet.cast_c0 (F : Facet ℚ) : F.cast.c0 = F.c0.cast := rfl
@[simp] theorem Facet.cast_c1 (F : Facet ℚ) : F.cast.c1 = F.c1.cast := rfl
@[simp] theorem Facet.cast_c2 (F : Facet ℚ) : F.cast.c2 = F.c2.cast := rfl
@[simp] theorem Facet.cast_k (F : Facet ℚ) : F.cast.k = F.k := rfl
@[simp] theorem Facet.cast_s (F : Facet ℚ) : F.cast.s = F.s := rfl
@[simp] theorem V3.cast_x0 (v : V3 ℚ) : v.cast.x0 = (v.x0 : ℝ) := rfl
@[simp] theorem V3.cast_x1 (v : V3 ℚ) : v.cast.x1 = (v.x1 : ℝ) := rfl
@[simp] theorem V3.cast_x2 (v : V3 ℚ) : v.cast.x2 = (v.x2 : ℝ) := rfl

theorem cast_mask1 (a b : ℚ) : (((if a ≤ b then 0 else 1 : ℚ)) : ℝ) = if (a : ℝ) ≤ (b : ℝ) then 0 else 1 := by
  by_cases h : a ≤ b
  · have h' : (a : ℝ) ≤ (b : ℝ) := by exact_mod_cast h
    simp [h, h']
  · have h' : ¬ (a : ℝ) ≤ (b : ℝ) := by exact_mod_cast h
    simp [h, h']

theorem V4.cast_dot (x y : V4 ℚ) : ((x.dot y : ℚ) : ℝ) = x.cast.dot y.cast := by
  simp [V4.dot, V4.cast]
theorem V4.cast_sum (x : V4 ℚ) : ((x.sum : ℚ) : ℝ) = x.cast.sum := by
  simp [V4.sum, V4.cast]
theorem V4.cast_add (x y : V4 ℚ) : (x.add y).cast = x.cast.add y.cast := by
  simp [V4.add, V4.cast]
theorem V4.cast_sub (x y : V4 ℚ) : (x.sub y).cast = x.cast.sub y.cast := by
  simp [V4.sub, V4.cast]
theorem V4.cast_smul (a : ℚ) (x : V4 ℚ) : (x.smul a).cast = x.cast.smul (a : ℝ) := by
  simp [V4.smul, V4.cast]
theorem V4.cast_hmul (x y : V4 ℚ) : (x.hmul y).cast = x.cast.hmul y.cast := by
  simp [V4.hmul, V4.cast]
theorem V4.cast_abs (x : V4 ℚ) : x.abs.cast = x.cast.abs := by
  simp [V4.abs, V4.cast]
theorem V4.cast_neg (x : V4 ℚ) : x.neg.cast = x.cast.neg := by
  simp [V4.neg, V4.cast]
theorem M4.cast_mulV (M : M4 ℚ) (x : V4 ℚ) : (M.mulV x).cast = M.cast.mulV x.cast := by
  simp [M4.mulV, M4.cast, V4.cast, V4.dot]
theorem M4.cast_diag (M : M4 ℚ) : M.diag.cast = M.cast.diag := by
  simp [M4.diag, M4.cast, V4.cast]
theorem maskV_cast (rad ν : V4 ℚ) : (maskV rad ν).cast = maskV rad.cast ν.cast := by
  simp only [maskV, V4.cast, V4.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> split_ifs <;> simp_all [Rat.cast_le] <;> linarith

theorem Qmul_cast (E : M4 ℚ) (P1 P2 : V4 ℚ) (Θ1 Θ2 : ℚ) (x : V4 ℚ) :
    (Qmul E P1 P2 Θ1 Θ2 x).cast = Qmul E.cast P1.cast P2.cast (Θ1 : ℝ) (Θ2 : ℝ) x.cast := by
  simp only [Qmul, V4.cast_add, V4.cast_smul, V4.cast_hmul, M4.cast_mulV]
  push_cast; rfl
theorem lcW1_cast (d0 : V4 ℚ) (m : Mult ℚ) : (lcW1 d0 m).cast = lcW1 d0.cast m.cast := by
  simp only [lcW1, V4.cast_sub, V4.cast_add, V4.cast_smul]; push_cast; rfl
theorem lcW2_cast (d0 : V4 ℚ) (m : Mult ℚ) : (lcW2 d0 m).cast = lcW2 d0.cast m.cast := by
  simp only [lcW2, V4.cast_sub, V4.cast_add, V4.cast_smul, V4.cast_neg]; push_cast; rfl
theorem lcRad_cast (F : Facet ℚ) (σ : V3 ℚ) : (lcRad F σ).cast = lcRad F.cast σ.cast := by
  simp only [lcRad, V4.cast_add, V4.cast_smul, V4.cast_abs]; rfl
theorem lcA_cast (E : M4 ℚ) (d0 : V4 ℚ) (m : Mult ℚ) (n : ℚ) :
    ((lcA E d0 m n : ℚ) : ℝ) = lcA E.cast d0.cast m.cast (n : ℝ) := by
  simp only [lcA]; push_cast
  simp only [V4.cast_dot, V4.cast_sum, M4.cast_mulV, M4.cast_diag, lcW1_cast, lcW2_cast, Mult.cast_th1,
    Mult.cast_th2]
theorem lcG_cast (E : M4 ℚ) (F : Facet ℚ) (σ : V3 ℚ) (d0 : V4 ℚ) (m : Mult ℚ) (n : ℚ) :
    (lcG E F σ d0 m n).cast = lcG E.cast F.cast σ.cast d0.cast m.cast (n : ℝ) := by
  simp only [lcG, V4.cast_sub, V4.cast_hmul, V4.cast_add, V4.cast_smul, M4.cast_mulV, M4.cast_diag,
    maskV_cast, lcRad_cast, lcW1_cast, lcW2_cast]
  push_cast
  simp only [V4.cast_sum, Mult.cast_nu1, Mult.cast_nu2, Mult.cast_th1, Mult.cast_th2]
theorem lcQ_cast (E : M4 ℚ) (F : Facet ℚ) (σ : V3 ℚ) (m : Mult ℚ) (x : V4 ℚ) :
    (lcQ E F σ m x).cast = lcQ E.cast F.cast σ.cast m.cast x.cast := by
  simp only [lcQ, Qmul_cast, maskV_cast, lcRad_cast, V4.cast_sum, Mult.cast_nu1, Mult.cast_nu2, Mult.cast_th1,
    Mult.cast_th2]
theorem leafCore_cast (E : M4 ℚ) (F : Facet ℚ) (d0 : V4 ℚ) (σ : V3 ℚ) (m : Mult ℚ) (n : ℚ) :
    ((leafCore E F d0 σ m n : ℚ) : ℝ) = leafCore E.cast F.cast d0.cast σ.cast m.cast (n : ℝ) := by
  simp only [leafCore]; push_cast
  simp only [V4.cast_dot, lcA_cast, lcG_cast, lcQ_cast, Facet.cast_c0, Facet.cast_c1, Facet.cast_c2, V3.cast_x0,
    V3.cast_x1, V3.cast_x2]

/-! ### sqrtUp -/

theorem sqrtUp_pos (N : ℚ) : 0 < sqrtUp N := by
  unfold sqrtUp p30; positivity

theorem le_sqrtUp_sq (N : ℚ) : N ≤ sqrtUp N ^ 2 := by
  unfold sqrtUp p30 p60
  have h1 : N * 4 ^ 30 ≤ ((⌈N * 4 ^ 30⌉.toNat : ℕ) : ℚ) := by
    calc N * 4 ^ 30 ≤ (⌈N * 4 ^ 30⌉ : ℚ) := Int.le_ceil _
      _ ≤ (((⌈N * 4 ^ 30⌉.toNat : ℕ) : ℤ) : ℚ) := by exact_mod_cast Int.self_le_toNat _
      _ = ((⌈N * 4 ^ 30⌉.toNat : ℕ) : ℚ) := by push_cast; rfl
  set M := ⌈N * 4 ^ 30⌉.toNat
  have h2 : M < (Nat.sqrt M + 1) * (Nat.sqrt M + 1) := Nat.lt_succ_sqrt M
  have h3 : (M : ℚ) ≤ ((Nat.sqrt M + 1 : ℕ) : ℚ) * ((Nat.sqrt M + 1 : ℕ) : ℚ) := by exact_mod_cast h2.le
  rw [div_pow, le_div_iff₀ (by positivity)]
  nlinarith

/-! ### Vertex matrices -/

theorem qvQ_symm (D : ℚ) (v : Fin 11) (a b : Fin 5) : qvQ D v a b = qvQ D v b a := by
  unfold qvQ
  split_ifs <;> first | rfl | (exfalso; tauto)

theorem vertQ_symm (D : ℚ) (v : Fin 11) (j l : Fin 4) : vertQ D v j l = vertQ D v l j := by
  unfold vertQ gramQ
  by_cases h : j = l
  · subst h; rfl
  · rw [if_neg h, if_neg (Ne.symm h), qvQ_symm D v j.succ l.succ]; ring

theorem vertR_cast (D : ℚ) (v : Fin 11) (j l : Fin 4) :
    vertR (D : ℝ) v j l = ((vertQ D v j l : ℚ) : ℝ) := by
  simp only [vertR, vertQ, gramOf, gramQ, qv, qvQ]
  split_ifs <;> push_cast <;> ring

theorem ofFn_cast_get (f : Fin 4 → Fin 4 → ℚ) (j l : Fin 4) : (M4.ofFn f).cast.get j l = (f j l : ℝ) := by
  fin_cases j <;> fin_cases l <;> rfl

/-! ### The real leaf lemma -/

theorem zrad (δ0 δ1 δ2 s0 s1 s2 a b c : ℝ) (h0 : |δ0| ≤ s0) (h1 : |δ1| ≤ s1) (h2 : |δ2| ≤ s2) :
    |δ0 * a + δ1 * b + δ2 * c| ≤ s0 * |a| + s1 * |b| + s2 * |c| := by
  calc |δ0 * a + δ1 * b + δ2 * c| ≤ |δ0 * a + δ1 * b| + |δ2 * c| := abs_add_le _ _
    _ ≤ |δ0 * a| + |δ1 * b| + |δ2 * c| := by gcongr; exact abs_add_le _ _
    _ = |δ0| * |a| + |δ1| * |b| + |δ2| * |c| := by rw [abs_mul, abs_mul, abs_mul]
    _ ≤ s0 * |a| + s1 * |b| + s2 * |c| := by gcongr

theorem nu_minus_ok (r ν zj : ℝ) (hν : 0 ≤ ν) (hz : |zj| ≤ r) : 0 ≤ ν - (1 - (if r ≤ ν then 0 else 1)) * zj := by
  split_ifs with h
  · have := le_abs_self zj
    linarith
  · simpa using hν

theorem nu_plus_ok (r ν zj : ℝ) (hν : 0 ≤ ν) (hz : |zj| ≤ r) : 0 ≤ ν + (1 - (if r ≤ ν then 0 else 1)) * zj := by
  split_ifs with h
  · have := neg_abs_le zj
    linarith
  · simpa using hν

set_option maxRecDepth 200000 in
set_option maxHeartbeats 0 in
theorem key_identity (E : M4 ℝ) (hE : ∀ j l, E.get j l = E.get l j) (F : Facet ℝ) (σ : V3 ℝ)
    (d0 : V4 ℝ) (m : Mult ℝ) (n : ℝ) (δ : Fin 3 → ℝ) :
    Gb E.get (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j))
        (fun j => m.nu1.get j - (1 - (maskV (lcRad F σ) m.nu1).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th1.get +
      Gb E.get (fun j => -(d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)))
        (fun j => m.nu2.get j + (1 - (maskV (lcRad F σ) m.nu2).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th2.get -
      qf E.get (fun j => d0.get j / n) (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j))
    = lcA E d0 m n + (δ 0 * F.c0.dot (lcG E F σ d0 m n) + δ 1 * F.c1.dot (lcG E F σ d0 m n) +
        δ 2 * F.c2.dot (lcG E F σ d0 m n)) +
      (δ 0 * δ 0 * F.c0.dot (lcQ E F σ m F.c0) + δ 0 * δ 1 * F.c0.dot (lcQ E F σ m F.c1) +
        δ 0 * δ 2 * F.c0.dot (lcQ E F σ m F.c2) +
       (δ 1 * δ 0 * F.c1.dot (lcQ E F σ m F.c0) + δ 1 * δ 1 * F.c1.dot (lcQ E F σ m F.c1) +
        δ 1 * δ 2 * F.c1.dot (lcQ E F σ m F.c2)) +
       (δ 2 * δ 0 * F.c2.dot (lcQ E F σ m F.c0) + δ 2 * δ 1 * F.c2.dot (lcQ E F σ m F.c1) +
        δ 2 * δ 2 * F.c2.dot (lcQ E F σ m F.c2))) := by
  have h10 := hE 1 0
  have h20 := hE 2 0
  have h30 := hE 3 0
  have h21 := hE 2 1
  have h31 := hE 3 1
  have h32 := hE 3 2
  simp only [M4.get, M4.row, V4.get] at h10 h20 h30 h21 h31 h32
  simp only [lcA, lcG, lcQ, Qmul, lcW1, lcW2, Gb, qf, Fin.sum_univ_four, M4.get, M4.row, V4.get, V4.dot,
    V4.sum, V4.add, V4.sub, V4.smul, V4.hmul, V4.neg, M4.mulV, M4.diag]
  rw [h10, h20, h30, h21, h31, h32]
  generalize maskV (lcRad F σ) m.nu1 = P1
  generalize maskV (lcRad F σ) m.nu2 = P2
  generalize m.th1.x0 + m.th1.x1 + m.th1.x2 + m.th1.x3 = S1
  generalize m.th2.x0 + m.th2.x1 + m.th2.x2 + m.th2.x3 = S2
  ring

/-- One vertex: if the leaf bound is negative, the Lemma D bounds with the leaf multipliers beat the
linear minorant of the E-norm on the whole patch. -/
theorem leaf_real (E : M4 ℝ) (hE : ∀ j l, E.get j l = E.get l j) (F : Facet ℝ) (σ : V3 ℝ)
    (d0 : V4 ℝ) (m : Mult ℝ) (n : ℝ) (hval : leafCore E F d0 σ m n < 0)
    (δ : Fin 3 → ℝ) (hδ0 : |δ 0| ≤ σ.x0) (hδ1 : |δ 1| ≤ σ.x1) (hδ2 : |δ 2| ≤ σ.x2) :
    Gb E.get (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j))
        (fun j => m.nu1.get j - (1 - (maskV (lcRad F σ) m.nu1).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th1.get +
      Gb E.get (fun j => -(d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)))
        (fun j => m.nu2.get j + (1 - (maskV (lcRad F σ) m.nu2).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th2.get <
      qf E.get (fun j => d0.get j / n) (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) := by
  have key := key_identity E hE F σ d0 m n δ
  have b : ∀ (d s X : ℝ), |d| ≤ s → d * X ≤ s * |X| := fun d s X h => by
    calc d * X ≤ |d * X| := le_abs_self _
      _ = |d| * |X| := abs_mul _ _
      _ ≤ s * |X| := mul_le_mul_of_nonneg_right h (abs_nonneg _)
  have b2 : ∀ (d d' s s' Y : ℝ), |d| ≤ s → |d'| ≤ s' → d * d' * Y ≤ s * s' * |Y| := fun d d' s s' Y h h' => by
    calc d * d' * Y ≤ |d * d' * Y| := le_abs_self _
      _ = |d| * |d'| * |Y| := by rw [abs_mul, abs_mul]
      _ ≤ s * s' * |Y| := by
          gcongr <;> first | exact (abs_nonneg _).trans h | exact abs_nonneg _
  have hv := hval
  simp only [leafCore] at hv
  have := b _ _ (F.c0.dot (lcG E F σ d0 m n)) hδ0
  have := b _ _ (F.c1.dot (lcG E F σ d0 m n)) hδ1
  have := b _ _ (F.c2.dot (lcG E F σ d0 m n)) hδ2
  have := b2 _ _ _ _ (F.c0.dot (lcQ E F σ m F.c0)) hδ0 hδ0
  have := b2 _ _ _ _ (F.c0.dot (lcQ E F σ m F.c1)) hδ0 hδ1
  have := b2 _ _ _ _ (F.c0.dot (lcQ E F σ m F.c2)) hδ0 hδ2
  have := b2 _ _ _ _ (F.c1.dot (lcQ E F σ m F.c0)) hδ1 hδ0
  have := b2 _ _ _ _ (F.c1.dot (lcQ E F σ m F.c1)) hδ1 hδ1
  have := b2 _ _ _ _ (F.c1.dot (lcQ E F σ m F.c2)) hδ1 hδ2
  have := b2 _ _ _ _ (F.c2.dot (lcQ E F σ m F.c0)) hδ2 hδ0
  have := b2 _ _ _ _ (F.c2.dot (lcQ E F σ m F.c1)) hδ2 hδ1
  have := b2 _ _ _ _ (F.c2.dot (lcQ E F σ m F.c2)) hδ2 hδ2
  linarith

theorem qf_c_le (E : M4 ℝ) (d0 : V4 ℝ) (n : ℝ) (hn : 0 < n) (hN : d0.dot (E.mulV d0) ≤ n ^ 2) :
    qf E.get (fun j => d0.get j / n) (fun j => d0.get j / n) ≤ 1 := by
  have h : qf E.get (fun j => d0.get j / n) (fun j => d0.get j / n) = d0.dot (E.mulV d0) / n ^ 2 := by
    simp only [qf, Fin.sum_univ_four, V4.dot, M4.mulV, M4.get, M4.row, V4.get]
    field_simp
  rw [h, div_le_one (by positivity)]
  exact hN

end P7Chk

/-! ## Soundness, part 2: leaves, trees, facets -/

namespace P7Chk
open P7Red

theorem V4.cast_get (v : V4 ℚ) (j : Fin 4) : v.cast.get j = ((v.get j : ℚ) : ℝ) := by
  fin_cases j <;> rfl

@[simp] theorem V4.cast_x0 (v : V4 ℚ) : v.cast.x0 = (v.x0 : ℝ) := rfl
@[simp] theorem V4.cast_x1 (v : V4 ℚ) : v.cast.x1 = (v.x1 : ℝ) := rfl
@[simp] theorem V4.cast_x2 (v : V4 ℚ) : v.cast.x2 = (v.x2 : ℝ) := rfl
@[simp] theorem V4.cast_x3 (v : V4 ℚ) : v.cast.x3 = (v.x3 : ℝ) := rfl

theorem vert_get_cast (D : ℚ) (v : Fin 11) : (M4.ofFn (vertQ D v)).cast.get = vertR (D : ℝ) v := by
  funext j l; rw [ofFn_cast_get, vertR_cast]

theorem vert_symm (D : ℚ) (v : Fin 11) (j l : Fin 4) :
    (M4.ofFn (vertQ D v)).cast.get j l = (M4.ofFn (vertQ D v)).cast.get l j := by
  rw [ofFn_cast_get, ofFn_cast_get, vertQ_symm]

theorem V4.nonneg_cast {v : V4 ℚ} (h : v.nonneg) (j : Fin 4) : 0 ≤ v.cast.get j := by
  obtain ⟨h0, h1, h2, h3⟩ := h
  fin_cases j
  · show (0 : ℝ) ≤ (v.x0 : ℝ); exact_mod_cast h0
  · show (0 : ℝ) ≤ (v.x1 : ℝ); exact_mod_cast h1
  · show (0 : ℝ) ≤ (v.x2 : ℝ); exact_mod_cast h2
  · show (0 : ℝ) ≤ (v.x3 : ℝ); exact_mod_cast h3

theorem sum_cast_get (v : V4 ℚ) : ∑ j, v.cast.get j = ((v.sum : ℚ) : ℝ) := by
  simp [Fin.sum_univ_four, V4.get, V4.sum]

/-- Multiplier validity on the patch (mask 0: the multiplier follows z; |z_j| ≤ rad_j). -/
theorem mult_valid (F : Facet ℝ) (σ : V3 ℝ) (ν : V4 ℝ) (hν : ∀ j, 0 ≤ ν.get j)
    (δ : Fin 3 → ℝ) (h0 : |δ 0| ≤ σ.x0) (h1 : |δ 1| ≤ σ.x1) (h2 : |δ 2| ≤ σ.x2) (j : Fin 4) :
    0 ≤ ν.get j - (1 - (maskV (lcRad F σ) ν).get j) * (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j) ∧
    0 ≤ ν.get j + (1 - (maskV (lcRad F σ) ν).get j) * (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j) := by
  have hz := zrad (δ 0) (δ 1) (δ 2) σ.x0 σ.x1 σ.x2 (F.c0.get j) (F.c1.get j) (F.c2.get j) h0 h1 h2
  have hn := hν j
  fin_cases j <;>
    simp only [maskV, lcRad, V4.add, V4.smul, V4.abs, V4.get] at hz hn ⊢ <;>
    exact ⟨nu_minus_ok _ _ _ hn (by linarith), nu_plus_ok _ _ _ hn (by linarith)⟩

theorem leafOK_sound {D η : ℚ} (hη : 0 < η) (F : Facet ℚ) (c σ : V3 ℚ) (m : Mult ℚ)
    (h : leafOK (vertArr D) η F c σ m = true) (δ : Fin 3 → ℝ)
    (hδ0 : |δ 0| ≤ (σ.x0 : ℝ)) (hδ1 : |δ 1| ≤ (σ.x1 : ℝ)) (hδ2 : |δ 2| ≤ (σ.x2 : ℝ)) :
    DirGood (vertR (D : ℝ)) (fun j => (Tmul (V4.ins F.k (sgn F.s) c)).cast.get j +
      (δ 0 * F.c0.cast.get j + δ 1 * F.c1.cast.get j + δ 2 * F.c2.cast.get j)) := by
  simp only [leafOK, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨hν1, hθ1⟩, hν2⟩, hθ2⟩, hΘ1⟩, hΘ2⟩, hall⟩ := h
  set d0 := Tmul (V4.ins F.k (sgn F.s) c) with hd0
  have hv : ∀ v : Fin 11, leafVal (M4.ofFn (vertQ D v)) F d0 σ m ≤ -η := fun v => by
    rw [Array.all_eq_true] at hall
    have := hall v.val (by simp [vertArr])
    simpa [vertArr] using this
  have hσ0 : |δ 0| ≤ σ.cast.x0 := hδ0
  have hσ1 : |δ 1| ≤ σ.cast.x1 := hδ1
  have hσ2 : |δ 2| ≤ σ.cast.x2 := hδ2
  refine ⟨fun j => m.cast.nu1.get j - (1 - (maskV (lcRad F.cast σ.cast) m.cast.nu1).get j) *
      (δ 0 * F.cast.c0.get j + δ 1 * F.cast.c1.get j + δ 2 * F.cast.c2.get j), m.cast.th1.get,
    fun j => m.cast.nu2.get j + (1 - (maskV (lcRad F.cast σ.cast) m.cast.nu2).get j) *
      (δ 0 * F.cast.c0.get j + δ 1 * F.cast.c1.get j + δ 2 * F.cast.c2.get j), m.cast.th2.get,
    ⟨fun j => (mult_valid F.cast σ.cast m.cast.nu1 (V4.nonneg_cast hν1) δ hσ0 hσ1 hσ2 j).1,
      V4.nonneg_cast hθ1, by rw [Mult.cast_th1, sum_cast_get]; exact_mod_cast hΘ1⟩,
    ⟨fun j => (mult_valid F.cast σ.cast m.cast.nu2 (V4.nonneg_cast hν2) δ hσ0 hσ1 hσ2 j).2,
      V4.nonneg_cast hθ2, by rw [Mult.cast_th2, sum_cast_get]; exact_mod_cast hΘ2⟩,
    fun v j => d0.cast.get j / ((sqrtUp (d0.dot ((M4.ofFn (vertQ D v)).mulV d0)) : ℚ) : ℝ), fun v => ?_⟩
  rw [← vert_get_cast D v]
  set E := M4.ofFn (vertQ D v)
  set n : ℚ := sqrtUp (d0.dot (E.mulV d0))
  have hn : (0 : ℝ) < (n : ℝ) := by exact_mod_cast sqrtUp_pos _
  have hN : d0.cast.dot (E.cast.mulV d0.cast) ≤ (n : ℝ) ^ 2 := by
    rw [← M4.cast_mulV, ← V4.cast_dot]; exact_mod_cast le_sqrtUp_sq _
  have hval : leafCore E.cast F.cast d0.cast σ.cast m.cast (n : ℝ) < 0 := by
    rw [← leafCore_cast]
    have := hv v
    have h2 : ((leafVal E F d0 σ m : ℚ) : ℝ) ≤ ((-η : ℚ) : ℝ) := by exact_mod_cast this
    have h3 : (0 : ℝ) < (η : ℝ) := by exact_mod_cast hη
    simp only [leafVal] at h2
    push_cast at h2
    linarith
  exact ⟨qf_c_le E.cast d0.cast _ hn hN,
    leaf_real E.cast (vert_symm D v) F.cast σ.cast d0.cast m.cast _ hval δ hσ0 hσ1 hσ2⟩

/-- Columns of the facet are the derivative of its centre map. -/
def FacetAffine (F : Facet ℚ) : Prop := ∀ (c : V3 ℚ) (j : Fin 4),
  (Tmul (V4.ins F.k (sgn F.s) c)).get j =
    (Tmul (V4.ins F.k (sgn F.s) ⟨0, 0, 0⟩)).get j + (c.x0 * F.c0.get j + c.x1 * F.c1.get j + c.x2 * F.c2.get j)

theorem mkFacet_affine (k : Fin 4) (s : Bool) : FacetAffine (mkFacet k s) := by
  intro c j
  fin_cases k <;> fin_cases j <;>
    simp [mkFacet, Tmul, V4.ins, V4.get, Tcol, V4.ofFn, V4.sum, Fin.succAbove] <;> ring

theorem dir_shift (F : Facet ℚ) (hF : FacetAffine F) (c c' : V3 ℚ) (δ δ' : Fin 3 → ℝ)
    (e0 : (c'.x0 : ℝ) + δ' 0 = c.x0 + δ 0) (e1 : (c'.x1 : ℝ) + δ' 1 = c.x1 + δ 1)
    (e2 : (c'.x2 : ℝ) + δ' 2 = c.x2 + δ 2) :
    (fun j => (Tmul (V4.ins F.k (sgn F.s) c')).cast.get j +
      (δ' 0 * F.c0.cast.get j + δ' 1 * F.c1.cast.get j + δ' 2 * F.c2.cast.get j)) =
    (fun j => (Tmul (V4.ins F.k (sgn F.s) c)).cast.get j +
      (δ 0 * F.c0.cast.get j + δ 1 * F.c1.cast.get j + δ 2 * F.c2.cast.get j)) := by
  funext j
  have a1 : ((Tmul (V4.ins F.k (sgn F.s) c')).get j : ℝ) =
      (((Tmul (V4.ins F.k (sgn F.s) (⟨0, 0, 0⟩ : V3 ℚ))).get j : ℚ) : ℝ) +
      ((c'.x0 : ℝ) * (F.c0.get j : ℝ) + (c'.x1 : ℝ) * (F.c1.get j : ℝ) + (c'.x2 : ℝ) * (F.c2.get j : ℝ)) := by
    rw [hF c' j]; push_cast; ring
  have a2 : ((Tmul (V4.ins F.k (sgn F.s) c)).get j : ℝ) =
      (((Tmul (V4.ins F.k (sgn F.s) (⟨0, 0, 0⟩ : V3 ℚ))).get j : ℚ) : ℝ) +
      ((c.x0 : ℝ) * (F.c0.get j : ℝ) + (c.x1 : ℝ) * (F.c1.get j : ℝ) + (c.x2 : ℝ) * (F.c2.get j : ℝ)) := by
    rw [hF c j]; push_cast; ring
  simp only [V4.cast_get]
  rw [a1, a2]
  linear_combination (F.c0.get j : ℝ) * e0 + (F.c1.get j : ℝ) * e1 + (F.c2.get j : ℝ) * e2

theorem treeOK_sound {D η : ℚ} (hη : 0 < η) (F : Facet ℚ) (hF : FacetAffine F) :
    ∀ (t : CTree) (c σ : V3 ℚ), treeOK (vertArr D) η F c σ t = true →
    ∀ δ : Fin 3 → ℝ, |δ 0| ≤ (σ.x0 : ℝ) → |δ 1| ≤ (σ.x1 : ℝ) → |δ 2| ≤ (σ.x2 : ℝ) →
    DirGood (vertR (D : ℝ)) (fun j => (Tmul (V4.ins F.k (sgn F.s) c)).cast.get j +
      (δ 0 * F.c0.cast.get j + δ 1 * F.c1.cast.get j + δ 2 * F.c2.cast.get j))
  | .leaf m, c, σ, h, δ, h0, h1, h2 => leafOK_sound hη F c σ m h δ h0 h1 h2
  | .node ax l r, c, σ, h, δ, h0, h1, h2 => by
      simp only [treeOK, Bool.and_eq_true] at h
      obtain ⟨hl, hr⟩ := h
      have a0 := abs_le.mp h0
      have a1 := abs_le.mp h1
      have a2 := abs_le.mp h2
      fin_cases ax
      · by_cases hs : δ 0 ≤ 0
        · have := treeOK_sound hη F hF l (cL 0 c σ) (sH 0 σ) hl ![δ 0 + σ.x0 / 2, δ 1, δ 2]
            (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h1) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cL 0 c σ) δ _ (by simp [cL] <;> ring) (by simp [cL]) (by simp [cL])] at this
        · have := treeOK_sound hη F hF r (cR 0 c σ) (sH 0 σ) hr ![δ 0 - σ.x0 / 2, δ 1, δ 2]
            (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h1) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cR 0 c σ) δ _ (by simp [cR] <;> ring) (by simp [cR]) (by simp [cR])] at this
      · by_cases hs : δ 1 ≤ 0
        · have := treeOK_sound hη F hF l (cL 1 c σ) (sH 1 σ) hl ![δ 0, δ 1 + σ.x1 / 2, δ 2]
            (by simpa [sH] using h0) (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cL 1 c σ) δ _ (by simp [cL]) (by simp [cL] <;> ring) (by simp [cL])] at this
        · have := treeOK_sound hη F hF r (cR 1 c σ) (sH 1 σ) hr ![δ 0, δ 1 - σ.x1 / 2, δ 2]
            (by simpa [sH] using h0) (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cR 1 c σ) δ _ (by simp [cR]) (by simp [cR] <;> ring) (by simp [cR])] at this
      · by_cases hs : δ 2 ≤ 0
        · have := treeOK_sound hη F hF l (cL 2 c σ) (sH 2 σ) hl ![δ 0, δ 1, δ 2 + σ.x2 / 2]
            (by simpa [sH] using h0) (by simpa [sH] using h1) (by simp [sH]; rw [abs_le]; constructor <;> linarith)
          rwa [dir_shift F hF c (cL 2 c σ) δ _ (by simp [cL]) (by simp [cL]) (by simp [cL] <;> ring)] at this
        · have := treeOK_sound hη F hF r (cR 2 c σ) (sH 2 σ) hr ![δ 0, δ 1, δ 2 - σ.x2 / 2]
            (by simpa [sH] using h0) (by simpa [sH] using h1) (by simp [sH]; rw [abs_le]; constructor <;> linarith)
          rwa [dir_shift F hF c (cR 2 c σ) δ _ (by simp [cR]) (by simp [cR]) (by simp [cR] <;> ring)] at this

/-- T = I − J/7 as a real matrix. -/
noncomputable def Tmat : Matrix (Fin 4) (Fin 4) ℝ := Matrix.of fun i j => (if i = j then 1 else 0) - 1 / 7

theorem Tmat_surj : Function.Surjective Tmat.mulVec := by
  intro y
  refine ⟨fun j => y j + (y 0 + y 1 + y 2 + y 3) / 3, ?_⟩
  funext i
  fin_cases i <;> simp [Tmat, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;> ring

theorem dir_eq (k : Fin 4) (s : Bool) (u : Fin 4 → ℝ) (hk : u k = if s then 1 else -1) :
    Tmat.mulVec u = fun j => (Tmul (V4.ins (mkFacet k s : Facet ℚ).k (sgn (mkFacet k s : Facet ℚ).s) ⟨0, 0, 0⟩)).cast.get j +
      (u (k.succAbove 0) * (mkFacet k s : Facet ℚ).c0.cast.get j + u (k.succAbove 1) * (mkFacet k s : Facet ℚ).c1.cast.get j +
        u (k.succAbove 2) * (mkFacet k s : Facet ℚ).c2.cast.get j) := by
  funext j
  fin_cases k <;> fin_cases j <;> cases s <;>
    simp [Tmat, Matrix.mulVec, dotProduct, Fin.sum_univ_four, mkFacet, Tmul, V4.ins, V4.cast, V4.get, Tcol,
      V4.ofFn, V4.sum, sgn, Fin.succAbove] at hk ⊢ <;> rw [hk] <;> ring

theorem certOK_sound {D η : ℚ} (hη : 0 < η) (ts : Fin 8 → CTree) (h : certOK D η ts = true) :
    ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) → DirGood (vertR (D : ℝ)) (Tmat.mulVec u) := by
  intro u hu ⟨k, hk⟩
  simp only [certOK, List.all_eq_true, List.mem_finRange, true_implies] at h
  have hb : ∀ i : Fin 3, |u (k.succAbove i)| ≤ (((1 : ℚ)) : ℝ) := fun i => by simpa using hu _
  rcases (abs_eq zero_le_one).mp hk with hp | hm
  · have hf := h ⟨2 * k.val, by omega⟩
    have hfk : facetK ⟨2 * k.val, by omega⟩ = k := by ext; simp [facetK]
    have hfs : facetS ⟨2 * k.val, by omega⟩ = true := by simp [facetS]
    rw [hfk, hfs] at hf
    have := treeOK_sound hη (mkFacet k true) (mkFacet_affine k true) _ ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ hf
      (fun i => u (k.succAbove i)) (hb 0) (hb 1) (hb 2)
    rw [dir_eq k true u (by simpa using hp)]
    simpa using this
  · have hf := h ⟨2 * k.val + 1, by omega⟩
    have hfk : facetK ⟨2 * k.val + 1, by omega⟩ = k := by ext; simp [facetK]; omega
    have hfs : facetS ⟨2 * k.val + 1, by omega⟩ = false := by simp [facetS]
    rw [hfk, hfs] at hf
    have := treeOK_sound hη (mkFacet k false) (mkFacet_affine k false) _ ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ hf
      (fun i => u (k.succAbove i)) (hb 0) (hb 1) (hb 2)
    rw [dir_eq k false u (by simpa using hm)]
    simpa using this

end P7Chk

/-! ## Certificate data and the interface theorem (r0 = 1957) -/

namespace P7Chk
open P7Red

/-- Certificate (generated by gen_cert.py; tokens: "N ax" | "L" + 16 numerators over 2^24, facets 0..7). -/
def certData : String := "N 0 N 1 N 2 N 0 N 1 N 2 N 0 L 1 4541921 4541921 4541921 7412805 1 1 1 5096607 1 1 1 1 3594089 3594089 3594089 L 1 4541921 4541921 4541921 7412805 1 1 1 5096607 1 1 1 1 3594089 3594089 3594089 N 0 L 1 5200822 5200821 1 6955399 1 1 1 6280403 1 1 1 1 4134300 4134301 698703 L 1 5200822 5200821 1 6955399 1 1 1 6280403 1 1 1 1 4134300 4134301 698703 N 2 N 0 L 1 5200821 1 5200819 6955398 1 1 1 6280403 1 1 1 1 4134300 698703 4134301 L 1 5200821 1 5200819 6955398 1 1 1 6280403 1 1 1 1 4134300 698703 4134301 N 0 N 1 L 1 7673423 1 1 6547341 1 1 1 7059373 1 1 1 1 5146824 1214273 1214273 L 1 7673423 1 1 6547341 1 1 1 7059373 1 1 1 1 5146824 1214273 1214273 N 1 L 1 4557654 1466123 1 6454363 1 1 1 7384296 1 1 1 1 3302054 2438140 1389565 L 1 5000712 1 1 6343818 1 1 1 7709232 1 1 1 1 3554450 1564850 1564850 N 1 N 2 N 0 L 1 1 5200826 5200825 6955400 1 1 1 6280403 1 1 1 1 698703 4134301 4134301 L 1 1 5200826 5200825 6955400 1 1 1 6280403 1 1 1 1 698703 4134301 4134301 N 0 N 1 L 1 973427 6142340 1 6564261 1 1 1 7059382 1 1 1 1 2262844 4098256 1214268 L 1 973427 6142340 1 6564261 1 1 1 7059382 1 1 1 1 2262844 4098256 1214268 N 1 L 1 1 6051609 1 6352838 1 1 1 7709178 1 1 1 1 516283 4602978 1564886 L 1 1 6051609 1 6352838 1 1 1 7709178 1 1 1 1 516283 4602978 1564886 N 2 N 0 N 1 L 1 973422 1 6142337 6564259 1 1 1 7059382 1 1 1 1 2262844 1214268 4098256 L 1 973422 1 6142337 6564259 1 1 1 7059382 1 1 1 1 2262844 1214268 4098256 N 1 L 1 1 1 6051608 6352837 1 1 1 7709178 1 1 1 1 516283 1564886 4602978 L 1 1 1 6051608 6352837 1 1 1 7709178 1 1 1 1 516283 1564886 4602978 N 0 N 1 L 1 1836547 1836548 260604 6277110 1 1 1 8171170 1 1 1 1 2264864 2264863 1747380 L 1 1722429 634563 634563 6131582 1 1 1 8373756 1 1 1 1 1992205 1914040 1914040 L 1 1004879 1004879 1004879 6015728 1 1 1 8987794 1 1 1 1 2030268 2030268 2030268 N 0 N 1 N 2 N 0 L 1 4420915 4420918 1 6587537 1 1 1229497 7361407 1 1 1 1 4257982 4257981 1 N 1 L 1 3339783 4405381 1 6448914 1 1 1129764 7538190 1 1 1 1 4038871 3910180 1 L 1 3339783 4405381 1 6448914 1 1 1129764 7538190 1 1 1 1 4038871 3910180 1 N 0 L 1 3575284 3575276 1 5420589 1 1 4509156 6750415 1 1 3515440 1 4647961 4647963 1 L 1 3575284 3575276 1 5420589 1 1 4509156 6750415 1 1 3515440 1 4647961 4647963 1 N 2 N 0 N 1 L 1 6541378 1 1 6217048 1 1 967057 8210841 1 1 1 1 5555881 1333288 1 L 1 6541378 1 1 6217048 1 1 967057 8210841 1 1 1 1 5555881 1333288 1 N 1 L 1 3863502 614759 1 6173641 1 1 773477 8547167 1 1 1 1 3757324 2601935 1 L 1 3877664 1 1 6049488 1 1 684548 8883442 1 1 1 1 4055846 1773458 1 N 0 N 1 L 1 5196036 1 1 5022451 1 1 4280712 7291892 1 1 4143476 1 5970500 1713436 1 L 1 5196036 1 1 5022451 1 1 4280712 7291892 1 1 4143476 1 5970500 1713436 1 N 1 L 1 2531484 1 1 4851709 1 1 3995131 7786841 1 1 4495194 1 4463131 2168201 1 L 1 2531484 1 1 4851709 1 1 3995131 7786841 1 1 4495194 1 4463131 2168201 1 N 1 N 2 N 0 N 1 L 1 125198 5442104 1 6265407 1 1 892244 8210811 1 1 1 1 2381882 4507302 1 L 1 125198 5442104 1 6265407 1 1 892244 8210811 1 1 1 1 2381882 4507302 1 L 1 1 5209061 1 6131471 1 1 824059 8547134 1 1 1 1 1553377 4805865 1 N 0 N 1 L 1 1 4157654 1 5063798 1 1 4191391 7291895 1 1 4143475 1 2762011 4921925 1 L 1 1 4157654 1 5063798 1 1 4191391 7291895 1 1 4143475 1 2762011 4921925 1 L 1 1 3863431 1 4935738 1 1 4136624 7539383 1 1 4319324 1 1940813 5216827 1 N 2 N 0 N 1 L 1 1173673 1173675 1 6032695 1 1 518664 9332447 1 1 1 1 2676220 2676220 1 L 1 1600502 1 1 5935129 1 1 402341 9725751 1 1 1 1 2851607 2184244 1 L 1 476717 476717 1 5806629 1 1 298417 10186167 1 1 1 1 2370376 2370376 1 N 0 N 1 L 1 1028958 1 1 4692536 1 1 3720787 9190488 1 1 3788951 1 3571715 2523136 1 L 1 1028958 1 1 4692536 1 1 3720787 9190488 1 1 3788951 1 3571715 2523136 1 L 1 1 1 1 4591246 1 1 3603387 9352226 1 1 4064632 1 2759929 2759929 1 N 2 N 0 N 1 N 2 N 0 L 1 4420915 1 4420919 6587537 1 1229497 1 7361408 1 1 1 1 4257982 1 4257981 N 1 L 1 3339783 1 4405381 6448914 1 1129764 1 7538190 1 1 1 1 4038871 1 3910180 L 1 3339783 1 4405381 6448914 1 1129764 1 7538190 1 1 1 1 4038871 1 3910180 N 0 N 1 L 1 6541379 1 1 6217048 1 967057 1 8210837 1 1 1 1 5555881 1 1333290 L 1 6541379 1 1 6217048 1 967057 1 8210837 1 1 1 1 5555881 1 1333290 N 1 L 1 3877653 1 1 6049491 1 684548 1 8883404 1 1 1 1 4055821 1 1773482 L 1 3541128 1 1 5749932 1 1511990 1 9175531 1 1 1 1 4175271 1 1819870 N 2 N 0 L 1 3575281 1 3575268 5420576 1 4509167 1 6750408 1 3515445 1 1 4647959 1 4647963 L 1 3575281 1 3575268 5420576 1 4509167 1 6750408 1 3515445 1 1 4647959 1 4647963 N 0 N 1 L 1 5196035 1 1 5022451 1 4280713 1 7291893 1 4143476 1 1 5970500 1 1713436 L 1 5196035 1 1 5022451 1 4280713 1 7291893 1 4143476 1 1 5970500 1 1713436 N 1 L 1 2867951 1 1 5150965 1 3167341 1 8305285 1 2887797 1 1 4371389 1 2049432 L 1 2531483 1 1 4851708 1 3995131 1 7786841 1 4495194 1 1 4463130 1 2168201 N 1 N 2 N 0 N 1 L 1 125192 1 5442103 6265407 1 892245 1 8210812 1 1 1 1 2381881 1 4507302 L 1 125192 1 5442103 6265407 1 892245 1 8210812 1 1 1 1 2381881 1 4507302 L 1 1 1 5209060 6131471 1 824059 1 8547134 1 1 1 1 1553377 1 4805865 N 0 N 1 L 1 1600502 1 1 5935129 1 402341 1 9725752 1 1 1 1 2851608 1 2184243 L 1 1388016 1 1 5636643 1 1226158 1 10049665 1 1 1 1 2995560 1 2224723 L 1 476691 1 476690 5806635 1 298400 1 10186165 1 1 1 1 2370392 1 2370392 N 2 N 0 N 1 L 1 1 1 4157656 5063799 1 4191390 1 7291894 1 4143475 1 1 2762012 1 4921924 L 1 1 1 4157656 5063799 1 4191390 1 7291894 1 4143475 1 1 2762012 1 4921924 L 1 1 1 3863430 4935737 1 4136625 1 7539383 1 4319324 1 1 1940813 1 5216827 N 0 N 1 L 1 1028958 1 1 4692536 1 3720788 1 9190488 1 3788951 1 1 3571715 1 2523136 L 1 1028958 1 1 4692536 1 3720788 1 9190488 1 3788951 1 1 3571715 1 2523136 L 1 1 1 1 4591247 1 3603387 1 9352225 1 4064633 1 1 2759929 1 2759929 N 0 N 1 N 2 N 0 L 1 5405317 1 1 5870210 1 908284 908284 9370271 1 1 1 1 5997582 1 1 L 1 4076110 1 1 5797313 1 777625 777625 9727117 1 1 1 1 5331133 1 1 N 0 L 1 2776422 1 1 4787808 1 76329 4270811 8342717 1 1 5116032 1 5829497 1 1 L 1 2776422 1 1 4787808 1 76329 4270811 8342717 1 1 5116032 1 5829497 1 1 N 2 N 0 L 1 2776422 1 1 4787808 1 4270811 76329 8342717 1 5116032 1 1 5829497 1 1 L 1 2776422 1 1 4787808 1 4270811 76329 8342717 1 5116032 1 1 5829497 1 1 N 0 L 1 1834882 1 1 3827023 1 3555670 3555670 7982386 1 4222074 4222074 1 6396729 1 1 L 1 1834882 1 1 3827023 1 3555670 3555670 7982386 1 4222074 4222074 1 6396729 1 1 N 1 N 2 N 0 L 1 810219 1 1 5578710 1 385613 385613 11084949 1 1 1 1 3668282 1 1 L 1 1 1 1 5457426 1 275290 275289 11384557 1 1 1 1 2934600 1 1 N 0 L 1 1 1 1 4443763 1 1 3788735 9837531 1 1 4891580 1 4203919 1 1 L 1 1 1 0 4244071 1 1 3699908 9999340 1 1 5167176 1 3489136 1 1 N 2 N 0 L 1 1 1 1 4443763 1 3788735 1 9837531 1 4891580 1 1 4203919 1 1 L 1 1 1 1 4244072 1 3699908 1 9999340 1 5167176 1 1 3489136 1 1 N 0 L 1 1 1 1 3280384 1 3180125 3180125 9251161 1 4530143 4530143 1 3831010 1 1 L 1 1 1 1 3280384 1 3180125 3180125 9251161 1 4530143 4530143 1 3831010 1 1 N 1 N 2 N 0 N 1 N 2 N 0 L 1 1 4420916 4420917 6587537 1229497 1 1 7361410 1 1 1 1 1 4257981 4257981 L 1 1 4209509 4209509 6295801 2049409 1 1 7641806 1 1 1 1 1 4329900 4329900 N 0 L 1 1 5545007 1 6428559 1 1 1 8269228 1 1 1 1 1 4743922 1562710 N 1 L 1 1 4872618 1 5832443 1652134 1 1 8838623 1 1 1 1 1 4922884 1597471 L 1 1 4872618 1 5832443 1652134 1 1 8838623 1 1 1 1 1 4922884 1597471 N 2 N 0 L 1 1 1 5545022 6428558 1 1 1 8269228 1 1 1 1 1 1562710 4743922 N 1 L 1 1 1 4872606 5832430 1652141 1 1 8838638 1 1 1 1 1 1597464 4922900 L 1 1 1 4872606 5832430 1652141 1 1 8838638 1 1 1 1 1 1597464 4922900 N 0 N 1 L 1 1 693523 693521 5852399 1 1 1 9886562 1 1 1 1 1 2395218 2395218 L 1 1 693523 693521 5852399 1 1 1 9886562 1 1 1 1 1 2395218 2395218 N 1 L 1 1 1388016 1 5636642 1226159 1 1 10049664 1 1 1 1 1 2995559 2224725 L 1 1 300865 300865 5511728 1119616 1 1 10485761 1 1 1 1 1 2420627 2420627 N 1 N 2 N 0 L 1 1 3786699 3786693 5712342 3689228 1 1 7264295 1910323 1 1 1 1 4542327 4542328 L 1 1 3575290 3575287 5420608 4509140 1 1 6750422 3515436 1 1 1 1 4647962 4647963 N 0 N 1 L 1 1 4199716 1 5234544 3308480 1 1 8057798 2711945 1 1 1 1 5125065 1822054 L 1 1 4199716 1 5234544 3308480 1 1 8057798 2711945 1 1 1 1 5125065 1822054 N 1 L 1 1 3536019 1 4656036 4947759 1 1 7034357 5913649 1 1 1 1 5310803 2058683 L 1 1 3536019 1 4656036 4947759 1 1 7034357 5913649 1 1 1 1 5310803 2058683 N 2 N 0 N 1 L 1 1 1 4199720 5234546 3308478 1 1 8057798 2711945 1 1 1 1 1822054 5125065 L 1 1 1 4199720 5234546 3308478 1 1 8057798 2711945 1 1 1 1 1822054 5125065 N 1 L 1 1 1 3536019 4656036 4947759 1 1 7034357 5913650 1 1 1 1 2058683 5310803 L 1 1 1 3536019 4656036 4947759 1 1 7034357 5913650 1 1 1 1 2058683 5310803 N 0 N 1 L 1 1 1291317 1 4993288 2894437 1 1 9674603 2221506 1 1 1 1 3456717 2408138 L 1 1 1 1 4913664 2766253 1 1 9836356 2497183 1 1 1 1 2644929 2644929 N 1 L 1 1 683532 1 4598119 4359184 1 1 8465563 5529896 1 1 1 1 3689426 2640854 L 1 1 1 1 4431111 4293937 1 1 8694043 5755845 1 1 1 1 2876975 2876975 N 0 N 1 N 2 N 0 L 1 1 4076109 1 5797307 777628 1 777628 9727377 1 1 1 1 1 5331250 1 L 1 1 3751239 1 5544965 1650891 1 602328 9866531 309612 1 1 1 1 5458580 1 N 0 L 1 1 3038389 1 4785074 1 1 4198722 8199742 1 1 4887933 1 1 5852433 1 L 1 1 2451522 1 4535417 949727 1 4095464 8515165 1 1 5329409 1 1 5896636 1 N 2 N 0 N 1 L 1 1 1123316 1 5674014 1 1 408627 10785361 1 1 1 1 1 3725534 1 L 1 1 1 1 5544277 1 1 251160 11084945 1 1 1 1 1 3009706 1 N 1 L 1 1 1 1 5183085 1160443 1 111829 11451705 464853 1 1 1 1 3032901 1 L 1 1 1 1 5183085 1160443 1 111829 11451705 464853 1 1 1 1 3032901 1 N 0 N 1 L 1 1 1 1 4261674 1 1 3606594 9837503 1 1 4891607 1 324594 3470309 1 L 1 1 1 1 4261674 1 1 3606594 9837503 1 1 4891607 1 324594 3470309 1 N 1 L 1 1 1 1 4093099 514145 1 3659878 10161044 1 1 5442914 1 1 3481184 1 L 1 1 1 1 4093099 514145 1 3659878 10161044 1 1 5442914 1 1 3481184 1 N 1 N 2 N 0 N 1 L 1 1 3101358 1 5040180 3397480 1 251729 8849547 3514439 1 1 1 1 5702576 1 L 1 1 3101358 1 5040180 3397480 1 251729 8849547 3514439 1 1 1 1 5702576 1 L 1 1 2776422 1 4787808 4270811 1 76330 8342716 5116032 1 1 1 1 5829496 1 N 0 L 1 1 1801579 1 4030640 2696296 1 3744881 7981323 2732155 1 4829337 1 1 6127191 1 L 1 1 1834900 1 3827101 3555623 1 3555622 7982379 4222083 1 4222083 1 1 6396726 1 N 2 N 0 N 1 L 1 1 1 1 4567305 2863718 1 1 10483471 3599728 1 1 1 1 3332096 1 L 1 1 1 1 4567305 2863718 1 1 10483471 3599728 1 1 1 1 3332096 1 N 1 L 1 1 1 1 4219975 4271021 1 1 9376990 6834539 1 1 1 1 3652495 1 L 1 1 1 1 4219975 4271021 1 1 9376990 6834539 1 1 1 1 3652495 1 N 0 L 1 1 1 1 3280391 3180122 1 3180122 9251160 4530144 1 4530144 1 1 3831010 1 L 1 1 1 1 3280391 3180122 1 3180122 9251160 4530144 1 4530144 1 1 3831010 1 N 2 N 0 N 1 N 2 N 0 L 1 1 1 4076111 5797307 777628 777628 1 9727280 1 1 1 1 1 1 5331207 L 1 1 1 3751241 5544966 1650890 602328 1 9866531 309612 1 1 1 1 1 5458580 N 0 N 1 L 1 1 1 1 5544277 1 251160 1 11084945 1 1 0 1 1 1 3009706 L 1 1 1 1 5544277 1 251160 1 11084945 1 1 0 1 1 1 3009706 N 1 L 1 1 1 1 5183082 1160418 111838 1 11451705 464855 1 1 1 1 1 3032899 L 1 1 1 1 5183082 1160418 111838 1 11451705 464855 1 1 1 1 1 3032899 N 2 N 0 L 1 1 1 3038389 4785074 1 4198722 1 8199743 1 4887933 1 1 1 1 5852433 L 1 1 1 2451521 4535417 949727 4095465 1 8515161 1 5329411 1 1 1 1 5896634 N 0 N 1 L 1 1 1 1 4261674 1 3606595 1 9837502 1 4891607 1 1 324595 1 3470309 L 1 1 1 1 4261674 1 3606595 1 9837502 1 4891607 1 1 324595 1 3470309 N 1 L 1 1 1 1 4093099 514145 3659878 1 10161044 1 5442914 1 1 1 1 3481184 L 1 1 1 1 4093099 514145 3659878 1 10161044 1 5442914 1 1 1 1 3481184 N 1 N 2 N 0 N 1 L 1 1 1 3101358 5040180 3397480 251729 1 8849546 3514440 1 1 1 1 1 5702576 L 1 1 1 3101358 5040180 3397480 251729 1 8849546 3514440 1 1 1 1 1 5702576 L 1 1 1 2776421 4787807 4270812 76330 1 8342716 5116033 1 1 1 1 1 5829496 N 0 N 1 L 1 1 1 1 4567346 2863716 1 1 10483441 3599766 1 1 1 1 1 3332086 L 1 1 1 1 4567346 2863716 1 1 10483441 3599766 1 1 1 1 1 3332086 N 1 L 1 1 1 1 4219977 4271024 1 1 9376991 6834539 1 1 1 1 1 3652495 L 1 1 1 1 4219977 4271024 1 1 9376991 6834539 1 1 1 1 1 3652495 N 2 N 0 L 1 1 1 1801577 4030639 2696296 3744882 1 7981328 2732150 4829334 1 1 1 1 6127193 L 1 1 1 1834841 3827011 3555676 3555676 1 7982407 4222067 4222067 1 1 1 1 6396736 N 0 L 1 1 1 1 3280397 3180119 3180119 1 9251158 4530145 4530145 1 1 1 1 3831009 L 1 1 1 1 3280397 3180119 3180119 1 9251158 4530145 4530145 1 1 1 1 3831009 N 0 N 1 N 2 N 0 N 1 N 2 L 0 0 0 0 5184684 1 1 224288 11983721 0 0 1 1 592587 592587 1 L 0 0 0 0 5184684 1 1 224288 11983721 0 0 1 1 592587 592587 1 N 2 L 0 0 0 0 4839089 1 1149228 100616 12882538 2396746 2396778 2396746 16 2097152 16 2097152 L 0 0 0 0 4839089 1 1149228 100616 12283351 2396746 2396746 2396746 16 2396745 299593 299593 N 1 N 2 L 0 0 0 0 4839086 1149232 1 100615 12882538 2396778 2396746 2396746 16 16 2097152 2097152 L 0 0 0 0 4839086 1149232 1 100615 12283351 2396746 2396746 2396746 16 299593 2396745 299593 N 2 L 0 0 0 0 4534687 1066642 1066642 18193 12283351 2396746 2396746 2396746 16 299593 299593 2396745 L 0 0 0 0 4534687 1066642 1066642 18193 11684165 2396746 2396746 2396746 16 599186 599186 599186 N 0 N 1 L 0 1 1 0 3926888 1 1 3604587 10322836 1 1 5718531 1 1034973 1034973 1 L 0 1 0 0 3911545 1 1 3700186 10484609 1 1 5994180 1 1271772 223182 1 N 1 L 0 0 0 0 3721841 586615 1 3732342 11384572 2696339 2696339 7190268 16 898779 2995931 16 L 0 0 0 0 3721841 586615 1 3732342 10785386 2696339 2696339 6591082 16 1198373 1198373 16 N 2 N 0 N 1 N 2 L 0 1 0 1 4240184 1 2758404 1 10806967 1 4151078 1 1 919976 1 919976 L 0 1 0 0 4230303 1 2859724 1 11684165 2396746 5392709 2396746 16 2696338 16 599186 L 0 1 0 0 4036920 1 4152753 1 9916443 1 7623277 1 1 1387682 1 339101 N 1 N 2 L 0 0 0 0 3993625 747578 2844773 1 11684165 2396746 5392709 2396746 16 599186 16 2696338 L 0 0 0 0 3993625 747578 2844773 1 11084979 2396746 4793523 2396746 16 898779 16 898779 L 0 0 0 0 3721841 586615 3732342 1 10785386 2696339 8688234 4194304 16 1198373 16 2995931 N 0 L 0 1 0 0 2908700 1 3252036 3252038 10485792 2995932 6291488 6291488 16 3595118 16 16 L 0 1 0 0 2908700 1 3252036 3252038 9886606 2995932 5692302 5692302 16 1797559 16 16 N 1 N 2 N 0 N 1 N 2 L 0 0 1 1 4240184 2758403 1 1 10806967 4151078 1 1 1 1 919976 919976 L 0 0 1 0 4230302 2859723 1 1 11684165 5392709 2396746 2396746 16 16 2696338 599186 N 2 L 0 0 0 0 3993626 2844773 747578 1 11684165 5392709 2396746 2396746 16 16 599186 2696338 L 0 0 0 0 3993626 2844773 747578 1 11084979 4793523 2396746 2396746 16 16 898779 898779 N 1 L 0 0 1 0 4036905 4152723 1 1 9916462 7623256 1 1 1 1 1387685 339093 L 0 0 0 0 4068498 4199584 1 1 10785386 8688234 2696339 4194304 16 16 1198373 2995931 N 0 N 1 L 0 0 0 0 3179422 2363199 1 3411775 10785386 4493930 2696339 6591082 16 16 3295525 16 L 0 0 0 0 3179422 2363199 1 3411775 10186199 3894743 2696339 5991895 16 16 1497966 16 L 0 0 1 0 2908703 3252035 1 3252037 9886606 7789454 4493898 5692302 16 16 3595118 16 N 2 N 0 L 0 0 0 0 2908701 3252036 3252038 1 10485792 4194336 6291488 4493898 16 16 16 3295525 L 0 0 0 0 2908701 3252036 3252038 1 9886606 7789454 5692302 4493898 16 16 16 3595118 L 0 0 0 0 2671861 3145592 3145592 1078907 8987827 4793523 4793523 4793523 16 16 16 16 N 0 N 1 N 2 N 0 N 1 N 2 L 8987827 4793523 4793523 4793523 16 16 16 16 0 0 0 0 2671861 3145592 3145592 1078907 N 0 L 9886606 7789454 5692302 4493898 16 16 16 3595118 0 0 0 0 2908701 3252036 3252038 1 L 10485792 4194336 6291488 4493898 16 16 16 3295525 0 0 0 0 2908701 3252036 3252038 1 N 2 N 0 L 9886606 7789454 4493898 5692302 16 16 3595118 16 0 0 1 0 2908703 3252035 1 3252037 N 1 L 10186199 3894743 2696339 5991895 16 16 1497966 16 0 0 0 0 3179422 2363199 1 3411775 L 10785386 4493930 2696339 6591082 16 16 3295525 16 0 0 0 0 3179422 2363199 1 3411775 N 0 N 1 L 10785386 8688234 2696339 4194304 16 16 1198373 2995931 0 0 0 0 4068498 4199584 1 1 L 9916462 7623256 1 1 1 1 1387685 339093 0 0 1 0 4036905 4152723 1 1 N 1 N 2 L 11084979 4793523 2396746 2396746 16 16 898779 898779 0 0 0 0 3993626 2844773 747578 1 L 11684165 5392709 2396746 2396746 16 16 599186 2696338 0 0 0 0 3993626 2844773 747578 1 N 2 L 11684165 5392709 2396746 2396746 16 16 2696338 599186 0 0 1 0 4230302 2859723 1 1 L 10806967 4151078 1 1 1 1 919976 919976 0 0 1 1 4240184 2758403 1 1 N 1 N 2 N 0 L 9886606 2995932 5692302 5692302 16 1797559 16 16 0 1 0 0 2908700 1 3252036 3252038 L 10485792 2995932 6291488 6291488 16 3595118 16 16 0 1 0 0 2908700 1 3252036 3252038 N 0 N 1 L 10785386 2696339 8688234 4194304 16 1198373 16 2995931 0 0 0 0 3721841 586615 3732342 1 N 2 L 11084979 2396746 4793523 2396746 16 898779 16 898779 0 0 0 0 3993625 747578 2844773 1 L 11684165 2396746 5392709 2396746 16 599186 16 2696338 0 0 0 0 3993625 747578 2844773 1 N 1 L 9916443 1 7623277 1 1 1387682 1 339101 0 1 0 0 4036920 1 4152753 1 N 2 L 11684165 2396746 5392709 2396746 16 2696338 16 599186 0 1 0 0 4230303 1 2859724 1 L 10806967 1 4151078 1 1 919976 1 919976 0 1 0 1 4240184 1 2758404 1 N 2 N 0 N 1 L 10785386 2696339 2696339 6591082 16 1198373 1198373 16 0 0 0 0 3721841 586615 1 3732342 L 11384572 2696339 2696339 7190268 16 898779 2995931 16 0 0 0 0 3721841 586615 1 3732342 N 1 L 10484609 1 1 5994180 1 1271772 223182 1 0 1 0 0 3911545 1 1 3700186 L 10322836 1 1 5718531 1 1034973 1034973 1 0 1 1 0 3926888 1 1 3604587 N 0 N 1 N 2 L 11684165 2396746 2396746 2396746 16 599186 599186 599186 0 0 0 0 4534687 1066642 1066642 18193 L 12283351 2396746 2396746 2396746 16 299593 299593 2396745 0 0 0 0 4534687 1066642 1066642 18193 N 2 L 12283351 2396746 2396746 2396746 16 299593 2396745 299593 0 0 0 0 4839086 1149232 1 100615 L 12882538 2396778 2396746 2396746 16 16 2097152 2097152 0 0 0 0 4839086 1149232 1 100615 N 1 N 2 L 12283351 2396746 2396746 2396746 16 2396745 299593 299593 0 0 0 0 4839089 1 1149228 100616 L 12882538 2396746 2396778 2396746 16 2097152 16 2097152 0 0 0 0 4839089 1 1149228 100616 N 2 L 11983721 0 0 1 1 592587 592587 1 0 0 0 0 5184684 1 1 224288 L 11983721 0 0 1 1 592587 592587 1 0 0 0 0 5184684 1 1 224288 N 0 N 1 N 2 N 0 L 9251158 4530145 4530145 1 1 1 1 3831009 1 1 1 1 3280397 3180119 3180119 1 L 9251158 4530145 4530145 1 1 1 1 3831009 1 1 1 1 3280397 3180119 3180119 1 N 0 L 7982407 4222067 4222067 1 1 1 1 6396736 1 1 1 1834841 3827011 3555676 3555676 1 L 7981328 2732150 4829334 1 1 1 1 6127193 1 1 1 1801577 4030639 2696296 3744882 1 N 2 N 0 N 1 L 9376991 6834539 1 1 1 1 1 3652495 1 1 1 1 4219977 4271024 1 1 L 9376991 6834539 1 1 1 1 1 3652495 1 1 1 1 4219977 4271024 1 1 N 1 L 10483441 3599766 1 1 1 1 1 3332086 1 1 1 1 4567346 2863716 1 1 L 10483441 3599766 1 1 1 1 1 3332086 1 1 1 1 4567346 2863716 1 1 N 0 L 8342716 5116033 1 1 1 1 1 5829496 1 1 1 2776421 4787807 4270812 76330 1 N 1 L 8849546 3514440 1 1 1 1 1 5702576 1 1 1 3101358 5040180 3397480 251729 1 L 8849546 3514440 1 1 1 1 1 5702576 1 1 1 3101358 5040180 3397480 251729 1 N 1 N 2 N 0 N 1 L 10161044 1 5442914 1 1 1 1 3481184 1 1 1 1 4093099 514145 3659878 1 L 10161044 1 5442914 1 1 1 1 3481184 1 1 1 1 4093099 514145 3659878 1 N 1 L 9837502 1 4891607 1 1 324595 1 3470309 1 1 1 1 4261674 1 3606595 1 L 9837502 1 4891607 1 1 324595 1 3470309 1 1 1 1 4261674 1 3606595 1 N 0 L 8515161 1 5329411 1 1 1 1 5896634 1 1 1 2451521 4535417 949727 4095465 1 L 8199743 1 4887933 1 1 1 1 5852433 1 1 1 3038389 4785074 1 4198722 1 N 2 N 0 N 1 L 11451705 464855 1 1 1 1 1 3032899 1 1 1 1 5183082 1160418 111838 1 L 11451705 464855 1 1 1 1 1 3032899 1 1 1 1 5183082 1160418 111838 1 N 1 L 11084945 1 1 0 1 1 1 3009706 1 1 1 1 5544277 1 251160 1 L 11084945 1 1 0 1 1 1 3009706 1 1 1 1 5544277 1 251160 1 N 0 L 9866531 309612 1 1 1 1 1 5458580 1 1 1 3751241 5544966 1650890 602328 1 L 9727280 1 1 1 1 1 1 5331207 1 1 1 4076111 5797307 777628 777628 1 N 2 N 0 N 1 N 2 N 0 L 9251160 4530144 1 4530144 1 1 3831010 1 1 1 1 1 3280391 3180122 1 3180122 L 9251160 4530144 1 4530144 1 1 3831010 1 1 1 1 1 3280391 3180122 1 3180122 N 0 N 1 L 9376990 6834539 1 1 1 1 3652495 1 1 1 1 1 4219975 4271021 1 1 L 9376990 6834539 1 1 1 1 3652495 1 1 1 1 1 4219975 4271021 1 1 N 1 L 10483471 3599728 1 1 1 1 3332096 1 1 1 1 1 4567305 2863718 1 1 L 10483471 3599728 1 1 1 1 3332096 1 1 1 1 1 4567305 2863718 1 1 N 2 N 0 L 7982379 4222083 1 4222083 1 1 6396726 1 1 1 1834900 1 3827101 3555623 1 3555622 L 7981323 2732155 1 4829337 1 1 6127191 1 1 1 1801579 1 4030640 2696296 1 3744881 N 0 L 8342716 5116032 1 1 1 1 5829496 1 1 1 2776422 1 4787808 4270811 1 76330 N 1 L 8849547 3514439 1 1 1 1 5702576 1 1 1 3101358 1 5040180 3397480 1 251729 L 8849547 3514439 1 1 1 1 5702576 1 1 1 3101358 1 5040180 3397480 1 251729 N 1 N 2 N 0 N 1 L 10161044 1 1 5442914 1 1 3481184 1 1 1 1 1 4093099 514145 1 3659878 L 10161044 1 1 5442914 1 1 3481184 1 1 1 1 1 4093099 514145 1 3659878 N 1 L 9837503 1 1 4891607 1 324594 3470309 1 1 1 1 1 4261674 1 1 3606594 L 9837503 1 1 4891607 1 324594 3470309 1 1 1 1 1 4261674 1 1 3606594 N 0 N 1 L 11451705 464853 1 1 1 1 3032901 1 1 1 1 1 5183085 1160443 1 111829 L 11451705 464853 1 1 1 1 3032901 1 1 1 1 1 5183085 1160443 1 111829 N 1 L 11084945 1 1 1 1 1 3009706 1 1 1 1 1 5544277 1 1 251160 L 10785361 1 1 1 1 1 3725534 1 1 1 1123316 1 5674014 1 1 408627 N 2 N 0 L 8515165 1 1 5329409 1 1 5896636 1 1 1 2451522 1 4535417 949727 1 4095464 L 8199742 1 1 4887933 1 1 5852433 1 1 1 3038389 1 4785074 1 1 4198722 N 0 L 9866531 309612 1 1 1 1 5458580 1 1 1 3751239 1 5544965 1650891 1 602328 L 9727377 1 1 1 1 1 5331250 1 1 1 4076109 1 5797307 777628 1 777628 N 0 N 1 N 2 N 0 N 1 L 8694043 5755845 1 1 1 1 2876975 2876975 1 1 1 1 4431111 4293937 1 1 L 8465563 5529896 1 1 1 1 3689426 2640854 1 1 683532 1 4598119 4359184 1 1 N 1 L 9836356 2497183 1 1 1 1 2644929 2644929 1 1 1 1 4913664 2766253 1 1 L 9674603 2221506 1 1 1 1 3456717 2408138 1 1 1291317 1 4993288 2894437 1 1 N 0 N 1 L 7034357 5913650 1 1 1 1 2058683 5310803 1 1 1 3536019 4656036 4947759 1 1 L 7034357 5913650 1 1 1 1 2058683 5310803 1 1 1 3536019 4656036 4947759 1 1 N 1 L 8057798 2711945 1 1 1 1 1822054 5125065 1 1 1 4199720 5234546 3308478 1 1 L 8057798 2711945 1 1 1 1 1822054 5125065 1 1 1 4199720 5234546 3308478 1 1 N 2 N 0 N 1 L 7034357 5913649 1 1 1 1 5310803 2058683 1 1 3536019 1 4656036 4947759 1 1 L 7034357 5913649 1 1 1 1 5310803 2058683 1 1 3536019 1 4656036 4947759 1 1 N 1 L 8057798 2711945 1 1 1 1 5125065 1822054 1 1 4199716 1 5234544 3308480 1 1 L 8057798 2711945 1 1 1 1 5125065 1822054 1 1 4199716 1 5234544 3308480 1 1 N 0 L 6750422 3515436 1 1 1 1 4647962 4647963 1 1 3575290 3575287 5420608 4509140 1 1 L 7264295 1910323 1 1 1 1 4542327 4542328 1 1 3786699 3786693 5712342 3689228 1 1 N 1 N 2 N 0 N 1 L 10485761 1 1 1 1 1 2420627 2420627 1 1 300865 300865 5511728 1119616 1 1 L 10049664 1 1 1 1 1 2995559 2224725 1 1 1388016 1 5636642 1226159 1 1 N 1 L 9886562 1 1 1 1 1 2395218 2395218 1 1 693523 693521 5852399 1 1 1 L 9886562 1 1 1 1 1 2395218 2395218 1 1 693523 693521 5852399 1 1 1 N 0 N 1 L 8838638 1 1 1 1 1 1597464 4922900 1 1 1 4872606 5832430 1652141 1 1 L 8838638 1 1 1 1 1 1597464 4922900 1 1 1 4872606 5832430 1652141 1 1 L 8269228 1 1 1 1 1 1562710 4743922 1 1 1 5545022 6428558 1 1 1 N 2 N 0 N 1 L 8838623 1 1 1 1 1 4922884 1597471 1 1 4872618 1 5832443 1652134 1 1 L 8838623 1 1 1 1 1 4922884 1597471 1 1 4872618 1 5832443 1652134 1 1 L 8269228 1 1 1 1 1 4743922 1562710 1 1 5545007 1 6428559 1 1 1 N 0 L 7641806 1 1 1 1 1 4329900 4329900 1 1 4209509 4209509 6295801 2049409 1 1 L 7361410 1 1 1 1 1 4257981 4257981 1 1 4420916 4420917 6587537 1229497 1 1 N 1 N 2 N 0 N 1 N 2 N 0 L 9251161 1 4530143 4530143 1 3831010 1 1 1 1 1 1 3280384 1 3180125 3180125 L 9251161 1 4530143 4530143 1 3831010 1 1 1 1 1 1 3280384 1 3180125 3180125 N 0 L 9999340 1 5167176 1 1 3489136 1 1 1 1 1 1 4244072 1 3699908 1 L 9837531 1 4891580 1 1 4203919 1 1 1 1 1 1 4443763 1 3788735 1 N 2 N 0 L 9999340 1 1 5167176 1 3489136 1 1 1 1 1 0 4244071 1 1 3699908 L 9837531 1 1 4891580 1 4203919 1 1 1 1 1 1 4443763 1 1 3788735 N 0 L 11384557 1 1 1 1 2934600 1 1 1 1 1 1 5457426 1 275290 275289 L 11084949 1 1 1 1 3668282 1 1 1 810219 1 1 5578710 1 385613 385613 N 1 N 2 N 0 L 7982386 1 4222074 4222074 1 6396729 1 1 1 1834882 1 1 3827023 1 3555670 3555670 L 7982386 1 4222074 4222074 1 6396729 1 1 1 1834882 1 1 3827023 1 3555670 3555670 N 0 L 8342717 1 5116032 1 1 5829497 1 1 1 2776422 1 1 4787808 1 4270811 76329 L 8342717 1 5116032 1 1 5829497 1 1 1 2776422 1 1 4787808 1 4270811 76329 N 2 N 0 L 8342717 1 1 5116032 1 5829497 1 1 1 2776422 1 1 4787808 1 76329 4270811 L 8342717 1 1 5116032 1 5829497 1 1 1 2776422 1 1 4787808 1 76329 4270811 N 0 L 9727117 1 1 1 1 5331133 1 1 1 4076110 1 1 5797313 1 777625 777625 L 9370271 1 1 1 1 5997582 1 1 1 5405317 1 1 5870210 1 908284 908284 N 0 N 1 N 2 N 0 L 9352225 1 4064633 1 1 2759929 1 2759929 1 1 1 1 4591247 1 3603387 1 N 1 L 9190488 1 3788951 1 1 3571715 1 2523136 1 1028958 1 1 4692536 1 3720788 1 L 9190488 1 3788951 1 1 3571715 1 2523136 1 1028958 1 1 4692536 1 3720788 1 N 0 L 7539383 1 4319324 1 1 1940813 1 5216827 1 1 1 3863430 4935737 1 4136625 1 N 1 L 7291894 1 4143475 1 1 2762012 1 4921924 1 1 1 4157656 5063799 1 4191390 1 L 7291894 1 4143475 1 1 2762012 1 4921924 1 1 1 4157656 5063799 1 4191390 1 N 2 N 0 L 10186165 1 1 1 1 2370392 1 2370392 1 476691 1 476690 5806635 1 298400 1 N 1 L 10049665 1 1 1 1 2995560 1 2224723 1 1388016 1 1 5636643 1 1226158 1 L 9725752 1 1 1 1 2851608 1 2184243 1 1600502 1 1 5935129 1 402341 1 N 0 L 8547134 1 1 1 1 1553377 1 4805865 1 1 1 5209060 6131471 1 824059 1 N 1 L 8210812 1 1 1 1 2381881 1 4507302 1 125192 1 5442103 6265407 1 892245 1 L 8210812 1 1 1 1 2381881 1 4507302 1 125192 1 5442103 6265407 1 892245 1 N 1 N 2 N 0 N 1 L 7786841 1 4495194 1 1 4463130 1 2168201 1 2531483 1 1 4851708 1 3995131 1 L 8305285 1 2887797 1 1 4371389 1 2049432 1 2867951 1 1 5150965 1 3167341 1 N 1 L 7291893 1 4143476 1 1 5970500 1 1713436 1 5196035 1 1 5022451 1 4280713 1 L 7291893 1 4143476 1 1 5970500 1 1713436 1 5196035 1 1 5022451 1 4280713 1 N 0 L 6750408 1 3515445 1 1 4647959 1 4647963 1 3575281 1 3575268 5420576 1 4509167 1 L 6750408 1 3515445 1 1 4647959 1 4647963 1 3575281 1 3575268 5420576 1 4509167 1 N 2 N 0 N 1 L 9175531 1 1 1 1 4175271 1 1819870 1 3541128 1 1 5749932 1 1511990 1 L 8883404 1 1 1 1 4055821 1 1773482 1 3877653 1 1 6049491 1 684548 1 N 1 L 8210837 1 1 1 1 5555881 1 1333290 1 6541379 1 1 6217048 1 967057 1 L 8210837 1 1 1 1 5555881 1 1333290 1 6541379 1 1 6217048 1 967057 1 N 0 N 1 L 7538190 1 1 1 1 4038871 1 3910180 1 3339783 1 4405381 6448914 1 1129764 1 L 7538190 1 1 1 1 4038871 1 3910180 1 3339783 1 4405381 6448914 1 1129764 1 L 7361408 1 1 1 1 4257982 1 4257981 1 4420915 1 4420919 6587537 1 1229497 1 N 2 N 0 N 1 N 2 N 0 L 9352226 1 1 4064632 1 2759929 2759929 1 1 1 1 1 4591246 1 1 3603387 N 1 L 9190488 1 1 3788951 1 3571715 2523136 1 1 1028958 1 1 4692536 1 1 3720787 L 9190488 1 1 3788951 1 3571715 2523136 1 1 1028958 1 1 4692536 1 1 3720787 N 0 L 10186167 1 1 1 1 2370376 2370376 1 1 476717 476717 1 5806629 1 1 298417 N 1 L 9725751 1 1 1 1 2851607 2184244 1 1 1600502 1 1 5935129 1 1 402341 L 9332447 1 1 1 1 2676220 2676220 1 1 1173673 1173675 1 6032695 1 1 518664 N 2 N 0 L 7539383 1 1 4319324 1 1940813 5216827 1 1 1 3863431 1 4935738 1 1 4136624 N 1 L 7291895 1 1 4143475 1 2762011 4921925 1 1 1 4157654 1 5063798 1 1 4191391 L 7291895 1 1 4143475 1 2762011 4921925 1 1 1 4157654 1 5063798 1 1 4191391 N 0 L 8547134 1 1 1 1 1553377 4805865 1 1 1 5209061 1 6131471 1 1 824059 N 1 L 8210811 1 1 1 1 2381882 4507302 1 1 125198 5442104 1 6265407 1 1 892244 L 8210811 1 1 1 1 2381882 4507302 1 1 125198 5442104 1 6265407 1 1 892244 N 1 N 2 N 0 N 1 L 7786841 1 1 4495194 1 4463131 2168201 1 1 2531484 1 1 4851709 1 1 3995131 L 7786841 1 1 4495194 1 4463131 2168201 1 1 2531484 1 1 4851709 1 1 3995131 N 1 L 7291892 1 1 4143476 1 5970500 1713436 1 1 5196036 1 1 5022451 1 1 4280712 L 7291892 1 1 4143476 1 5970500 1713436 1 1 5196036 1 1 5022451 1 1 4280712 N 0 N 1 L 8883442 1 1 1 1 4055846 1773458 1 1 3877664 1 1 6049488 1 1 684548 L 8547167 1 1 1 1 3757324 2601935 1 1 3863502 614759 1 6173641 1 1 773477 N 1 L 8210841 1 1 1 1 5555881 1333288 1 1 6541378 1 1 6217048 1 1 967057 L 8210841 1 1 1 1 5555881 1333288 1 1 6541378 1 1 6217048 1 1 967057 N 2 N 0 L 6750415 1 1 3515440 1 4647961 4647963 1 1 3575284 3575276 1 5420589 1 1 4509156 L 6750415 1 1 3515440 1 4647961 4647963 1 1 3575284 3575276 1 5420589 1 1 4509156 N 0 N 1 L 7538190 1 1 1 1 4038871 3910180 1 1 3339783 4405381 1 6448914 1 1 1129764 L 7538190 1 1 1 1 4038871 3910180 1 1 3339783 4405381 1 6448914 1 1 1129764 L 7361407 1 1 1 1 4257982 4257981 1 1 4420915 4420918 1 6587537 1 1 1229497 N 0 N 1 N 2 N 0 L 8987794 1 1 1 1 2030268 2030268 2030268 1 1004879 1004879 1004879 6015728 1 1 1 N 1 L 8373756 1 1 1 1 1992205 1914040 1914040 1 1722429 634563 634563 6131582 1 1 1 L 8171170 1 1 1 1 2264864 2264863 1747380 1 1836547 1836548 260604 6277110 1 1 1 N 0 N 1 L 7709178 1 1 1 1 516283 1564886 4602978 1 1 1 6051608 6352837 1 1 1 L 7709178 1 1 1 1 516283 1564886 4602978 1 1 1 6051608 6352837 1 1 1 N 1 L 7059382 1 1 1 1 2262844 1214268 4098256 1 973422 1 6142337 6564259 1 1 1 L 7059382 1 1 1 1 2262844 1214268 4098256 1 973422 1 6142337 6564259 1 1 1 N 2 N 0 N 1 L 7709178 1 1 1 1 516283 4602978 1564886 1 1 6051609 1 6352838 1 1 1 L 7709178 1 1 1 1 516283 4602978 1564886 1 1 6051609 1 6352838 1 1 1 N 1 L 7059382 1 1 1 1 2262844 4098256 1214268 1 973427 6142340 1 6564261 1 1 1 L 7059382 1 1 1 1 2262844 4098256 1214268 1 973427 6142340 1 6564261 1 1 1 N 0 L 6280403 1 1 1 1 698703 4134301 4134301 1 1 5200826 5200825 6955400 1 1 1 L 6280403 1 1 1 1 698703 4134301 4134301 1 1 5200826 5200825 6955400 1 1 1 N 1 N 2 N 0 N 1 L 7709232 1 1 1 1 3554450 1564850 1564850 1 5000712 1 1 6343818 1 1 1 L 7384296 1 1 1 1 3302054 2438140 1389565 1 4557654 1466123 1 6454363 1 1 1 N 1 L 7059373 1 1 1 1 5146824 1214273 1214273 1 7673423 1 1 6547341 1 1 1 L 7059373 1 1 1 1 5146824 1214273 1214273 1 7673423 1 1 6547341 1 1 1 N 0 L 6280403 1 1 1 1 4134300 698703 4134301 1 5200821 1 5200819 6955398 1 1 1 L 6280403 1 1 1 1 4134300 698703 4134301 1 5200821 1 5200819 6955398 1 1 1 N 2 N 0 L 6280403 1 1 1 1 4134300 4134301 698703 1 5200822 5200821 1 6955399 1 1 1 L 6280403 1 1 1 1 4134300 4134301 698703 1 5200822 5200821 1 6955399 1 1 1 N 0 L 5096607 1 1 1 1 3594089 3594089 3594089 1 4541921 4541921 4541921 7412805 1 1 1 L 5096607 1 1 1 1 3594089 3594089 3594089 1 4541921 4541921 4541921 7412805 1 1 1 N 0 N 1 N 2 N 0 N 1 N 2 N 0 L 4541921 1 4541921 4541920 1 7412805 1 1 1 5096606 1 1 3594089 1 3594089 3594089 L 4541921 1 4541921 4541920 1 7412805 1 1 1 5096606 1 1 3594089 1 3594089 3594089 N 0 L 5200818 1 5200816 1 1 6955397 1 1 1 6280404 1 1 4134300 1 4134301 698703 L 5200818 1 5200816 1 1 6955397 1 1 1 6280404 1 1 4134300 1 4134301 698703 N 2 N 0 L 5200817 1 1 5200814 1 6955396 1 1 1 6280404 1 1 4134300 1 698703 4134301 L 5200817 1 1 5200814 1 6955396 1 1 1 6280404 1 1 4134300 1 698703 4134301 N 0 N 1 L 7673357 1 1 1 1 6547313 1 1 1 7059364 1 1 5146816 1 1214277 1214277 L 7673357 1 1 1 1 6547313 1 1 1 7059364 1 1 5146816 1 1214277 1214277 N 1 L 4557656 1 1466123 1 1 6454364 1 1 1 7384296 1 1 3302054 1 2438140 1389564 L 5000712 1 1 1 1 6343818 1 1 1 7709232 1 1 3554449 1 1564850 1564850 N 1 N 2 N 0 L 1 1 5200826 5200825 1 6955400 1 1 1 6280403 1 1 698703 1 4134301 4134301 L 1 1 5200826 5200825 1 6955400 1 1 1 6280403 1 1 698703 1 4134301 4134301 N 0 N 1 L 973418 1 6142335 1 1 6564258 1 1 1 7059382 1 1 2262844 1 4098256 1214268 L 973418 1 6142335 1 1 6564258 1 1 1 7059382 1 1 2262844 1 4098256 1214268 N 1 L 1 1 6051652 1 1 6352855 1 1 1 7709170 1 1 516282 1 4602972 1564894 L 1 1 6051652 1 1 6352855 1 1 1 7709170 1 1 516282 1 4602972 1564894 N 2 N 0 N 1 L 973420 1 1 6142337 1 6564259 1 1 1 7059382 1 1 2262844 1 1214268 4098256 L 973420 1 1 6142337 1 6564259 1 1 1 7059382 1 1 2262844 1 1214268 4098256 N 1 L 1 1 1 6051650 1 6352855 1 1 1 7709170 1 1 516282 1 1564894 4602973 L 1 1 1 6051650 1 6352855 1 1 1 7709170 1 1 516282 1 1564894 4602973 N 0 N 1 L 1836547 1 1836548 260604 1 6277109 1 1 1 8171169 1 1 2264863 1 2264863 1747380 L 1722427 1 634562 634562 1 6131582 1 1 1 8373756 1 1 1992206 1 1914040 1914040 L 1004889 1 1004889 1004889 1 6015721 1 1 1 8987795 1 1 2030267 1 2030267 2030267 N 0 N 1 N 2 N 0 L 4420917 1 4420916 1 1 6587537 1 1229497 1 7361403 1 1 4257979 1 4257979 1 N 1 L 3339783 1 4405381 1 1 6448914 1 1129764 1 7538190 1 1 4038871 1 3910180 1 L 3339783 1 4405381 1 1 6448914 1 1129764 1 7538190 1 1 4038871 1 3910180 1 N 0 L 3575294 1 3575287 1 1 5420613 1 4509136 1 6750423 1 3515435 4647962 1 4647964 1 L 3575294 1 3575287 1 1 5420613 1 4509136 1 6750423 1 3515435 4647962 1 4647964 1 N 2 N 0 N 1 L 6541378 1 1 1 1 6217048 1 967057 1 8210840 1 1 5555881 1 1333289 1 L 6541378 1 1 1 1 6217048 1 967057 1 8210840 1 1 5555881 1 1333289 1 N 1 L 3863502 1 614769 1 1 6173644 1 773476 1 8547147 1 1 3757301 1 2601945 1 L 3877603 1 1 1 1 6049478 1 684557 1 8883480 1 1 4055863 1 1773432 1 N 0 N 1 L 5196035 1 1 1 1 5022450 1 4280713 1 7291893 1 4143475 5970501 1 1713435 1 L 5196035 1 1 1 1 5022450 1 4280713 1 7291893 1 4143475 5970501 1 1713435 1 N 1 L 2531486 1 1 1 1 4851710 1 3995130 1 7786843 1 4495193 4463132 1 2168200 1 L 2531486 1 1 1 1 4851710 1 3995130 1 7786843 1 4495193 4463132 1 2168200 1 N 1 N 2 N 0 N 1 L 125010 1 5442239 1 1 6265404 1 892236 1 8210808 1 1 2381885 1 4507301 1 L 125010 1 5442239 1 1 6265404 1 892236 1 8210808 1 1 2381885 1 4507301 1 L 1 1 5209061 1 1 6131471 1 824059 1 8547133 1 1 1553377 1 4805864 1 N 0 N 1 L 1 1 4157654 1 1 5063798 1 4191392 1 7291895 1 4143475 2762011 1 4921925 1 L 1 1 4157654 1 1 5063798 1 4191392 1 7291895 1 4143475 2762011 1 4921925 1 L 1 1 3863433 1 1 4935739 1 4136624 1 7539383 1 4319324 1940813 1 5216827 1 N 2 N 0 N 1 L 1173631 1 1173630 1 1 6032686 1 518667 1 9332424 1 1 2676234 1 2676234 1 L 1600502 1 1 1 1 5935129 1 402341 1 9725749 1 1 2851607 1 2184247 1 L 476717 1 476717 1 1 5806628 1 298416 1 10186167 1 1 2370375 1 2370375 1 N 0 N 1 L 1028959 1 1 1 1 4692535 1 3720789 1 9190490 1 3788947 3571715 1 2523137 1 L 1028959 1 1 1 1 4692535 1 3720789 1 9190490 1 3788947 3571715 1 2523137 1 L 1 1 1 1 1 4591244 1 3603389 1 9352227 1 4064631 2759929 1 2759929 1 N 2 N 0 N 1 N 2 N 0 L 4420917 1 1 4420917 1 6587537 1229497 1 1 7361404 1 1 4257979 1 1 4257979 N 1 L 3339783 1 1 4405381 1 6448914 1129764 1 1 7538190 1 1 4038871 1 1 3910180 L 3339783 1 1 4405381 1 6448914 1129764 1 1 7538190 1 1 4038871 1 1 3910180 N 0 N 1 L 6541378 1 1 1 1 6217048 967057 1 1 8210837 1 1 5555881 1 1 1333290 L 6541378 1 1 1 1 6217048 967057 1 1 8210837 1 1 5555881 1 1 1333290 N 1 L 3877553 1 1 1 1 6049477 684562 1 1 8883483 1 1 4055859 1 1 1773429 L 3541004 1 1 1 1 5749884 1512046 1 1 9175530 1 1 4175271 1 1 1819870 N 2 N 0 L 3575292 1 1 3575283 1 5420606 4509141 1 1 6750419 3515438 1 4647961 1 1 4647964 L 3575292 1 1 3575283 1 5420606 4509141 1 1 6750419 3515438 1 4647961 1 1 4647964 N 0 N 1 L 5196034 1 1 1 1 5022450 4280713 1 1 7291894 4143475 1 5970501 1 1 1713435 L 5196034 1 1 1 1 5022450 4280713 1 1 7291894 4143475 1 5970501 1 1 1713435 N 1 L 2867959 1 1 1 1 5150969 3167337 1 1 8305284 2887797 1 4371388 1 1 2049432 L 2531485 1 1 1 1 4851709 3995130 1 1 7786842 4495193 1 4463132 1 1 2168201 N 1 N 2 N 0 N 1 L 124946 1 1 5442286 1 6265402 892233 1 1 8210784 1 1 2381903 1 1 4507298 L 124946 1 1 5442286 1 6265402 892233 1 1 8210784 1 1 2381903 1 1 4507298 L 1 1 1 5209061 1 6131471 824059 1 1 8547133 1 1 1553377 1 1 4805864 N 0 N 1 L 1600503 1 1 1 1 5935129 402341 1 1 9725750 1 1 2851607 1 1 2184246 L 1388012 1 1 1 1 5636642 1226159 1 1 10049666 1 1 2995562 1 1 2224722 L 476717 1 1 476717 1 5806628 298416 1 1 10186168 1 1 2370374 1 1 2370374 N 2 N 0 N 1 L 1 1 1 4157654 1 5063798 4191392 1 1 7291895 4143475 1 2762011 1 1 4921925 L 1 1 1 4157654 1 5063798 4191392 1 1 7291895 4143475 1 2762011 1 1 4921925 L 1 1 1 3863432 1 4935738 4136624 1 1 7539383 4319324 1 1940813 1 1 5216827 N 0 N 1 L 1028959 1 1 1 1 4692534 3720789 1 1 9190490 3788948 1 3571715 1 1 2523137 L 1028959 1 1 1 1 4692534 3720789 1 1 9190490 3788948 1 3571715 1 1 2523137 L 1 1 1 1 1 4591245 3603388 1 1 9352226 4064632 1 2759929 1 1 2759929 N 0 N 1 N 2 N 0 L 5405297 1 1 1 1 5870181 908296 908296 1 9370273 1 1 5997582 1 1 1 L 4076142 1 1 1 1 5797341 777613 777613 1 9727209 1 1 5331173 1 1 1 N 0 L 2776424 1 1 1 1 4787809 76329 4270810 1 8342719 1 5116030 5829497 1 1 1 L 2776424 1 1 1 1 4787809 76329 4270810 1 8342719 1 5116030 5829497 1 1 1 N 2 N 0 L 2776424 1 1 1 1 4787809 4270810 76329 1 8342719 5116031 1 5829497 1 1 1 L 2776424 1 1 1 1 4787809 4270810 76329 1 8342719 5116031 1 5829497 1 1 1 N 0 L 1835012 1 1 1 1 3827061 3555649 3555649 1 7982316 4222096 4222096 6396706 1 1 1 L 1835012 1 1 1 1 3827061 3555649 3555649 1 7982316 4222096 4222096 6396706 1 1 1 N 1 N 2 N 0 L 810219 1 1 1 1 5578710 385613 385613 1 11084950 1 1 3668281 1 1 1 L 1 1 1 1 1 5457457 275280 275280 1 11384552 1 1 2934606 1 1 1 N 0 L 1 1 1 1 1 4443762 1 3788737 1 9837531 1 4891580 4203919 1 1 1 L 1 1 1 0 1 4244070 1 3699908 1 9999339 1 5167176 3489137 1 1 1 N 2 N 0 L 1 1 1 1 1 4443762 3788737 1 1 9837531 4891580 1 4203919 1 1 1 L 1 1 1 1 1 4244070 3699908 1 1 9999340 5167175 1 3489137 1 1 1 N 0 L 1 1 1 1 1 3280379 3180127 3180127 1 9251163 4530141 4530141 3831011 1 1 1 L 1 1 1 1 1 3280379 3180127 3180127 1 9251163 4530141 4530141 3831011 1 1 1 N 1 N 2 N 0 N 1 N 2 N 0 L 1 1 4420916 4420917 1229497 6587537 1 1 1 7361409 1 1 1 1 4257978 4257978 L 1 1 4209509 4209509 2049409 6295801 1 1 1 7641804 1 1 1 1 4329894 4329894 N 0 L 1 1 5545021 1 1 6428558 1 1 1 8269228 1 1 1 1 4743922 1562710 N 1 L 1 1 4872670 1 1652106 5832490 1 1 1 8838629 1 1 1 1 4922891 1597468 L 1 1 4872670 1 1652106 5832490 1 1 1 8838629 1 1 1 1 4922891 1597468 N 2 N 0 L 1 1 1 5545020 1 6428558 1 1 1 8269227 1 1 1 1 1562710 4743922 N 1 L 1 1 1 4872611 1652138 5832436 1 1 1 8838621 1 1 1 1 1597472 4922882 L 1 1 1 4872611 1652138 5832436 1 1 1 8838621 1 1 1 1 1597472 4922882 N 0 N 1 L 1 1 693522 693521 1 5852396 1 1 1 9886564 1 1 1 1 2395202 2395202 L 1 1 693522 693521 1 5852396 1 1 1 9886564 1 1 1 1 2395202 2395202 N 1 L 1 1 1388015 1 1226159 5636642 1 1 1 10049665 1 1 1 1 2995560 2224724 L 1 1 300868 300868 1119615 5511728 1 1 1 10485761 1 1 1 1 2420627 2420627 N 1 N 2 N 0 L 1 1 3786698 3786691 3689231 5712337 1 1 1910323 7264296 1 1 1 1 4542327 4542329 L 1 1 3575294 3575292 4509131 5420619 1 1 3515435 6750425 1 1 1 1 4647963 4647964 N 0 N 1 L 1 1 4199713 1 3308482 5234543 1 1 2711945 8057798 1 1 1 1 5125065 1822054 L 1 1 4199713 1 3308482 5234543 1 1 2711945 8057798 1 1 1 1 5125065 1822054 N 1 L 1 1 3536015 1 4947759 4656036 1 1 5913650 7034356 1 1 1 1 5310803 2058683 L 1 1 3536015 1 4947759 4656036 1 1 5913650 7034356 1 1 1 1 5310803 2058683 N 2 N 0 N 1 L 1 1 1 4199716 3308480 5234544 1 1 2711945 8057798 1 1 1 1 1822054 5125065 L 1 1 1 4199716 3308480 5234544 1 1 2711945 8057798 1 1 1 1 1822054 5125065 N 1 L 1 1 1 3536016 4947759 4656036 1 1 5913650 7034356 1 1 1 1 2058683 5310803 L 1 1 1 3536016 4947759 4656036 1 1 5913650 7034356 1 1 1 1 2058683 5310803 N 0 N 1 L 1 1 1291316 1 2894436 4993288 1 1 2221506 9674603 1 1 1 1 3456717 2408138 L 1 1 1 1 2766254 4913663 1 1 2497182 9836357 1 1 1 1 2644930 2644930 N 1 L 1 1 683531 1 4359184 4598118 1 1 5529899 8465562 1 1 1 1 3689424 2640852 L 1 1 1 1 4293939 4431108 1 1 5755852 8694036 1 1 1 1 2876974 2876974 N 0 N 1 N 2 N 0 L 1 1 4076111 1 777628 5797307 1 777628 1 9727287 1 1 1 1 5331210 1 L 1 1 3751242 1 1650889 5544967 1 602328 309612 9866531 1 1 1 1 5458580 1 N 0 L 1 1 3038389 1 1 4785074 1 4198722 1 8199743 1 4887933 1 1 5852433 1 L 1 1 2451522 1 949727 4535418 1 4095464 1 8515167 1 5329407 1 1 5896637 1 N 2 N 0 N 1 L 1 1 1123314 1 1 5674016 1 408626 1 10785363 1 1 1 1 3725536 1 L 1 1 1 1 1 5544275 1 251159 1 11084945 1 1 1 1 3009704 1 N 1 L 1 1 1 1 1160442 5183086 1 111829 464853 11451705 1 1 1 1 3032901 1 L 1 1 1 1 1160442 5183086 1 111829 464853 11451705 1 1 1 1 3032901 1 N 0 N 1 L 1 1 1 1 1 4261669 1 3606598 1 9837493 1 4891614 324597 1 3470308 1 L 1 1 1 1 1 4261669 1 3606598 1 9837493 1 4891614 324597 1 3470308 1 N 1 L 1 1 1 1 514145 4093097 1 3659881 1 10161046 1 5442912 1 1 3481185 1 L 1 1 1 1 514145 4093097 1 3659881 1 10161046 1 5442912 1 1 3481185 1 N 1 N 2 N 0 N 1 L 1 1 3101358 1 3397480 5040180 1 251729 3514440 8849547 1 1 1 1 5702576 1 L 1 1 3101358 1 3397480 5040180 1 251729 3514440 8849547 1 1 1 1 5702576 1 L 1 1 2776422 1 4270811 4787808 1 76329 5116032 8342716 1 1 1 1 5829496 1 N 0 L 1 1 1801578 1 2696296 4030639 1 3744882 2732155 7981322 1 4829337 1 1 6127191 1 L 1 1 1834865 1 3555657 3827048 1 3555657 4222074 7982395 1 4222074 1 1 6396732 1 N 2 N 0 N 1 L 1 1 1 1 2863771 4567372 1 1 3599748 10483451 1 1 1 1 3332092 1 L 1 1 1 1 2863771 4567372 1 1 3599748 10483451 1 1 1 1 3332092 1 N 1 L 1 1 1 1 4271051 4219994 1 1 6834524 9376967 1 1 1 1 3652516 1 L 1 1 1 1 4271051 4219994 1 1 6834524 9376967 1 1 1 1 3652516 1 N 0 L 1 1 1 1 3180120 3280395 1 3180120 4530144 9251159 1 4530144 1 1 3831010 1 L 1 1 1 1 3180120 3280395 1 3180120 4530144 9251159 1 4530144 1 1 3831010 1 N 2 N 0 N 1 N 2 N 0 L 1 1 1 4076110 777629 5797307 777629 1 1 9727274 1 1 1 1 1 5331204 L 1 1 1 3751245 1650887 5544968 602328 1 309611 9866531 1 1 1 1 1 5458580 N 0 N 1 L 1 1 1 1 1 5544275 251159 1 1 11084945 1 1 1 1 1 3009704 L 1 1 1 1 1 5544275 251159 1 1 11084945 1 1 1 1 1 3009704 N 1 L 1 0 1 1 1160443 5183086 111828 1 464853 11451705 1 1 1 1 1 3032901 L 1 0 1 1 1160443 5183086 111828 1 464853 11451705 1 1 1 1 1 3032901 N 2 N 0 L 1 1 1 3038389 1 4785074 4198722 1 1 8199743 4887932 1 1 1 1 5852433 L 1 1 1 2451521 949727 4535417 4095464 1 1 8515163 5329410 1 1 1 1 5896635 N 0 N 1 L 1 1 1 1 1 4261670 3606597 1 1 9837493 4891615 1 324597 1 1 3470307 L 1 1 1 1 1 4261670 3606597 1 1 9837493 4891615 1 324597 1 1 3470307 N 1 L 1 1 1 1 514145 4093097 3659881 1 1 10161046 5442912 1 1 1 1 3481185 L 1 1 1 1 514145 4093097 3659881 1 1 10161046 5442912 1 1 1 1 3481185 N 1 N 2 N 0 N 1 L 1 1 1 3101358 3397480 5040180 251728 1 3514440 8849546 1 1 1 1 1 5702576 L 1 1 1 3101358 3397480 5040180 251728 1 3514440 8849546 1 1 1 1 1 5702576 L 1 1 1 2776421 4270812 4787807 76329 1 5116032 8342716 1 1 1 1 1 5829496 N 0 N 1 L 1 1 1 1 2863746 4567445 1 1 3599751 10483449 1 1 1 1 1 3332091 L 1 1 1 1 2863746 4567445 1 1 3599751 10483449 1 1 1 1 1 3332091 N 1 L 1 1 1 1 4271012 4219967 1 1 6834540 9376989 1 1 1 1 1 3652495 L 1 1 1 1 4271012 4219967 1 1 6834540 9376989 1 1 1 1 1 3652495 N 2 N 0 L 1 1 1 1801576 2696297 4030638 3744882 1 2732150 7981327 4829334 1 1 1 1 6127193 L 1 1 1 1834863 3555658 3827020 3555663 1 4222067 7982388 4222067 1 1 1 1 6396731 N 0 L 1 1 1 1 3180119 3280397 3180119 1 4530145 9251158 4530145 1 1 1 1 3831009 L 1 1 1 1 3180119 3280397 3180119 1 4530145 9251158 4530145 1 1 1 1 3831009 N 0 N 1 N 2 N 0 N 1 N 2 L 0 0 0 0 1 5184626 1 224282 1 11983717 0 1 592590 1 592590 1 L 0 0 0 0 1 5184626 1 224282 1 11983717 0 1 592590 1 592590 1 N 2 L 0 0 0 0 1 4839129 1149193 100582 2396746 12882538 2396778 2396746 2097152 16 16 2097152 L 0 0 0 0 1 4839129 1149193 100582 2396746 12283351 2396746 2396746 2396745 16 299593 299593 N 1 N 2 L 0 0 0 0 1149184 4839123 1 100608 2396778 12882538 2396746 2396746 16 16 2097152 2097152 L 0 0 0 0 1149184 4839123 1 100608 2396746 12283351 2396746 2396746 299593 16 2396745 299593 L 0 0 0 0 1066650 4534676 1066650 18206 2696339 11983758 2696339 4194304 599186 16 599186 2396745 N 0 N 1 L 1 0 1 0 1 3926893 1 3604583 1 10322836 1 5718532 1034973 1 1034973 1 L 1 0 0 0 1 3911545 1 3700187 1 10484608 1 5994182 1271771 1 223185 1 N 1 L 0 0 1 0 517168 3763288 1 3662911 1 10646366 1 6269842 1 1 1316921 1 L 0 0 0 0 586615 3721842 1 3732343 2696339 10785386 2696339 6591082 1198373 16 1198373 16 N 2 N 0 N 1 N 2 L 1 0 0 1 1 4240188 2758402 1 1 10806967 4151077 1 919976 1 1 919976 L 1 0 0 0 1 4230357 2859740 1 2396746 11684165 5392709 2396746 2696338 16 16 599186 L 1 0 0 0 1 4036919 4152748 1 1 9916448 7623270 1 1387683 1 1 339097 N 1 N 2 L 0 0 0 0 747574 3993652 2844768 1 2396746 11684165 5392709 2396746 599186 16 16 2696338 L 0 0 0 0 747574 3993652 2844768 1 2396746 11084979 4793523 2396746 898779 16 16 898779 L 0 0 0 0 586615 3721841 3732343 1 2696339 10785386 8688234 4194304 1198373 16 16 2995931 N 0 L 1 0 0 0 1 2908699 3252037 3252039 2995932 10485792 6291488 6291488 3595118 16 16 16 L 1 0 0 0 1 2908699 3252037 3252039 2995932 9886606 5692302 5692302 1797559 16 16 16 N 1 N 2 N 0 N 1 N 2 L 0 0 1 1 2758402 4240187 1 1 4151077 10806967 1 1 1 1 919976 919976 L 0 0 1 0 2859736 4230355 1 1 5392709 11684165 2396746 2396746 16 16 2696338 599186 N 2 L 0 0 0 0 2844768 3993654 747574 1 5392709 11684165 2396746 2396746 16 16 599186 2696338 L 0 0 0 0 2844768 3993654 747574 1 4793523 11084979 2396746 2396746 16 16 898779 898779 N 1 L 0 0 1 0 4152748 4036916 1 1 7623279 9916441 1 1 1 1 1387681 339102 L 0 0 0 0 4199583 4068498 1 1 8688234 10785386 2696339 4194304 16 16 1198373 2995931 N 0 L 0 0 1 0 3252033 2908709 1 3252035 4194336 10485792 4493898 6291488 16 16 3295525 16 L 0 0 1 0 3252033 2908709 1 3252035 7789454 9886606 4493898 5692302 16 16 3595118 16 N 2 N 0 N 1 N 2 L 0 0 0 0 2523254 3450545 2523254 1 4793523 11084979 4793523 2396746 16 16 16 2995931 L 0 0 0 0 2523254 3450545 2523254 1 4194336 10485792 4194336 2396746 16 16 16 1198373 L 0 0 0 0 2363199 3179417 3411778 1 3894743 10186199 8089047 4194304 16 16 16 3295525 L 0 0 0 0 3252034 2908706 3252036 1 7789454 9886606 5692302 4493898 16 16 16 3595118 L 0 0 0 0 3145591 2671861 3145591 1078906 4793523 8987827 4793523 4793523 16 16 16 16 N 0 N 1 N 2 N 0 N 1 N 2 L 4793523 8987827 4793523 4793523 16 16 16 16 0 0 0 0 3145591 2671861 3145591 1078906 N 0 L 7789454 9886606 5692302 4493898 16 16 16 3595118 0 0 0 0 3252034 2908706 3252036 1 N 1 L 3894743 10186199 8089047 4194304 16 16 16 3295525 0 0 0 0 2363199 3179417 3411778 1 N 2 L 4194336 10485792 4194336 2396746 16 16 16 1198373 0 0 0 0 2523254 3450545 2523254 1 L 4793523 11084979 4793523 2396746 16 16 16 2995931 0 0 0 0 2523254 3450545 2523254 1 N 2 N 0 L 7789454 9886606 4493898 5692302 16 16 3595118 16 0 0 1 0 3252033 2908709 1 3252035 L 4194336 10485792 4493898 6291488 16 16 3295525 16 0 0 1 0 3252033 2908709 1 3252035 N 0 N 1 L 8688234 10785386 2696339 4194304 16 16 1198373 2995931 0 0 0 0 4199583 4068498 1 1 L 7623279 9916441 1 1 1 1 1387681 339102 0 0 1 0 4152748 4036916 1 1 N 1 N 2 L 4793523 11084979 2396746 2396746 16 16 898779 898779 0 0 0 0 2844768 3993654 747574 1 L 5392709 11684165 2396746 2396746 16 16 599186 2696338 0 0 0 0 2844768 3993654 747574 1 N 2 L 5392709 11684165 2396746 2396746 16 16 2696338 599186 0 0 1 0 2859736 4230355 1 1 L 4151077 10806967 1 1 1 1 919976 919976 0 0 1 1 2758402 4240187 1 1 N 1 N 2 N 0 L 2995932 9886606 5692302 5692302 1797559 16 16 16 1 0 0 0 1 2908699 3252037 3252039 L 2995932 10485792 6291488 6291488 3595118 16 16 16 1 0 0 0 1 2908699 3252037 3252039 N 0 N 1 L 2696339 10785386 8688234 4194304 1198373 16 16 2995931 0 0 0 0 586615 3721841 3732343 1 N 2 L 2396746 11084979 4793523 2396746 898779 16 16 898779 0 0 0 0 747574 3993652 2844768 1 L 2396746 11684165 5392709 2396746 599186 16 16 2696338 0 0 0 0 747574 3993652 2844768 1 N 1 L 1 9916448 7623270 1 1387683 1 1 339097 1 0 0 0 1 4036919 4152748 1 N 2 L 2396746 11684165 5392709 2396746 2696338 16 16 599186 1 0 0 0 1 4230357 2859740 1 L 1 10806967 4151077 1 919976 1 1 919976 1 0 0 1 1 4240188 2758402 1 N 2 N 0 N 1 L 2696339 10785386 2696339 6591082 1198373 16 1198373 16 0 0 0 0 586615 3721842 1 3732343 L 1 10646366 1 6269842 1 1 1316921 1 0 0 1 0 517168 3763288 1 3662911 N 1 L 1 10484608 1 5994182 1271771 1 223185 1 1 0 0 0 1 3911545 1 3700187 L 1 10322836 1 5718532 1034973 1 1034973 1 1 0 1 0 1 3926893 1 3604583 N 0 N 1 L 2696339 11983758 2696339 4194304 599186 16 599186 2396745 0 0 0 0 1066650 4534676 1066650 18206 N 2 L 2396746 12283351 2396746 2396746 299593 16 2396745 299593 0 0 0 0 1149184 4839123 1 100608 L 2396778 12882538 2396746 2396746 16 16 2097152 2097152 0 0 0 0 1149184 4839123 1 100608 N 1 N 2 L 2396746 12283351 2396746 2396746 2396745 16 299593 299593 0 0 0 0 1 4839129 1149193 100582 L 2396746 12882538 2396778 2396746 2097152 16 16 2097152 0 0 0 0 1 4839129 1149193 100582 N 2 L 1 11983717 0 1 592590 1 592590 1 0 0 0 0 1 5184626 1 224282 L 1 11983717 0 1 592590 1 592590 1 0 0 0 0 1 5184626 1 224282 N 0 N 1 N 2 N 0 L 4530145 9251158 4530145 1 1 1 1 3831009 1 1 1 1 3180119 3280397 3180119 1 L 4530145 9251158 4530145 1 1 1 1 3831009 1 1 1 1 3180119 3280397 3180119 1 N 0 L 4222067 7982388 4222067 1 1 1 1 6396731 1 1 1 1834863 3555658 3827020 3555663 1 L 2732150 7981327 4829334 1 1 1 1 6127193 1 1 1 1801576 2696297 4030638 3744882 1 N 2 N 0 N 1 L 6834540 9376989 1 1 1 1 1 3652495 1 1 1 1 4271012 4219967 1 1 L 6834540 9376989 1 1 1 1 1 3652495 1 1 1 1 4271012 4219967 1 1 N 1 L 3599751 10483449 1 1 1 1 1 3332091 1 1 1 1 2863746 4567445 1 1 L 3599751 10483449 1 1 1 1 1 3332091 1 1 1 1 2863746 4567445 1 1 N 0 L 5116032 8342716 1 1 1 1 1 5829496 1 1 1 2776421 4270812 4787807 76329 1 N 1 L 3514440 8849546 1 1 1 1 1 5702576 1 1 1 3101358 3397480 5040180 251728 1 L 3514440 8849546 1 1 1 1 1 5702576 1 1 1 3101358 3397480 5040180 251728 1 N 1 N 2 N 0 N 1 L 1 10161046 5442912 1 1 1 1 3481185 1 1 1 1 514145 4093097 3659881 1 L 1 10161046 5442912 1 1 1 1 3481185 1 1 1 1 514145 4093097 3659881 1 N 1 L 1 9837493 4891615 1 324597 1 1 3470307 1 1 1 1 1 4261670 3606597 1 L 1 9837493 4891615 1 324597 1 1 3470307 1 1 1 1 1 4261670 3606597 1 N 0 L 1 8515163 5329410 1 1 1 1 5896635 1 1 1 2451521 949727 4535417 4095464 1 L 1 8199743 4887932 1 1 1 1 5852433 1 1 1 3038389 1 4785074 4198722 1 N 2 N 0 N 1 L 464853 11451705 1 1 1 1 1 3032901 1 0 1 1 1160443 5183086 111828 1 L 464853 11451705 1 1 1 1 1 3032901 1 0 1 1 1160443 5183086 111828 1 N 1 L 1 11084945 1 1 1 1 1 3009704 1 1 1 1 1 5544275 251159 1 L 1 11084945 1 1 1 1 1 3009704 1 1 1 1 1 5544275 251159 1 N 0 L 309611 9866531 1 1 1 1 1 5458580 1 1 1 3751245 1650887 5544968 602328 1 L 1 9727274 1 1 1 1 1 5331204 1 1 1 4076110 777629 5797307 777629 1 N 2 N 0 N 1 N 2 N 0 L 4530144 9251159 1 4530144 1 1 3831010 1 1 1 1 1 3180120 3280395 1 3180120 L 4530144 9251159 1 4530144 1 1 3831010 1 1 1 1 1 3180120 3280395 1 3180120 N 0 N 1 L 6834524 9376967 1 1 1 1 3652516 1 1 1 1 1 4271051 4219994 1 1 L 6834524 9376967 1 1 1 1 3652516 1 1 1 1 1 4271051 4219994 1 1 N 1 L 3599748 10483451 1 1 1 1 3332092 1 1 1 1 1 2863771 4567372 1 1 L 3599748 10483451 1 1 1 1 3332092 1 1 1 1 1 2863771 4567372 1 1 N 2 N 0 L 4222074 7982395 1 4222074 1 1 6396732 1 1 1 1834865 1 3555657 3827048 1 3555657 L 2732155 7981322 1 4829337 1 1 6127191 1 1 1 1801578 1 2696296 4030639 1 3744882 N 0 L 5116032 8342716 1 1 1 1 5829496 1 1 1 2776422 1 4270811 4787808 1 76329 N 1 L 3514440 8849547 1 1 1 1 5702576 1 1 1 3101358 1 3397480 5040180 1 251729 L 3514440 8849547 1 1 1 1 5702576 1 1 1 3101358 1 3397480 5040180 1 251729 N 1 N 2 N 0 N 1 L 1 10161046 1 5442912 1 1 3481185 1 1 1 1 1 514145 4093097 1 3659881 L 1 10161046 1 5442912 1 1 3481185 1 1 1 1 1 514145 4093097 1 3659881 N 1 L 1 9837493 1 4891614 324597 1 3470308 1 1 1 1 1 1 4261669 1 3606598 L 1 9837493 1 4891614 324597 1 3470308 1 1 1 1 1 1 4261669 1 3606598 N 0 N 1 L 464853 11451705 1 1 1 1 3032901 1 1 1 1 1 1160442 5183086 1 111829 L 464853 11451705 1 1 1 1 3032901 1 1 1 1 1 1160442 5183086 1 111829 N 1 L 1 11084945 1 1 1 1 3009704 1 1 1 1 1 1 5544275 1 251159 L 1 10785363 1 1 1 1 3725536 1 1 1 1123314 1 1 5674016 1 408626 N 2 N 0 L 1 8515167 1 5329407 1 1 5896637 1 1 1 2451522 1 949727 4535418 1 4095464 L 1 8199743 1 4887933 1 1 5852433 1 1 1 3038389 1 1 4785074 1 4198722 N 0 L 309612 9866531 1 1 1 1 5458580 1 1 1 3751242 1 1650889 5544967 1 602328 L 1 9727287 1 1 1 1 5331210 1 1 1 4076111 1 777628 5797307 1 777628 N 0 N 1 N 2 N 0 N 1 L 5755852 8694036 1 1 1 1 2876974 2876974 1 1 1 1 4293939 4431108 1 1 L 5529899 8465562 1 1 1 1 3689424 2640852 1 1 683531 1 4359184 4598118 1 1 N 1 L 2497182 9836357 1 1 1 1 2644930 2644930 1 1 1 1 2766254 4913663 1 1 L 2221506 9674603 1 1 1 1 3456717 2408138 1 1 1291316 1 2894436 4993288 1 1 N 0 N 1 L 5913650 7034356 1 1 1 1 2058683 5310803 1 1 1 3536016 4947759 4656036 1 1 L 5913650 7034356 1 1 1 1 2058683 5310803 1 1 1 3536016 4947759 4656036 1 1 N 1 L 2711945 8057798 1 1 1 1 1822054 5125065 1 1 1 4199716 3308480 5234544 1 1 L 2711945 8057798 1 1 1 1 1822054 5125065 1 1 1 4199716 3308480 5234544 1 1 N 2 N 0 N 1 L 5913650 7034356 1 1 1 1 5310803 2058683 1 1 3536015 1 4947759 4656036 1 1 L 5913650 7034356 1 1 1 1 5310803 2058683 1 1 3536015 1 4947759 4656036 1 1 N 1 L 2711945 8057798 1 1 1 1 5125065 1822054 1 1 4199713 1 3308482 5234543 1 1 L 2711945 8057798 1 1 1 1 5125065 1822054 1 1 4199713 1 3308482 5234543 1 1 N 0 L 3515435 6750425 1 1 1 1 4647963 4647964 1 1 3575294 3575292 4509131 5420619 1 1 L 1910323 7264296 1 1 1 1 4542327 4542329 1 1 3786698 3786691 3689231 5712337 1 1 N 1 N 2 N 0 N 1 L 1 10485761 1 1 1 1 2420627 2420627 1 1 300868 300868 1119615 5511728 1 1 L 1 10049665 1 1 1 1 2995560 2224724 1 1 1388015 1 1226159 5636642 1 1 N 1 L 1 9886564 1 1 1 1 2395202 2395202 1 1 693522 693521 1 5852396 1 1 L 1 9886564 1 1 1 1 2395202 2395202 1 1 693522 693521 1 5852396 1 1 N 0 N 1 L 1 8838621 1 1 1 1 1597472 4922882 1 1 1 4872611 1652138 5832436 1 1 L 1 8838621 1 1 1 1 1597472 4922882 1 1 1 4872611 1652138 5832436 1 1 L 1 8269227 1 1 1 1 1562710 4743922 1 1 1 5545020 1 6428558 1 1 N 2 N 0 N 1 L 1 8838629 1 1 1 1 4922891 1597468 1 1 4872670 1 1652106 5832490 1 1 L 1 8838629 1 1 1 1 4922891 1597468 1 1 4872670 1 1652106 5832490 1 1 L 1 8269228 1 1 1 1 4743922 1562710 1 1 5545021 1 1 6428558 1 1 N 0 L 1 7641804 1 1 1 1 4329894 4329894 1 1 4209509 4209509 2049409 6295801 1 1 L 1 7361409 1 1 1 1 4257978 4257978 1 1 4420916 4420917 1229497 6587537 1 1 N 1 N 2 N 0 N 1 N 2 N 0 L 1 9251163 4530141 4530141 3831011 1 1 1 1 1 1 1 1 3280379 3180127 3180127 L 1 9251163 4530141 4530141 3831011 1 1 1 1 1 1 1 1 3280379 3180127 3180127 N 0 L 1 9999340 5167175 1 3489137 1 1 1 1 1 1 1 1 4244070 3699908 1 L 1 9837531 4891580 1 4203919 1 1 1 1 1 1 1 1 4443762 3788737 1 N 2 N 0 L 1 9999339 1 5167176 3489137 1 1 1 1 1 1 0 1 4244070 1 3699908 L 1 9837531 1 4891580 4203919 1 1 1 1 1 1 1 1 4443762 1 3788737 N 0 L 1 11384552 1 1 2934606 1 1 1 1 1 1 1 1 5457457 275280 275280 L 1 11084950 1 1 3668281 1 1 1 810219 1 1 1 1 5578710 385613 385613 N 1 N 2 N 0 L 1 7982316 4222096 4222096 6396706 1 1 1 1835012 1 1 1 1 3827061 3555649 3555649 L 1 7982316 4222096 4222096 6396706 1 1 1 1835012 1 1 1 1 3827061 3555649 3555649 N 0 L 1 8342719 5116031 1 5829497 1 1 1 2776424 1 1 1 1 4787809 4270810 76329 L 1 8342719 5116031 1 5829497 1 1 1 2776424 1 1 1 1 4787809 4270810 76329 N 2 N 0 L 1 8342719 1 5116030 5829497 1 1 1 2776424 1 1 1 1 4787809 76329 4270810 L 1 8342719 1 5116030 5829497 1 1 1 2776424 1 1 1 1 4787809 76329 4270810 N 0 L 1 9727209 1 1 5331173 1 1 1 4076142 1 1 1 1 5797341 777613 777613 L 1 9370273 1 1 5997582 1 1 1 5405297 1 1 1 1 5870181 908296 908296 N 0 N 1 N 2 N 0 L 1 9352226 4064632 1 2759929 1 1 2759929 1 1 1 1 1 4591245 3603388 1 N 1 L 1 9190490 3788948 1 3571715 1 1 2523137 1028959 1 1 1 1 4692534 3720789 1 L 1 9190490 3788948 1 3571715 1 1 2523137 1028959 1 1 1 1 4692534 3720789 1 N 0 L 1 7539383 4319324 1 1940813 1 1 5216827 1 1 1 3863432 1 4935738 4136624 1 N 1 L 1 7291895 4143475 1 2762011 1 1 4921925 1 1 1 4157654 1 5063798 4191392 1 L 1 7291895 4143475 1 2762011 1 1 4921925 1 1 1 4157654 1 5063798 4191392 1 N 2 N 0 L 1 10186168 1 1 2370374 1 1 2370374 476717 1 1 476717 1 5806628 298416 1 N 1 L 1 10049666 1 1 2995562 1 1 2224722 1388012 1 1 1 1 5636642 1226159 1 L 1 9725750 1 1 2851607 1 1 2184246 1600503 1 1 1 1 5935129 402341 1 N 0 L 1 8547133 1 1 1553377 1 1 4805864 1 1 1 5209061 1 6131471 824059 1 N 1 L 1 8210784 1 1 2381903 1 1 4507298 124946 1 1 5442286 1 6265402 892233 1 L 1 8210784 1 1 2381903 1 1 4507298 124946 1 1 5442286 1 6265402 892233 1 N 1 N 2 N 0 N 1 L 1 7786842 4495193 1 4463132 1 1 2168201 2531485 1 1 1 1 4851709 3995130 1 L 1 8305284 2887797 1 4371388 1 1 2049432 2867959 1 1 1 1 5150969 3167337 1 N 1 L 1 7291894 4143475 1 5970501 1 1 1713435 5196034 1 1 1 1 5022450 4280713 1 L 1 7291894 4143475 1 5970501 1 1 1713435 5196034 1 1 1 1 5022450 4280713 1 N 0 L 1 6750419 3515438 1 4647961 1 1 4647964 3575292 1 1 3575283 1 5420606 4509141 1 L 1 6750419 3515438 1 4647961 1 1 4647964 3575292 1 1 3575283 1 5420606 4509141 1 N 2 N 0 N 1 L 1 9175530 1 1 4175271 1 1 1819870 3541004 1 1 1 1 5749884 1512046 1 L 1 8883483 1 1 4055859 1 1 1773429 3877553 1 1 1 1 6049477 684562 1 N 1 L 1 8210837 1 1 5555881 1 1 1333290 6541378 1 1 1 1 6217048 967057 1 L 1 8210837 1 1 5555881 1 1 1333290 6541378 1 1 1 1 6217048 967057 1 N 0 N 1 L 1 7538190 1 1 4038871 1 1 3910180 3339783 1 1 4405381 1 6448914 1129764 1 L 1 7538190 1 1 4038871 1 1 3910180 3339783 1 1 4405381 1 6448914 1129764 1 L 1 7361404 1 1 4257979 1 1 4257979 4420917 1 1 4420917 1 6587537 1229497 1 N 2 N 0 N 1 N 2 N 0 L 1 9352227 1 4064631 2759929 1 2759929 1 1 1 1 1 1 4591244 1 3603389 N 1 L 1 9190490 1 3788947 3571715 1 2523137 1 1028959 1 1 1 1 4692535 1 3720789 L 1 9190490 1 3788947 3571715 1 2523137 1 1028959 1 1 1 1 4692535 1 3720789 N 0 L 1 10186167 1 1 2370375 1 2370375 1 476717 1 476717 1 1 5806628 1 298416 N 1 L 1 9725749 1 1 2851607 1 2184247 1 1600502 1 1 1 1 5935129 1 402341 L 1 9332424 1 1 2676234 1 2676234 1 1173631 1 1173630 1 1 6032686 1 518667 N 2 N 0 L 1 7539383 1 4319324 1940813 1 5216827 1 1 1 3863433 1 1 4935739 1 4136624 N 1 L 1 7291895 1 4143475 2762011 1 4921925 1 1 1 4157654 1 1 5063798 1 4191392 L 1 7291895 1 4143475 2762011 1 4921925 1 1 1 4157654 1 1 5063798 1 4191392 N 0 L 1 8547133 1 1 1553377 1 4805864 1 1 1 5209061 1 1 6131471 1 824059 N 1 L 1 8210808 1 1 2381885 1 4507301 1 125010 1 5442239 1 1 6265404 1 892236 L 1 8210808 1 1 2381885 1 4507301 1 125010 1 5442239 1 1 6265404 1 892236 N 1 N 2 N 0 N 1 L 1 7786843 1 4495193 4463132 1 2168200 1 2531486 1 1 1 1 4851710 1 3995130 L 1 7786843 1 4495193 4463132 1 2168200 1 2531486 1 1 1 1 4851710 1 3995130 N 1 L 1 7291893 1 4143475 5970501 1 1713435 1 5196035 1 1 1 1 5022450 1 4280713 L 1 7291893 1 4143475 5970501 1 1713435 1 5196035 1 1 1 1 5022450 1 4280713 N 0 N 1 L 1 8883480 1 1 4055863 1 1773432 1 3877603 1 1 1 1 6049478 1 684557 L 1 8547147 1 1 3757301 1 2601945 1 3863502 1 614769 1 1 6173644 1 773476 N 1 L 1 8210840 1 1 5555881 1 1333289 1 6541378 1 1 1 1 6217048 1 967057 L 1 8210840 1 1 5555881 1 1333289 1 6541378 1 1 1 1 6217048 1 967057 N 2 N 0 L 1 6750423 1 3515435 4647962 1 4647964 1 3575294 1 3575287 1 1 5420613 1 4509136 L 1 6750423 1 3515435 4647962 1 4647964 1 3575294 1 3575287 1 1 5420613 1 4509136 N 0 N 1 L 1 7538190 1 1 4038871 1 3910180 1 3339783 1 4405381 1 1 6448914 1 1129764 L 1 7538190 1 1 4038871 1 3910180 1 3339783 1 4405381 1 1 6448914 1 1129764 L 1 7361403 1 1 4257979 1 4257979 1 4420917 1 4420916 1 1 6587537 1 1229497 N 0 N 1 N 2 N 0 L 1 8987795 1 1 2030267 1 2030267 2030267 1004889 1 1004889 1004889 1 6015721 1 1 N 1 L 1 8373756 1 1 1992206 1 1914040 1914040 1722427 1 634562 634562 1 6131582 1 1 L 1 8171169 1 1 2264863 1 2264863 1747380 1836547 1 1836548 260604 1 6277109 1 1 N 0 N 1 L 1 7709170 1 1 516282 1 1564894 4602973 1 1 1 6051650 1 6352855 1 1 L 1 7709170 1 1 516282 1 1564894 4602973 1 1 1 6051650 1 6352855 1 1 N 1 L 1 7059382 1 1 2262844 1 1214268 4098256 973420 1 1 6142337 1 6564259 1 1 L 1 7059382 1 1 2262844 1 1214268 4098256 973420 1 1 6142337 1 6564259 1 1 N 2 N 0 N 1 L 1 7709170 1 1 516282 1 4602972 1564894 1 1 6051652 1 1 6352855 1 1 L 1 7709170 1 1 516282 1 4602972 1564894 1 1 6051652 1 1 6352855 1 1 N 1 L 1 7059382 1 1 2262844 1 4098256 1214268 973418 1 6142335 1 1 6564258 1 1 L 1 7059382 1 1 2262844 1 4098256 1214268 973418 1 6142335 1 1 6564258 1 1 N 0 L 1 6280403 1 1 698703 1 4134301 4134301 1 1 5200826 5200825 1 6955400 1 1 L 1 6280403 1 1 698703 1 4134301 4134301 1 1 5200826 5200825 1 6955400 1 1 N 1 N 2 N 0 N 1 L 1 7709232 1 1 3554449 1 1564850 1564850 5000712 1 1 1 1 6343818 1 1 L 1 7384296 1 1 3302054 1 2438140 1389564 4557656 1 1466123 1 1 6454364 1 1 N 1 L 1 7059364 1 1 5146816 1 1214277 1214277 7673357 1 1 1 1 6547313 1 1 L 1 7059364 1 1 5146816 1 1214277 1214277 7673357 1 1 1 1 6547313 1 1 N 0 L 1 6280404 1 1 4134300 1 698703 4134301 5200817 1 1 5200814 1 6955396 1 1 L 1 6280404 1 1 4134300 1 698703 4134301 5200817 1 1 5200814 1 6955396 1 1 N 2 N 0 L 1 6280404 1 1 4134300 1 4134301 698703 5200818 1 5200816 1 1 6955397 1 1 L 1 6280404 1 1 4134300 1 4134301 698703 5200818 1 5200816 1 1 6955397 1 1 N 0 L 1 5096606 1 1 3594089 1 3594089 3594089 4541921 1 4541921 4541920 1 7412805 1 1 L 1 5096606 1 1 3594089 1 3594089 3594089 4541921 1 4541921 4541920 1 7412805 1 1 N 0 N 1 N 2 N 0 N 1 N 2 N 0 L 4541921 4541921 1 4541920 1 1 7412805 1 1 1 5096606 1 3594089 3594089 1 3594089 L 4541921 4541921 1 4541920 1 1 7412805 1 1 1 5096606 1 3594089 3594089 1 3594089 N 0 L 5200820 5200820 1 1 1 1 6955398 1 1 1 6280404 1 4134301 4134301 1 698703 L 5200820 5200820 1 1 1 1 6955398 1 1 1 6280404 1 4134301 4134301 1 698703 N 2 N 0 L 5200818 1 1 5200817 1 1 6955397 1 1 1 6280403 1 4134301 698703 1 4134301 L 5200818 1 1 5200817 1 1 6955397 1 1 1 6280403 1 4134301 698703 1 4134301 N 0 N 1 L 7673361 1 1 1 1 1 6547315 1 1 1 7059356 1 5146809 1214281 1 1214282 L 7673361 1 1 1 1 1 6547315 1 1 1 7059356 1 5146809 1214281 1 1214282 N 1 L 4557642 1466122 1 1 1 1 6454359 1 1 1 7384296 1 3302054 2438140 1 1389564 L 5000712 1 1 1 1 1 6343818 1 1 1 7709232 1 3554449 1564849 1 1564849 N 1 N 2 N 0 L 1 5200822 1 5200822 1 1 6955399 1 1 1 6280403 1 698703 4134301 1 4134301 L 1 5200822 1 5200822 1 1 6955399 1 1 1 6280403 1 698703 4134301 1 4134301 N 0 N 1 L 973406 6142327 1 1 1 1 6564254 1 1 1 7059382 1 2262844 4098256 1 1214268 L 973406 6142327 1 1 1 1 6564254 1 1 1 7059382 1 2262844 4098256 1 1214268 N 1 L 1 6051641 1 1 1 1 6352851 1 1 1 7709199 1 516284 4602996 1 1564871 L 1 6051641 1 1 1 1 6352851 1 1 1 7709199 1 516284 4602996 1 1564871 N 2 N 0 N 1 L 973412 1 1 6142331 1 1 6564256 1 1 1 7059382 1 2262844 1214268 1 4098256 L 973412 1 1 6142331 1 1 6564256 1 1 1 7059382 1 2262844 1214268 1 4098256 N 1 L 1 1 1 6051642 1 1 6352851 1 1 1 7709199 1 516284 1564871 1 4602996 L 1 1 1 6051642 1 1 6352851 1 1 1 7709199 1 516284 1564871 1 4602996 N 0 N 1 L 1836547 1836548 1 260604 1 1 6277109 1 1 1 8171169 1 2264863 2264863 1 1747380 L 1722426 634562 1 634562 1 1 6131582 1 1 1 8373756 1 1992207 1914040 1 1914040 L 1004898 1004898 1 1004898 1 1 6015714 1 1 1 8987797 1 2030264 2030265 1 2030265 N 0 N 1 N 2 N 0 L 4420919 4420915 1 1 1 1 6587537 1229497 1 1 7361398 1 4257977 4257978 1 1 N 1 L 3339783 4405381 1 1 1 1 6448914 1129764 1 1 7538190 1 4038871 3910180 1 1 L 3339783 4405381 1 1 1 1 6448914 1129764 1 1 7538190 1 4038871 3910180 1 1 N 0 L 3575361 3575359 1 1 1 1 5420778 4508997 1 1 6750318 3515499 4647950 4647950 1 1 L 3575361 3575359 1 1 1 1 5420778 4508997 1 1 6750318 3515499 4647950 4647950 1 1 N 2 N 0 N 1 L 6541378 1 1 1 1 1 6217048 967057 1 1 8210844 1 5555882 1333287 1 1 L 6541378 1 1 1 1 1 6217048 967057 1 1 8210844 1 5555882 1333287 1 1 N 1 L 3863503 614780 1 1 1 1 6173646 773474 1 1 8547149 1 3757302 2601944 1 1 L 3877630 1 1 1 1 1 6049477 684554 1 1 8883446 1 4055849 1773456 1 1 N 0 N 1 L 5196035 1 1 1 1 1 5022451 4280713 1 1 7291893 4143475 5970501 1713435 1 1 L 5196035 1 1 1 1 1 5022451 4280713 1 1 7291893 4143475 5970501 1713435 1 1 N 1 L 2531487 1 1 1 1 1 4851710 3995130 1 1 7786844 4495192 4463133 2168200 1 1 L 2531487 1 1 1 1 1 4851710 3995130 1 1 7786844 4495192 4463133 2168200 1 1 N 1 N 2 N 0 N 1 L 125007 5442241 1 1 1 1 6265404 892236 1 1 8210809 1 2381884 4507302 1 1 L 125007 5442241 1 1 1 1 6265404 892236 1 1 8210809 1 2381884 4507302 1 1 L 1 5209060 1 1 1 1 6131471 824059 1 1 8547133 1 1553377 4805864 1 1 N 0 N 1 L 1 4157656 1 1 1 1 5063798 4191392 1 1 7291895 4143475 2762011 4921925 1 1 L 1 4157656 1 1 1 1 5063798 4191392 1 1 7291895 4143475 2762011 4921925 1 1 L 1 3863434 1 1 1 1 4935740 4136623 1 1 7539383 4319324 1940813 5216827 1 1 N 2 N 0 N 1 L 1173672 1173671 1 1 1 1 6032692 518665 1 1 9332418 1 2676222 2676222 1 1 L 1600503 1 1 1 1 1 5935130 402340 1 1 9725748 1 2851606 2184247 1 1 L 476713 476713 1 1 1 1 5806629 298415 1 1 10186171 1 2370360 2370360 1 1 N 0 N 1 L 1028958 1 1 1 1 1 4692537 3720787 1 1 9190493 3788944 3571716 2523137 1 1 L 1028958 1 1 1 1 1 4692537 3720787 1 1 9190493 3788944 3571716 2523137 1 1 L 1 1 1 1 1 1 4591243 3603390 1 1 9352227 4064630 2759929 2759929 1 1 N 2 N 0 N 1 N 2 N 0 L 4420919 1 1 4420914 1 1229497 6587537 1 1 1 7361402 1 4257976 1 1 4257977 N 1 L 3339784 1 1 4405381 1 1129764 6448914 1 1 1 7538190 1 4038872 1 1 3910180 L 3339784 1 1 4405381 1 1129764 6448914 1 1 1 7538190 1 4038872 1 1 3910180 N 0 N 1 L 6541378 1 1 1 1 967057 6217048 1 1 1 8210836 1 5555881 1 1 1333291 L 6541378 1 1 1 1 967057 6217048 1 1 1 8210836 1 5555881 1 1 1333291 N 1 L 3877546 1 1 1 1 684563 6049476 1 1 1 8883484 1 4055859 1 1 1773428 L 3541026 1 1 1 1 1512036 5749893 1 1 1 9175530 1 4175271 1 1 1819870 N 2 N 0 L 3575375 1 1 3575366 1 4508977 5420803 1 1 3515513 6750300 1 4647946 1 1 4647948 L 3575375 1 1 3575366 1 4508977 5420803 1 1 3515513 6750300 1 4647946 1 1 4647948 N 0 N 1 L 5196034 1 1 1 1 4280713 5022450 1 1 4143475 7291894 1 5970501 1 1 1713435 L 5196034 1 1 1 1 4280713 5022450 1 1 4143475 7291894 1 5970501 1 1 1713435 N 1 L 2867960 1 1 1 1 3167337 5150970 1 1 2887797 8305284 1 4371388 1 1 2049432 L 2531484 1 1 1 1 3995131 4851709 1 1 4495193 7786842 1 4463132 1 1 2168201 N 1 N 2 N 0 N 1 L 125005 1 1 5442244 1 892236 6265403 1 1 1 8210810 1 2381883 1 1 4507302 L 125005 1 1 5442244 1 892236 6265403 1 1 1 8210810 1 2381883 1 1 4507302 L 1 1 1 5209061 1 824059 6131471 1 1 1 8547133 1 1553377 1 1 4805864 N 0 N 1 L 1600508 1 1 1 1 402339 5935130 1 1 1 9725749 1 2851605 1 1 2184247 L 1388011 1 1 1 1 1226159 5636642 1 1 1 10049667 1 2995562 1 1 2224721 L 476708 1 1 476707 1 298412 5806630 1 1 1 10186168 1 2370372 1 1 2370372 N 2 N 0 N 1 L 1 1 1 4157655 1 4191392 5063798 1 1 4143475 7291895 1 2762011 1 1 4921925 L 1 1 1 4157655 1 4191392 5063798 1 1 4143475 7291895 1 2762011 1 1 4921925 L 1 1 1 3863432 1 4136624 4935738 1 1 4319324 7539383 1 1940813 1 1 5216827 N 0 N 1 L 1028959 1 1 1 1 3720790 4692533 1 1 3788948 9190490 1 3571715 1 1 2523137 L 1028959 1 1 1 1 3720790 4692533 1 1 3788948 9190490 1 3571715 1 1 2523137 L 1 1 1 1 1 3603389 4591245 1 1 4064631 9352227 1 2759929 1 1 2759929 N 0 N 1 N 2 N 0 L 5405298 1 1 1 1 908296 5870182 908296 1 1 9370307 1 5997598 1 1 1 L 4076139 1 1 1 1 777614 5797338 777614 1 1 9727190 1 5331164 1 1 1 N 0 L 2776423 1 1 1 1 76328 4787809 4270811 1 1 8342719 5116030 5829497 1 1 1 L 2776423 1 1 1 1 76328 4787809 4270811 1 1 8342719 5116030 5829497 1 1 1 N 2 N 0 L 2776424 1 1 1 1 4270810 4787810 76329 1 5116030 8342719 1 5829497 1 1 1 L 2776424 1 1 1 1 4270810 4787810 76329 1 5116030 8342719 1 5829497 1 1 1 N 0 L 1835010 1 1 1 1 3555649 3827062 3555649 1 4222096 7982316 4222095 6396706 1 1 1 L 1835010 1 1 1 1 3555649 3827062 3555649 1 4222096 7982316 4222095 6396706 1 1 1 N 1 N 2 N 0 L 810218 1 1 1 1 385613 5578710 385613 1 1 11084949 1 3668282 1 1 1 L 1 1 1 1 1 275280 5457456 275280 1 1 11384553 1 2934607 1 1 1 N 0 L 1 1 1 1 1 1 4443762 3788738 1 1 9837531 4891580 4203919 1 1 1 L 1 1 0 0 1 1 4244069 3699909 1 1 9999338 5167176 3489137 1 1 1 N 2 N 0 L 1 1 1 1 1 3788737 4443762 1 1 4891580 9837531 1 4203919 1 1 1 L 1 1 0 1 1 3699909 4244070 1 1 5167175 9999339 1 3489137 1 1 1 N 0 L 1 1 1 1 1 3180128 3280376 3180128 1 4530140 9251164 4530140 3831011 1 1 1 L 1 1 1 1 1 3180128 3280376 3180128 1 4530140 9251164 4530140 3831011 1 1 1 N 1 N 2 N 0 N 1 N 2 N 0 L 1 4420918 1 4420916 1229497 1 6587537 1 1 1 7361405 1 1 4257976 1 4257977 L 1 4209508 1 4209508 2049410 1 6295800 1 1 1 7641806 1 1 4329892 1 4329892 N 0 L 1 5544920 1 1 1 1 6428564 1 1 1 8269225 1 1 4743921 1 1562712 N 1 L 1 4872696 1 1 1652092 1 5832528 1 1 1 8838637 1 1 4922891 1 1597464 L 1 4872696 1 1 1652092 1 5832528 1 1 1 8838637 1 1 4922891 1 1597464 N 2 N 0 L 1 1 1 5545148 1 1 6428549 1 1 1 8269226 1 1 1562711 1 4743922 N 1 L 1 1 1 4872755 1652060 1 5832626 1 1 1 8838643 1 1 1597460 1 4922887 L 1 1 1 4872755 1652060 1 5832626 1 1 1 8838643 1 1 1597460 1 4922887 N 0 N 1 L 1 693516 1 693511 1 1 5852399 1 1 1 9886589 1 1 2395087 1 2395087 L 1 693516 1 693511 1 1 5852399 1 1 1 9886589 1 1 2395087 1 2395087 N 1 L 1 1388015 1 1 1226159 1 5636642 1 1 1 10049666 1 1 2995560 1 2224724 L 1 300868 1 300868 1119615 1 5511728 1 1 1 10485761 1 1 2420627 1 2420627 N 1 N 2 N 0 L 1 3786706 1 3786691 3689223 1 5712352 1 1910324 1 7264293 1 1 4542325 1 4542328 L 1 3575298 1 3575296 4509123 1 5420628 1 3515431 1 6750429 1 1 4647964 1 4647964 N 0 N 1 L 1 4199719 1 1 3308478 1 5234546 1 2711945 1 8057798 1 1 5125065 1 1822054 L 1 4199719 1 1 3308478 1 5234546 1 2711945 1 8057798 1 1 5125065 1 1822054 N 1 L 1 3536061 1 1 4947757 1 4656035 1 5913658 1 7034343 1 1 5310795 1 2058688 L 1 3536061 1 1 4947757 1 4656035 1 5913658 1 7034343 1 1 5310795 1 2058688 N 2 N 0 N 1 L 1 1 1 4199729 3308472 1 5234551 1 2711945 1 8057798 1 1 1822053 1 5125065 L 1 1 1 4199729 3308472 1 5234551 1 2711945 1 8057798 1 1 1822053 1 5125065 N 1 L 1 1 1 3536064 4947755 1 4656036 1 5913663 1 7034338 1 1 2058688 1 5310794 L 1 1 1 3536064 4947755 1 4656036 1 5913663 1 7034338 1 1 2058688 1 5310794 N 0 N 1 L 1 1291321 1 1 2894440 1 4993284 1 2221510 1 9674600 1 1 3456716 1 2408138 L 1 1 1 1 2766257 1 4913662 1 2497180 1 9836357 1 1 2644930 1 2644930 N 1 L 1 683530 1 1 4359179 1 4598123 1 5529857 1 8465563 1 1 3689453 1 2640877 L 1 1 1 1 4293982 1 4431067 1 5755969 1 8693911 1 1 2876967 1 2876967 N 0 N 1 N 2 N 0 L 1 4076108 1 1 777628 1 5797307 777628 1 1 9727227 1 1 5331183 1 1 L 1 3751240 1 1 1650891 1 5544966 602328 309612 1 9866531 1 1 5458580 1 1 N 0 L 1 3038390 1 1 1 1 4785075 4198721 1 1 8199743 4887932 1 5852434 1 1 L 1 2451524 1 1 949726 1 4535419 4095463 1 1 8515175 5329403 1 5896640 1 1 N 2 N 0 N 1 L 1 1123291 1 1 1 1 5674018 408626 1 1 10785442 1 1 3725607 1 1 L 1 1 1 1 1 1 5544269 251148 1 1 11084945 1 1 3009704 1 1 N 1 L 1 1 1 1 1160417 1 5183081 111833 464857 1 11451705 1 1 3032898 1 1 L 1 1 1 1 1160417 1 5183081 111833 464857 1 11451705 1 1 3032898 1 1 N 0 N 1 L 1 1 1 1 1 1 4261664 3606602 1 1 9837494 4891606 324594 3470314 1 1 L 1 1 1 1 1 1 4261664 3606602 1 1 9837494 4891606 324594 3470314 1 1 N 1 L 1 1 1 1 514145 1 4093096 3659882 1 1 10161046 5442912 1 3481185 1 1 L 1 1 1 1 514145 1 4093096 3659882 1 1 10161046 5442912 1 3481185 1 1 N 1 N 2 N 0 N 1 L 1 3101359 1 1 3397480 1 5040180 251729 3514440 1 8849547 1 1 5702576 1 1 L 1 3101359 1 1 3397480 1 5040180 251729 3514440 1 8849547 1 1 5702576 1 1 L 1 2776423 1 1 4270811 1 4787808 76329 5116031 1 8342718 1 1 5829497 1 1 N 0 L 1 1801580 1 1 2696297 1 4030639 3744882 2732162 1 7981315 4829343 1 6127188 1 1 L 1 1834881 1 1 3555669 1 3827024 3555669 4222074 1 7982385 4222073 1 6396729 1 1 N 2 N 0 N 1 L 1 1 1 1 2863822 1 4567225 1 3599735 1 10483455 1 1 3332097 1 1 L 1 1 1 1 2863822 1 4567225 1 3599735 1 10483455 1 1 3332097 1 1 N 1 L 1 1 1 1 4270987 1 4219951 1 6834532 1 9376997 1 1 3652496 1 1 L 1 1 1 1 4270987 1 4219951 1 6834532 1 9376997 1 1 3652496 1 1 N 0 L 1 1 1 1 3180124 1 3280385 3180124 4530142 1 9251162 4530142 1 3831011 1 1 L 1 1 1 1 3180124 1 3280385 3180124 4530142 1 9251162 4530142 1 3831011 1 1 N 2 N 0 N 1 N 2 N 0 L 1 1 1 4076109 777629 777629 5797306 1 1 1 9727276 1 1 1 1 5331205 L 1 1 1 3751246 1650886 602328 5544968 1 309611 1 9866531 1 1 1 1 5458580 N 0 N 1 L 1 1 1 1 1 251150 5544272 1 1 1 11084941 0 1 1 1 3009722 L 1 1 1 1 1 251150 5544272 1 1 1 11084941 0 1 1 1 3009722 N 1 L 1 1 1 1 1160416 111836 5183081 1 464857 1 11451705 1 1 1 1 3032898 L 1 1 1 1 1160416 111836 5183081 1 464857 1 11451705 1 1 1 1 3032898 N 2 N 0 L 1 1 1 3038389 1 4198722 4785074 1 1 4887932 8199745 1 1 1 1 5852434 L 1 1 1 2451521 949727 4095464 4535417 1 1 5329410 8515163 1 1 1 1 5896635 N 0 N 1 L 1 1 1 1 1 3606599 4261668 1 1 4891613 9837493 1 324597 1 1 3470308 L 1 1 1 1 1 3606599 4261668 1 1 4891613 9837493 1 324597 1 1 3470308 N 1 L 1 1 1 1 514145 3659882 4093096 1 1 5442912 10161046 1 1 1 1 3481185 L 1 1 1 1 514145 3659882 4093096 1 1 5442912 10161046 1 1 1 1 3481185 N 1 N 2 N 0 N 1 L 1 1 1 3101358 3397480 251728 5040180 1 3514440 1 8849545 1 1 1 1 5702576 L 1 1 1 3101358 3397480 251728 5040180 1 3514440 1 8849545 1 1 1 1 5702576 L 1 1 1 2776420 4270813 76327 4787807 1 5116032 1 8342716 1 1 1 1 5829496 N 0 N 1 L 1 1 1 1 2863831 1 4567226 1 3599738 1 10483454 1 1 1 1 3332096 L 1 1 1 1 2863831 1 4567226 1 3599738 1 10483454 1 1 1 1 3332096 N 1 L 1 1 1 1 4271081 1 4220019 1 6834506 1 9376960 1 1 1 1 3652529 L 1 1 1 1 4271081 1 4220019 1 6834506 1 9376960 1 1 1 1 3652529 N 2 N 0 L 1 1 1 1801577 2696296 3744882 4030639 1 2732151 4829335 7981326 1 1 1 1 6127193 L 1 1 1 1834909 3555622 3555620 3827101 1 4222085 4222085 7982375 1 1 1 1 6396724 N 0 L 1 1 1 1 3180120 3180120 3280394 1 4530145 4530144 9251158 1 1 1 1 3831010 L 1 1 1 1 3180120 3180120 3280394 1 4530145 4530144 9251158 1 1 1 1 3831010 N 0 N 1 N 2 N 0 N 1 N 2 L 0 0 0 0 1 1 5184614 224304 0 0 11983725 1 592593 592593 1 1 L 0 0 0 0 1 1 5184614 224304 0 0 11983725 1 592593 592593 1 1 N 2 L 0 0 0 0 1 1149215 4839088 100621 2396746 2396778 12882538 2396746 2097152 16 16 2097152 L 0 0 0 0 1 1149215 4839088 100621 2396746 2396746 12283351 2396746 2396745 299593 16 299593 N 1 N 2 L 0 0 0 0 1149224 1 4839095 100598 2396778 2396746 12882538 2396746 16 2097152 16 2097152 L 0 0 0 0 1149224 1 4839095 100598 2396746 2396746 12283351 2396746 299593 2396745 16 299593 N 2 L 0 0 0 0 1066676 1066676 4534696 18117 2396746 2396746 12283351 2396746 299593 299593 16 2396745 L 0 0 0 0 1066676 1066676 4534696 18117 2396746 2396746 11684165 2396746 599186 599186 16 599186 N 0 N 1 L 1 1 0 0 1 1 3926931 3604563 1 1 10322844 5718525 1034973 1034973 1 1 L 1 0 0 0 1 1 3911543 3700188 1 1 10484610 5994180 1271772 223183 1 1 N 1 L 0 1 0 0 517166 1 3763325 3662897 1 1 10646363 6269845 1 1316920 1 1 L 0 0 0 0 586615 1 3721841 3732344 2696339 2696339 10785386 6591082 1198373 1198373 16 16 N 2 N 0 N 1 N 2 L 1 0 0 1 1 2758402 4240190 1 1 4151077 10806967 1 919976 1 1 919976 L 1 0 0 0 1 2859711 4230362 1 2396746 5392709 11684165 2396746 2696338 16 16 599186 L 1 0 0 0 1 4152755 4036925 1 1 7623270 9916450 1 1387682 1 1 339099 N 1 N 2 L 0 0 0 0 747589 2844829 3993606 1 2396746 5392709 11684165 2396746 599186 16 16 2696338 L 0 0 0 0 747589 2844829 3993606 1 2396746 4793523 11084979 2396746 898779 16 16 898779 L 0 0 0 0 586615 3732344 3721841 1 2696339 8688234 10785386 4194304 1198373 16 16 2995931 N 0 L 1 0 0 0 1 3252034 2908704 3252037 2995932 6291488 10485792 6291488 3595118 16 16 16 L 1 0 0 0 1 3252034 2908704 3252037 2995932 5692302 9886606 5692302 1797559 16 16 16 N 1 N 2 N 0 N 1 N 2 L 0 1 0 1 2758402 1 4240189 1 4151077 1 10806967 1 1 919976 1 919976 L 0 1 0 0 2859720 1 4230362 1 5392709 2396746 11684165 2396746 16 2696338 16 599186 N 2 L 0 0 0 0 2844829 747589 3993607 1 5392709 2396746 11684165 2396746 16 599186 16 2696338 L 0 0 0 0 2844829 747589 3993607 1 4793523 2396746 11084979 2396746 16 898779 16 898779 N 1 L 0 1 0 0 4152752 1 4036922 1 7623271 1 9916448 1 1 1387683 1 339099 L 0 0 0 0 4199549 1 4068473 1 8688234 2696339 10785386 4194304 16 1198373 16 2995931 N 0 L 0 1 0 0 3252033 1 2908709 3252036 4194336 4493898 10485792 6291488 16 3295525 16 16 L 0 1 0 0 3252033 1 2908709 3252036 7789454 4493898 9886606 5692302 16 3595118 16 16 N 2 N 0 L 0 0 0 0 3252036 3252038 2908701 1 4194336 6291488 10485792 4493898 16 16 16 3295525 L 0 0 0 0 3252036 3252038 2908701 1 7789454 5692302 9886606 4493898 16 16 16 3595118 L 0 0 0 0 3145591 3145591 2671861 1078906 4793523 4793523 8987827 4793523 16 16 16 16 N 0 N 1 N 2 N 0 N 1 N 2 L 4793523 4793523 8987827 4793523 16 16 16 16 0 0 0 0 3145591 3145591 2671861 1078906 N 0 L 7789454 5692302 9886606 4493898 16 16 16 3595118 0 0 0 0 3252036 3252038 2908701 1 L 4194336 6291488 10485792 4493898 16 16 16 3295525 0 0 0 0 3252036 3252038 2908701 1 N 2 N 0 L 7789454 4493898 9886606 5692302 16 3595118 16 16 0 1 0 0 3252033 1 2908709 3252036 L 4194336 4493898 10485792 6291488 16 3295525 16 16 0 1 0 0 3252033 1 2908709 3252036 N 0 N 1 L 8688234 2696339 10785386 4194304 16 1198373 16 2995931 0 0 0 0 4199549 1 4068473 1 L 7623271 1 9916448 1 1 1387683 1 339099 0 1 0 0 4152752 1 4036922 1 N 1 N 2 L 4793523 2396746 11084979 2396746 16 898779 16 898779 0 0 0 0 2844829 747589 3993607 1 L 5392709 2396746 11684165 2396746 16 599186 16 2696338 0 0 0 0 2844829 747589 3993607 1 N 2 L 5392709 2396746 11684165 2396746 16 2696338 16 599186 0 1 0 0 2859720 1 4230362 1 L 4151077 1 10806967 1 1 919976 1 919976 0 1 0 1 2758402 1 4240189 1 N 1 N 2 N 0 L 2995932 5692302 9886606 5692302 1797559 16 16 16 1 0 0 0 1 3252034 2908704 3252037 L 2995932 6291488 10485792 6291488 3595118 16 16 16 1 0 0 0 1 3252034 2908704 3252037 N 0 N 1 L 2696339 8688234 10785386 4194304 1198373 16 16 2995931 0 0 0 0 586615 3732344 3721841 1 N 2 L 2396746 4793523 11084979 2396746 898779 16 16 898779 0 0 0 0 747589 2844829 3993606 1 L 2396746 5392709 11684165 2396746 599186 16 16 2696338 0 0 0 0 747589 2844829 3993606 1 N 1 L 1 7623270 9916450 1 1387682 1 1 339099 1 0 0 0 1 4152755 4036925 1 N 2 L 2396746 5392709 11684165 2396746 2696338 16 16 599186 1 0 0 0 1 2859711 4230362 1 L 1 4151077 10806967 1 919976 1 1 919976 1 0 0 1 1 2758402 4240190 1 N 2 N 0 N 1 L 2696339 2696339 10785386 6591082 1198373 1198373 16 16 0 0 0 0 586615 1 3721841 3732344 L 1 1 10646363 6269845 1 1316920 1 1 0 1 0 0 517166 1 3763325 3662897 N 1 L 1 1 10484610 5994180 1271772 223183 1 1 1 0 0 0 1 1 3911543 3700188 L 1 1 10322844 5718525 1034973 1034973 1 1 1 1 0 0 1 1 3926931 3604563 N 0 N 1 N 2 L 2396746 2396746 11684165 2396746 599186 599186 16 599186 0 0 0 0 1066676 1066676 4534696 18117 L 2396746 2396746 12283351 2396746 299593 299593 16 2396745 0 0 0 0 1066676 1066676 4534696 18117 N 2 L 2396746 2396746 12283351 2396746 299593 2396745 16 299593 0 0 0 0 1149224 1 4839095 100598 L 2396778 2396746 12882538 2396746 16 2097152 16 2097152 0 0 0 0 1149224 1 4839095 100598 N 1 N 2 L 2396746 2396746 12283351 2396746 2396745 299593 16 299593 0 0 0 0 1 1149215 4839088 100621 L 2396746 2396778 12882538 2396746 2097152 16 16 2097152 0 0 0 0 1 1149215 4839088 100621 N 2 L 0 0 11983725 1 592593 592593 1 1 0 0 0 0 1 1 5184614 224304 L 0 0 11983725 1 592593 592593 1 1 0 0 0 0 1 1 5184614 224304 N 0 N 1 N 2 N 0 L 4530145 4530144 9251158 1 1 1 1 3831010 1 1 1 1 3180120 3180120 3280394 1 L 4530145 4530144 9251158 1 1 1 1 3831010 1 1 1 1 3180120 3180120 3280394 1 N 0 L 4222085 4222085 7982375 1 1 1 1 6396724 1 1 1 1834909 3555622 3555620 3827101 1 L 2732151 4829335 7981326 1 1 1 1 6127193 1 1 1 1801577 2696296 3744882 4030639 1 N 2 N 0 N 1 L 6834506 1 9376960 1 1 1 1 3652529 1 1 1 1 4271081 1 4220019 1 L 6834506 1 9376960 1 1 1 1 3652529 1 1 1 1 4271081 1 4220019 1 N 1 L 3599738 1 10483454 1 1 1 1 3332096 1 1 1 1 2863831 1 4567226 1 L 3599738 1 10483454 1 1 1 1 3332096 1 1 1 1 2863831 1 4567226 1 N 0 L 5116032 1 8342716 1 1 1 1 5829496 1 1 1 2776420 4270813 76327 4787807 1 N 1 L 3514440 1 8849545 1 1 1 1 5702576 1 1 1 3101358 3397480 251728 5040180 1 L 3514440 1 8849545 1 1 1 1 5702576 1 1 1 3101358 3397480 251728 5040180 1 N 1 N 2 N 0 N 1 L 1 5442912 10161046 1 1 1 1 3481185 1 1 1 1 514145 3659882 4093096 1 L 1 5442912 10161046 1 1 1 1 3481185 1 1 1 1 514145 3659882 4093096 1 N 1 L 1 4891613 9837493 1 324597 1 1 3470308 1 1 1 1 1 3606599 4261668 1 L 1 4891613 9837493 1 324597 1 1 3470308 1 1 1 1 1 3606599 4261668 1 N 0 L 1 5329410 8515163 1 1 1 1 5896635 1 1 1 2451521 949727 4095464 4535417 1 L 1 4887932 8199745 1 1 1 1 5852434 1 1 1 3038389 1 4198722 4785074 1 N 2 N 0 N 1 L 464857 1 11451705 1 1 1 1 3032898 1 1 1 1 1160416 111836 5183081 1 L 464857 1 11451705 1 1 1 1 3032898 1 1 1 1 1160416 111836 5183081 1 N 1 L 1 1 11084941 0 1 1 1 3009722 1 1 1 1 1 251150 5544272 1 L 1 1 11084941 0 1 1 1 3009722 1 1 1 1 1 251150 5544272 1 N 0 L 309611 1 9866531 1 1 1 1 5458580 1 1 1 3751246 1650886 602328 5544968 1 L 1 1 9727276 1 1 1 1 5331205 1 1 1 4076109 777629 777629 5797306 1 N 2 N 0 N 1 N 2 N 0 L 4530142 1 9251162 4530142 1 3831011 1 1 1 1 1 1 3180124 1 3280385 3180124 L 4530142 1 9251162 4530142 1 3831011 1 1 1 1 1 1 3180124 1 3280385 3180124 N 0 N 1 L 6834532 1 9376997 1 1 3652496 1 1 1 1 1 1 4270987 1 4219951 1 L 6834532 1 9376997 1 1 3652496 1 1 1 1 1 1 4270987 1 4219951 1 N 1 L 3599735 1 10483455 1 1 3332097 1 1 1 1 1 1 2863822 1 4567225 1 L 3599735 1 10483455 1 1 3332097 1 1 1 1 1 1 2863822 1 4567225 1 N 2 N 0 L 4222074 1 7982385 4222073 1 6396729 1 1 1 1834881 1 1 3555669 1 3827024 3555669 L 2732162 1 7981315 4829343 1 6127188 1 1 1 1801580 1 1 2696297 1 4030639 3744882 N 0 L 5116031 1 8342718 1 1 5829497 1 1 1 2776423 1 1 4270811 1 4787808 76329 N 1 L 3514440 1 8849547 1 1 5702576 1 1 1 3101359 1 1 3397480 1 5040180 251729 L 3514440 1 8849547 1 1 5702576 1 1 1 3101359 1 1 3397480 1 5040180 251729 N 1 N 2 N 0 N 1 L 1 1 10161046 5442912 1 3481185 1 1 1 1 1 1 514145 1 4093096 3659882 L 1 1 10161046 5442912 1 3481185 1 1 1 1 1 1 514145 1 4093096 3659882 N 1 L 1 1 9837494 4891606 324594 3470314 1 1 1 1 1 1 1 1 4261664 3606602 L 1 1 9837494 4891606 324594 3470314 1 1 1 1 1 1 1 1 4261664 3606602 N 0 N 1 L 464857 1 11451705 1 1 3032898 1 1 1 1 1 1 1160417 1 5183081 111833 L 464857 1 11451705 1 1 3032898 1 1 1 1 1 1 1160417 1 5183081 111833 N 1 L 1 1 11084945 1 1 3009704 1 1 1 1 1 1 1 1 5544269 251148 L 1 1 10785442 1 1 3725607 1 1 1 1123291 1 1 1 1 5674018 408626 N 2 N 0 L 1 1 8515175 5329403 1 5896640 1 1 1 2451524 1 1 949726 1 4535419 4095463 L 1 1 8199743 4887932 1 5852434 1 1 1 3038390 1 1 1 1 4785075 4198721 N 0 L 309612 1 9866531 1 1 5458580 1 1 1 3751240 1 1 1650891 1 5544966 602328 L 1 1 9727227 1 1 5331183 1 1 1 4076108 1 1 777628 1 5797307 777628 N 0 N 1 N 2 N 0 N 1 L 5755969 1 8693911 1 1 2876967 1 2876967 1 1 1 1 4293982 1 4431067 1 L 5529857 1 8465563 1 1 3689453 1 2640877 1 683530 1 1 4359179 1 4598123 1 N 1 L 2497180 1 9836357 1 1 2644930 1 2644930 1 1 1 1 2766257 1 4913662 1 L 2221510 1 9674600 1 1 3456716 1 2408138 1 1291321 1 1 2894440 1 4993284 1 N 0 N 1 L 5913663 1 7034338 1 1 2058688 1 5310794 1 1 1 3536064 4947755 1 4656036 1 L 5913663 1 7034338 1 1 2058688 1 5310794 1 1 1 3536064 4947755 1 4656036 1 N 1 L 2711945 1 8057798 1 1 1822053 1 5125065 1 1 1 4199729 3308472 1 5234551 1 L 2711945 1 8057798 1 1 1822053 1 5125065 1 1 1 4199729 3308472 1 5234551 1 N 2 N 0 N 1 L 5913658 1 7034343 1 1 5310795 1 2058688 1 3536061 1 1 4947757 1 4656035 1 L 5913658 1 7034343 1 1 5310795 1 2058688 1 3536061 1 1 4947757 1 4656035 1 N 1 L 2711945 1 8057798 1 1 5125065 1 1822054 1 4199719 1 1 3308478 1 5234546 1 L 2711945 1 8057798 1 1 5125065 1 1822054 1 4199719 1 1 3308478 1 5234546 1 N 0 L 3515431 1 6750429 1 1 4647964 1 4647964 1 3575298 1 3575296 4509123 1 5420628 1 L 1910324 1 7264293 1 1 4542325 1 4542328 1 3786706 1 3786691 3689223 1 5712352 1 N 1 N 2 N 0 N 1 L 1 1 10485761 1 1 2420627 1 2420627 1 300868 1 300868 1119615 1 5511728 1 L 1 1 10049666 1 1 2995560 1 2224724 1 1388015 1 1 1226159 1 5636642 1 N 1 L 1 1 9886589 1 1 2395087 1 2395087 1 693516 1 693511 1 1 5852399 1 L 1 1 9886589 1 1 2395087 1 2395087 1 693516 1 693511 1 1 5852399 1 N 0 N 1 L 1 1 8838643 1 1 1597460 1 4922887 1 1 1 4872755 1652060 1 5832626 1 L 1 1 8838643 1 1 1597460 1 4922887 1 1 1 4872755 1652060 1 5832626 1 L 1 1 8269226 1 1 1562711 1 4743922 1 1 1 5545148 1 1 6428549 1 N 2 N 0 N 1 L 1 1 8838637 1 1 4922891 1 1597464 1 4872696 1 1 1652092 1 5832528 1 L 1 1 8838637 1 1 4922891 1 1597464 1 4872696 1 1 1652092 1 5832528 1 L 1 1 8269225 1 1 4743921 1 1562712 1 5544920 1 1 1 1 6428564 1 N 0 L 1 1 7641806 1 1 4329892 1 4329892 1 4209508 1 4209508 2049410 1 6295800 1 L 1 1 7361405 1 1 4257976 1 4257977 1 4420918 1 4420916 1229497 1 6587537 1 N 1 N 2 N 0 N 1 N 2 N 0 L 1 4530140 9251164 4530140 3831011 1 1 1 1 1 1 1 1 3180128 3280376 3180128 L 1 4530140 9251164 4530140 3831011 1 1 1 1 1 1 1 1 3180128 3280376 3180128 N 0 L 1 5167175 9999339 1 3489137 1 1 1 1 1 0 1 1 3699909 4244070 1 L 1 4891580 9837531 1 4203919 1 1 1 1 1 1 1 1 3788737 4443762 1 N 2 N 0 L 1 1 9999338 5167176 3489137 1 1 1 1 1 0 0 1 1 4244069 3699909 L 1 1 9837531 4891580 4203919 1 1 1 1 1 1 1 1 1 4443762 3788738 N 0 L 1 1 11384553 1 2934607 1 1 1 1 1 1 1 1 275280 5457456 275280 L 1 1 11084949 1 3668282 1 1 1 810218 1 1 1 1 385613 5578710 385613 N 1 N 2 N 0 L 1 4222096 7982316 4222095 6396706 1 1 1 1835010 1 1 1 1 3555649 3827062 3555649 L 1 4222096 7982316 4222095 6396706 1 1 1 1835010 1 1 1 1 3555649 3827062 3555649 N 0 L 1 5116030 8342719 1 5829497 1 1 1 2776424 1 1 1 1 4270810 4787810 76329 L 1 5116030 8342719 1 5829497 1 1 1 2776424 1 1 1 1 4270810 4787810 76329 N 2 N 0 L 1 1 8342719 5116030 5829497 1 1 1 2776423 1 1 1 1 76328 4787809 4270811 L 1 1 8342719 5116030 5829497 1 1 1 2776423 1 1 1 1 76328 4787809 4270811 N 0 L 1 1 9727190 1 5331164 1 1 1 4076139 1 1 1 1 777614 5797338 777614 L 1 1 9370307 1 5997598 1 1 1 5405298 1 1 1 1 908296 5870182 908296 N 0 N 1 N 2 N 0 L 1 4064631 9352227 1 2759929 1 1 2759929 1 1 1 1 1 3603389 4591245 1 N 1 L 1 3788948 9190490 1 3571715 1 1 2523137 1028959 1 1 1 1 3720790 4692533 1 L 1 3788948 9190490 1 3571715 1 1 2523137 1028959 1 1 1 1 3720790 4692533 1 N 0 L 1 4319324 7539383 1 1940813 1 1 5216827 1 1 1 3863432 1 4136624 4935738 1 N 1 L 1 4143475 7291895 1 2762011 1 1 4921925 1 1 1 4157655 1 4191392 5063798 1 L 1 4143475 7291895 1 2762011 1 1 4921925 1 1 1 4157655 1 4191392 5063798 1 N 2 N 0 L 1 1 10186168 1 2370372 1 1 2370372 476708 1 1 476707 1 298412 5806630 1 N 1 L 1 1 10049667 1 2995562 1 1 2224721 1388011 1 1 1 1 1226159 5636642 1 L 1 1 9725749 1 2851605 1 1 2184247 1600508 1 1 1 1 402339 5935130 1 N 0 L 1 1 8547133 1 1553377 1 1 4805864 1 1 1 5209061 1 824059 6131471 1 N 1 L 1 1 8210810 1 2381883 1 1 4507302 125005 1 1 5442244 1 892236 6265403 1 L 1 1 8210810 1 2381883 1 1 4507302 125005 1 1 5442244 1 892236 6265403 1 N 1 N 2 N 0 N 1 L 1 4495193 7786842 1 4463132 1 1 2168201 2531484 1 1 1 1 3995131 4851709 1 L 1 2887797 8305284 1 4371388 1 1 2049432 2867960 1 1 1 1 3167337 5150970 1 N 1 L 1 4143475 7291894 1 5970501 1 1 1713435 5196034 1 1 1 1 4280713 5022450 1 L 1 4143475 7291894 1 5970501 1 1 1713435 5196034 1 1 1 1 4280713 5022450 1 N 0 L 1 3515513 6750300 1 4647946 1 1 4647948 3575375 1 1 3575366 1 4508977 5420803 1 L 1 3515513 6750300 1 4647946 1 1 4647948 3575375 1 1 3575366 1 4508977 5420803 1 N 2 N 0 N 1 L 1 1 9175530 1 4175271 1 1 1819870 3541026 1 1 1 1 1512036 5749893 1 L 1 1 8883484 1 4055859 1 1 1773428 3877546 1 1 1 1 684563 6049476 1 N 1 L 1 1 8210836 1 5555881 1 1 1333291 6541378 1 1 1 1 967057 6217048 1 L 1 1 8210836 1 5555881 1 1 1333291 6541378 1 1 1 1 967057 6217048 1 N 0 N 1 L 1 1 7538190 1 4038872 1 1 3910180 3339784 1 1 4405381 1 1129764 6448914 1 L 1 1 7538190 1 4038872 1 1 3910180 3339784 1 1 4405381 1 1129764 6448914 1 L 1 1 7361402 1 4257976 1 1 4257977 4420919 1 1 4420914 1 1229497 6587537 1 N 2 N 0 N 1 N 2 N 0 L 1 1 9352227 4064630 2759929 2759929 1 1 1 1 1 1 1 1 4591243 3603390 N 1 L 1 1 9190493 3788944 3571716 2523137 1 1 1028958 1 1 1 1 1 4692537 3720787 L 1 1 9190493 3788944 3571716 2523137 1 1 1028958 1 1 1 1 1 4692537 3720787 N 0 L 1 1 10186171 1 2370360 2370360 1 1 476713 476713 1 1 1 1 5806629 298415 N 1 L 1 1 9725748 1 2851606 2184247 1 1 1600503 1 1 1 1 1 5935130 402340 L 1 1 9332418 1 2676222 2676222 1 1 1173672 1173671 1 1 1 1 6032692 518665 N 2 N 0 L 1 1 7539383 4319324 1940813 5216827 1 1 1 3863434 1 1 1 1 4935740 4136623 N 1 L 1 1 7291895 4143475 2762011 4921925 1 1 1 4157656 1 1 1 1 5063798 4191392 L 1 1 7291895 4143475 2762011 4921925 1 1 1 4157656 1 1 1 1 5063798 4191392 N 0 L 1 1 8547133 1 1553377 4805864 1 1 1 5209060 1 1 1 1 6131471 824059 N 1 L 1 1 8210809 1 2381884 4507302 1 1 125007 5442241 1 1 1 1 6265404 892236 L 1 1 8210809 1 2381884 4507302 1 1 125007 5442241 1 1 1 1 6265404 892236 N 1 N 2 N 0 N 1 L 1 1 7786844 4495192 4463133 2168200 1 1 2531487 1 1 1 1 1 4851710 3995130 L 1 1 7786844 4495192 4463133 2168200 1 1 2531487 1 1 1 1 1 4851710 3995130 N 1 L 1 1 7291893 4143475 5970501 1713435 1 1 5196035 1 1 1 1 1 5022451 4280713 L 1 1 7291893 4143475 5970501 1713435 1 1 5196035 1 1 1 1 1 5022451 4280713 N 0 N 1 L 1 1 8883446 1 4055849 1773456 1 1 3877630 1 1 1 1 1 6049477 684554 L 1 1 8547149 1 3757302 2601944 1 1 3863503 614780 1 1 1 1 6173646 773474 N 1 L 1 1 8210844 1 5555882 1333287 1 1 6541378 1 1 1 1 1 6217048 967057 L 1 1 8210844 1 5555882 1333287 1 1 6541378 1 1 1 1 1 6217048 967057 N 2 N 0 L 1 1 6750318 3515499 4647950 4647950 1 1 3575361 3575359 1 1 1 1 5420778 4508997 L 1 1 6750318 3515499 4647950 4647950 1 1 3575361 3575359 1 1 1 1 5420778 4508997 N 0 N 1 L 1 1 7538190 1 4038871 3910180 1 1 3339783 4405381 1 1 1 1 6448914 1129764 L 1 1 7538190 1 4038871 3910180 1 1 3339783 4405381 1 1 1 1 6448914 1129764 L 1 1 7361398 1 4257977 4257978 1 1 4420919 4420915 1 1 1 1 6587537 1229497 N 0 N 1 N 2 N 0 L 1 1 8987797 1 2030264 2030265 1 2030265 1004898 1004898 1 1004898 1 1 6015714 1 N 1 L 1 1 8373756 1 1992207 1914040 1 1914040 1722426 634562 1 634562 1 1 6131582 1 L 1 1 8171169 1 2264863 2264863 1 1747380 1836547 1836548 1 260604 1 1 6277109 1 N 0 N 1 L 1 1 7709199 1 516284 1564871 1 4602996 1 1 1 6051642 1 1 6352851 1 L 1 1 7709199 1 516284 1564871 1 4602996 1 1 1 6051642 1 1 6352851 1 N 1 L 1 1 7059382 1 2262844 1214268 1 4098256 973412 1 1 6142331 1 1 6564256 1 L 1 1 7059382 1 2262844 1214268 1 4098256 973412 1 1 6142331 1 1 6564256 1 N 2 N 0 N 1 L 1 1 7709199 1 516284 4602996 1 1564871 1 6051641 1 1 1 1 6352851 1 L 1 1 7709199 1 516284 4602996 1 1564871 1 6051641 1 1 1 1 6352851 1 N 1 L 1 1 7059382 1 2262844 4098256 1 1214268 973406 6142327 1 1 1 1 6564254 1 L 1 1 7059382 1 2262844 4098256 1 1214268 973406 6142327 1 1 1 1 6564254 1 N 0 L 1 1 6280403 1 698703 4134301 1 4134301 1 5200822 1 5200822 1 1 6955399 1 L 1 1 6280403 1 698703 4134301 1 4134301 1 5200822 1 5200822 1 1 6955399 1 N 1 N 2 N 0 N 1 L 1 1 7709232 1 3554449 1564849 1 1564849 5000712 1 1 1 1 1 6343818 1 L 1 1 7384296 1 3302054 2438140 1 1389564 4557642 1466122 1 1 1 1 6454359 1 N 1 L 1 1 7059356 1 5146809 1214281 1 1214282 7673361 1 1 1 1 1 6547315 1 L 1 1 7059356 1 5146809 1214281 1 1214282 7673361 1 1 1 1 1 6547315 1 N 0 L 1 1 6280403 1 4134301 698703 1 4134301 5200818 1 1 5200817 1 1 6955397 1 L 1 1 6280403 1 4134301 698703 1 4134301 5200818 1 1 5200817 1 1 6955397 1 N 2 N 0 L 1 1 6280404 1 4134301 4134301 1 698703 5200820 5200820 1 1 1 1 6955398 1 L 1 1 6280404 1 4134301 4134301 1 698703 5200820 5200820 1 1 1 1 6955398 1 N 0 L 1 1 5096606 1 3594089 3594089 1 3594089 4541921 4541921 1 4541920 1 1 7412805 1 L 1 1 5096606 1 3594089 3594089 1 3594089 4541921 4541921 1 4541920 1 1 7412805 1 N 0 N 1 N 2 N 0 N 1 N 2 N 0 L 4541921 4541920 4541920 1 1 1 1 7412804 1 1 1 5096606 3594089 3594089 3594089 1 L 4541921 4541920 4541920 1 1 1 1 7412804 1 1 1 5096606 3594089 3594089 3594089 1 N 0 L 5200820 5200820 1 1 1 1 1 6955398 1 1 1 6280404 4134301 4134301 698703 1 L 5200820 5200820 1 1 1 1 1 6955398 1 1 1 6280404 4134301 4134301 698703 1 N 2 N 0 L 5200819 1 5200818 1 1 1 1 6955397 1 1 1 6280403 4134301 698703 4134301 1 L 5200819 1 5200818 1 1 1 1 6955397 1 1 1 6280403 4134301 698703 4134301 1 N 0 N 1 L 7673363 1 1 1 1 1 1 6547316 1 1 1 7059351 5146805 1214284 1214284 1 L 7673363 1 1 1 1 1 1 6547316 1 1 1 7059351 5146805 1214284 1214284 1 N 1 L 4557636 1466121 1 1 1 1 1 6454357 1 1 1 7384296 3302054 2438140 1389564 1 L 5000712 1 1 1 1 1 1 6343819 1 1 1 7709232 3554449 1564849 1564849 1 N 1 N 2 N 0 L 1 5200823 5200823 1 1 1 1 6955400 1 1 1 6280403 698703 4134301 4134301 1 L 1 5200823 5200823 1 1 1 1 6955400 1 1 1 6280403 698703 4134301 4134301 1 N 0 N 1 L 973402 6142324 1 1 1 1 1 6564253 1 1 1 7059382 2262844 4098256 1214268 1 L 973402 6142324 1 1 1 1 1 6564253 1 1 1 7059382 2262844 4098256 1214268 1 N 1 L 1 6051660 1 1 1 1 1 6352859 1 1 1 7709203 516285 4603000 1564869 1 L 1 6051660 1 1 1 1 1 6352859 1 1 1 7709203 516285 4603000 1564869 1 N 2 N 0 N 1 L 973406 1 6142327 1 1 1 1 6564254 1 1 1 7059382 2262844 1214268 4098256 1 L 973406 1 6142327 1 1 1 1 6564254 1 1 1 7059382 2262844 1214268 4098256 1 N 1 L 1 1 6051661 1 1 1 1 6352859 1 1 1 7709203 516285 1564869 4603000 1 L 1 1 6051661 1 1 1 1 6352859 1 1 1 7709203 516285 1564869 4603000 1 N 0 N 1 L 1836547 1836547 260604 1 1 1 1 6277109 1 1 1 8171169 2264863 2264863 1747381 1 L 1722425 634562 634562 1 1 1 1 6131582 1 1 1 8373757 1992207 1914040 1914040 1 L 1004902 1004902 1004902 1 1 1 1 6015711 1 1 1 8987799 2030262 2030262 2030262 1 N 0 N 1 N 2 N 0 L 4420919 4420915 1 1 1 1 1229497 6587537 1 1 1 7361396 4257975 4257976 1 1 N 1 L 3339784 4405381 1 1 1 1 1129764 6448914 1 1 1 7538190 4038871 3910180 1 1 L 3339784 4405381 1 1 1 1 1129764 6448914 1 1 1 7538190 4038871 3910180 1 1 N 0 L 3575340 3575338 1 1 1 1 4509041 5420727 1 1 3515493 6750329 4647951 4647952 1 1 L 3575340 3575338 1 1 1 1 4509041 5420727 1 1 3515493 6750329 4647951 4647952 1 1 N 2 N 0 N 1 L 6541378 1 1 1 1 1 967057 6217048 1 1 1 8210843 5555881 1333288 1 1 L 6541378 1 1 1 1 1 967057 6217048 1 1 1 8210843 5555881 1333288 1 1 N 1 L 3863503 614780 1 1 1 1 773474 6173646 1 1 1 8547146 3757299 2601946 1 1 L 3877622 1 1 1 1 1 684560 6049459 1 1 1 8883444 4055848 1773458 1 1 N 0 N 1 L 5196035 1 1 1 1 1 4280713 5022451 1 1 4143475 7291894 5970501 1713435 1 1 L 5196035 1 1 1 1 1 4280713 5022451 1 1 4143475 7291894 5970501 1713435 1 1 N 1 L 2531487 1 1 1 1 1 3995130 4851710 1 1 4495192 7786844 4463133 2168200 1 1 L 2531487 1 1 1 1 1 3995130 4851710 1 1 4495192 7786844 4463133 2168200 1 1 N 1 N 2 N 0 N 1 L 125004 5442243 1 1 1 1 892236 6265403 1 1 1 8210809 2381883 4507302 1 1 L 125004 5442243 1 1 1 1 892236 6265403 1 1 1 8210809 2381883 4507302 1 1 L 1 5209060 1 1 1 1 824059 6131471 1 1 1 8547133 1553377 4805864 1 1 N 0 N 1 L 1 4157656 1 1 1 1 4191392 5063798 1 1 4143475 7291895 2762011 4921925 1 1 L 1 4157656 1 1 1 1 4191392 5063798 1 1 4143475 7291895 2762011 4921925 1 1 L 1 3863434 1 1 1 1 4136623 4935740 1 1 4319324 7539383 1940813 5216827 1 1 N 2 N 0 N 1 L 1173645 1173644 1 1 1 1 518666 6032688 1 1 1 9332422 2676230 2676230 1 1 L 1600509 2 1 1 1 1 402340 5935130 1 1 1 9725744 2851602 2184252 1 1 L 476718 476718 1 1 1 1 298417 5806628 1 1 1 10186158 2370407 2370407 1 1 N 0 N 1 L 1028958 1 1 1 1 1 3720787 4692537 1 1 3788944 9190493 3571716 2523137 1 1 L 1028958 1 1 1 1 1 3720787 4692537 1 1 3788944 9190493 3571716 2523137 1 1 L 1 1 1 1 1 1 3603391 4591243 1 1 4064629 9352228 2759930 2759930 1 1 N 2 N 0 N 1 N 2 N 0 L 4420920 1 4420914 1 1 1229497 1 6587537 1 1 1 7361399 4257975 1 4257976 1 N 1 L 3339784 1 4405381 1 1 1129764 1 6448914 1 1 1 7538190 4038872 1 3910180 1 L 3339784 1 4405381 1 1 1129764 1 6448914 1 1 1 7538190 4038872 1 3910180 1 N 0 N 1 L 6541378 1 1 1 1 967057 1 6217048 1 1 1 8210838 5555881 1 1333290 1 L 6541378 1 1 1 1 967057 1 6217048 1 1 1 8210838 5555881 1 1333290 1 N 1 L 3877592 1 1 1 1 684558 1 6049477 1 1 1 8883487 4055864 1 1773428 1 L 3540979 1 1 1 1 1512057 1 5749874 1 1 1 9175530 4175271 1 1819870 1 N 2 N 0 L 3575352 1 3575349 1 1 4509016 1 5420758 1 3515498 1 6750322 4647950 1 4647951 1 L 3575352 1 3575349 1 1 4509016 1 5420758 1 3515498 1 6750322 4647950 1 4647951 1 N 0 N 1 L 5196034 1 1 1 1 4280713 1 5022450 1 4143475 1 7291894 5970501 1 1713435 1 L 5196034 1 1 1 1 4280713 1 5022450 1 4143475 1 7291894 5970501 1 1713435 1 N 1 L 2867961 1 1 1 1 3167336 1 5150971 1 2887797 1 8305283 4371388 1 2049432 1 L 2531485 1 1 1 1 3995130 1 4851709 1 4495192 1 7786843 4463132 1 2168200 1 N 1 N 2 N 0 N 1 L 125003 1 5442245 1 1 892236 1 6265403 1 1 1 8210810 2381883 1 4507302 1 L 125003 1 5442245 1 1 892236 1 6265403 1 1 1 8210810 2381883 1 4507302 1 L 1 1 5209061 1 1 824059 1 6131471 1 1 1 8547133 1553378 1 4805864 1 N 0 N 1 L 1600505 1 1 1 1 402340 1 5935130 1 1 1 9725748 2851606 1 2184247 1 L 1388012 1 1 1 1 1226159 1 5636642 1 1 1 10049666 2995562 1 2224722 1 L 476718 1 476718 1 1 298417 1 5806629 1 1 1 10186150 2370436 1 2370436 1 N 2 N 0 N 1 L 1 1 4157655 1 1 4191392 1 5063798 1 4143475 1 7291895 2762011 1 4921925 1 L 1 1 4157655 1 1 4191392 1 5063798 1 4143475 1 7291895 2762011 1 4921925 1 L 1 1 3863433 1 1 4136623 1 4935739 1 4319324 1 7539383 1940813 1 5216827 1 N 0 N 1 L 1028959 1 1 1 1 3720790 1 4692533 1 3788947 1 9190490 3571716 1 2523137 1 L 1028959 1 1 1 1 3720790 1 4692533 1 3788947 1 9190490 3571716 1 2523137 1 L 1 1 1 1 1 3603390 1 4591244 1 4064629 1 9352228 2759930 1 2759929 1 N 0 N 1 N 2 N 0 L 5405301 1 1 1 1 908294 908294 5870187 1 1 1 9370334 5997611 1 1 1 L 4076137 1 1 1 1 777615 777615 5797336 1 1 1 9727182 5331161 1 1 1 N 0 L 2776423 1 1 1 1 76328 4270811 4787809 1 1 5116030 8342719 5829497 1 1 1 L 2776423 1 1 1 1 76328 4270811 4787809 1 1 5116030 8342719 5829497 1 1 1 N 2 N 0 L 2776424 1 1 1 1 4270810 76329 4787809 1 5116030 1 8342719 5829497 1 1 1 L 2776424 1 1 1 1 4270810 76329 4787809 1 5116030 1 8342719 5829497 1 1 1 N 0 L 1835007 1 1 1 1 3555649 3555649 3827062 1 4222095 4222095 7982316 6396707 1 1 1 L 1835007 1 1 1 1 3555649 3555649 3827062 1 4222095 4222095 7982316 6396707 1 1 1 N 1 N 2 N 0 L 810218 1 1 1 1 385613 385613 5578710 1 1 1 11084949 3668282 1 1 1 L 1 1 1 1 1 275273 275273 5457462 1 1 1 11384540 2934629 1 1 1 N 0 L 1 1 1 1 1 1 3788738 4443762 1 1 4891580 9837531 4203919 1 1 1 L 1 1 1 0 1 1 3699909 4244069 1 1 5167176 9999338 3489137 1 1 1 N 2 N 0 L 1 1 1 1 1 3788738 1 4443761 1 4891580 1 9837531 4203919 1 1 1 L 1 1 1 0 1 3699909 1 4244069 1 5167175 1 9999339 3489137 1 1 1 N 0 L 1 1 1 1 1 3180128 3180128 3280377 1 4530140 4530140 9251164 3831011 1 1 1 L 1 1 1 1 1 3180128 3180128 3280377 1 4530140 4530140 9251164 3831011 1 1 1 N 1 N 2 N 0 N 1 N 2 N 0 L 1 4420918 4420916 1 1229497 1 1 6587537 1 1 1 7361403 1 4257975 4257975 1 L 1 4209508 4209508 1 2049410 1 1 6295800 1 1 1 7641807 1 4329890 4329890 1 N 0 L 1 5545116 1 1 1 1 1 6428550 1 1 1 8269226 1 4743922 1562711 1 N 1 L 1 4872614 1 1 1652136 1 1 5832416 1 1 1 8838645 1 4922901 1597460 1 L 1 4872614 1 1 1652136 1 1 5832416 1 1 1 8838645 1 4922901 1597460 1 N 2 N 0 L 1 1 5545094 1 1 1 1 6428553 1 1 1 8269226 1 1562711 4743922 1 N 1 L 1 1 4872617 1 1652135 1 1 5832410 1 1 1 8838647 1 1597459 4922901 1 L 1 1 4872617 1 1652135 1 1 5832410 1 1 1 8838647 1 1597459 4922901 1 N 0 N 1 L 1 693519 693516 1 1 1 1 5852418 1 1 1 9886581 1 2395118 2395118 1 L 1 693519 693516 1 1 1 1 5852418 1 1 1 9886581 1 2395118 2395118 1 N 1 L 1 1388015 1 1 1226158 1 1 5636643 1 1 1 10049666 1 2995560 2224723 1 L 1 300868 300868 1 1119615 1 1 5511728 1 1 1 10485761 1 2420627 2420627 1 N 1 N 2 N 0 L 1 3786706 3786704 1 3689210 1 1 5712375 1910324 1 1 7264295 1 4542327 4542327 1 L 1 3575358 3575356 1 4509003 1 1 5420776 3515503 1 1 6750318 1 4647949 4647949 1 N 0 N 1 L 1 4199726 1 1 3308474 1 1 5234549 2711944 1 1 8057799 1 5125065 1822053 1 L 1 4199726 1 1 3308474 1 1 5234549 2711944 1 1 8057799 1 5125065 1822053 1 N 1 L 1 3536061 1 1 4947759 1 1 4656032 5913649 1 1 7034353 1 5310798 2058687 1 L 1 3536061 1 1 4947759 1 1 4656032 5913649 1 1 7034353 1 5310798 2058687 1 N 2 N 0 N 1 L 1 1 4199732 1 3308470 1 1 5234552 2711944 1 1 8057799 1 1822053 5125066 1 L 1 1 4199732 1 3308470 1 1 5234552 2711944 1 1 8057799 1 1822053 5125066 1 N 1 L 1 1 3536063 1 4947758 1 1 4656033 5913652 1 1 7034350 1 2058687 5310797 1 L 1 1 3536063 1 4947758 1 1 4656033 5913652 1 1 7034350 1 2058687 5310797 1 N 0 N 1 L 1 1291323 1 1 2894441 1 1 4993282 2221513 1 1 9674599 1 3456715 2408137 1 L 1 1 1 1 2766257 1 1 4913662 2497180 1 1 9836358 1 2644930 2644930 1 N 1 L 1 683528 1 1 4359175 1 1 4598128 5529844 1 1 8465574 1 3689455 2640880 1 L 1 1 1 1 4293920 1 1 4431122 5755809 1 1 8694083 1 2876976 2876976 1 N 0 N 1 N 2 N 0 L 1 4076108 1 1 777628 1 777628 5797307 1 1 1 9727259 1 5331197 1 1 L 1 3751240 1 1 1650891 1 602328 5544966 309612 1 1 9866531 1 5458580 1 1 N 0 L 1 3038390 1 1 1 1 4198721 4785075 1 1 4887932 8199744 1 5852434 1 1 L 1 2451524 1 1 949726 1 4095463 4535419 1 1 5329403 8515175 1 5896640 1 1 N 2 N 0 N 1 L 1 1123273 1 1 1 1 408627 5674020 1 1 1 10785365 1 3725538 1 1 L 1 1 1 1 1 1 251094 5544271 1 1 1 11084946 1 3009698 1 1 N 1 L 1 1 1 1 1160417 1 111831 5183081 464854 1 1 11451706 1 3032899 1 1 L 1 1 1 1 1160417 1 111831 5183081 464854 1 1 11451706 1 3032899 1 1 N 0 N 1 L 1 1 1 1 1 1 3606603 4261662 1 1 4891604 9837495 324593 3470315 1 1 L 1 1 1 1 1 1 3606603 4261662 1 1 4891604 9837495 324593 3470315 1 1 N 1 L 1 1 1 1 514145 1 3659883 4093095 1 1 5442912 10161046 1 3481185 1 1 L 1 1 1 1 514145 1 3659883 4093095 1 1 5442912 10161046 1 3481185 1 1 N 1 N 2 N 0 N 1 L 1 3101359 1 1 3397480 1 251729 5040180 3514440 1 1 8849546 1 5702576 1 1 L 1 3101359 1 1 3397480 1 251729 5040180 3514440 1 1 8849546 1 5702576 1 1 L 1 2776422 1 1 4270811 1 76328 4787808 5116031 1 1 8342718 1 5829497 1 1 N 0 L 1 1801580 1 1 2696297 1 3744882 4030639 2732162 1 4829343 7981314 1 6127187 1 1 L 1 1834881 1 1 3555669 1 3555669 3827024 4222074 1 4222073 7982385 1 6396729 1 1 N 2 N 0 N 1 L 1 1 1 1 2863826 1 1 4567212 3599731 1 1 10483457 1 3332098 1 1 L 1 1 1 1 2863826 1 1 4567212 3599731 1 1 10483457 1 3332098 1 1 N 1 L 1 1 1 1 4271008 1 1 4219968 6834523 1 1 9376994 1 3652502 1 1 L 1 1 1 1 4271008 1 1 4219968 6834523 1 1 9376994 1 3652502 1 1 N 0 L 1 1 1 1 3180124 1 3180124 3280386 4530142 1 4530142 9251161 1 3831011 1 1 L 1 1 1 1 3180124 1 3180124 3280386 4530142 1 4530142 9251161 1 3831011 1 1 N 2 N 0 N 1 N 2 N 0 L 1 1 4076110 1 777629 777629 1 5797307 1 1 1 9727274 1 1 5331204 1 L 1 1 3751244 1 1650888 602328 1 5544967 309612 1 1 9866531 1 1 5458580 1 N 0 N 1 L 1 1 1 1 1 251095 1 5544273 1 1 1 11084946 1 1 3009693 1 L 1 1 1 1 1 251095 1 5544273 1 1 1 11084946 1 1 3009693 1 N 1 L 1 1 1 1 1160417 111831 1 5183081 464854 1 1 11451706 1 1 3032899 1 L 1 1 1 1 1160417 111831 1 5183081 464854 1 1 11451706 1 1 3032899 1 N 2 N 0 L 1 1 3038389 1 1 4198722 1 4785074 1 4887932 1 8199745 1 1 5852434 1 L 1 1 2451522 1 949727 4095464 1 4535418 1 5329408 1 8515166 1 1 5896637 1 N 0 N 1 L 1 1 1 1 1 3606601 1 4261666 1 4891609 1 9837493 324595 1 3470311 1 L 1 1 1 1 1 3606601 1 4261666 1 4891609 1 9837493 324595 1 3470311 1 N 1 L 1 1 1 1 514145 3659883 1 4093095 1 5442912 1 10161046 1 1 3481185 1 L 1 1 1 1 514145 3659883 1 4093095 1 5442912 1 10161046 1 1 3481185 1 N 1 N 2 N 0 N 1 L 1 1 3101358 1 3397480 251728 1 5040180 3514440 1 1 8849545 1 1 5702576 1 L 1 1 3101358 1 3397480 251728 1 5040180 3514440 1 1 8849545 1 1 5702576 1 L 1 1 2776421 1 4270813 76327 1 4787807 5116032 1 1 8342717 1 1 5829496 1 N 0 N 1 L 1 1 1 1 2863824 1 1 4567217 3599733 1 1 10483457 1 1 3332098 1 L 1 1 1 1 2863824 1 1 4567217 3599733 1 1 10483457 1 1 3332098 1 N 1 L 1 1 1 1 4271003 1 1 4219965 6834527 1 1 9376997 1 1 3652499 1 L 1 1 1 1 4271003 1 1 4219965 6834527 1 1 9376997 1 1 3652499 1 N 2 N 0 L 1 1 1801579 1 2696296 3744882 1 4030639 2732156 4829339 1 7981320 1 1 6127190 1 L 1 1 1835006 1 3555645 3555645 1 3827056 4222097 4222097 1 7982323 1 1 6396707 1 N 0 L 1 1 1 1 3180122 3180122 1 3280391 4530144 4530144 1 9251159 1 1 3831010 1 L 1 1 1 1 3180122 3180122 1 3280391 4530144 4530144 1 9251159 1 1 3831010 1 N 0 N 1 N 2 N 0 N 1 N 2 L 0 0 0 0 1 1 224317 5184631 0 0 1 11983725 592593 592593 1 1 L 0 0 0 0 1 1 224317 5184631 0 0 1 11983725 592593 592593 1 1 N 2 L 0 0 0 0 1 1149206 100635 4839086 2396746 2396778 2396746 12882538 2097152 16 2097152 16 L 0 0 0 0 1 1149206 100635 4839086 2396746 2396746 2396746 12283351 2396745 299593 299593 16 N 1 N 2 L 0 0 0 0 1149202 1 100584 4839116 2396778 2396746 2396746 12882538 16 2097152 2097152 16 L 0 0 0 0 1149202 1 100584 4839116 2396746 2396746 2396746 12283351 299593 2396745 299593 16 N 2 L 0 0 0 0 1066681 1066681 18096 4534703 2396746 2396746 2396746 12283351 299593 299593 2396745 16 L 0 0 0 0 1066681 1066681 18096 4534703 2396746 2396746 2396746 11684165 599186 599186 599186 16 N 0 N 1 L 1 1 0 0 1 1 3604588 3926876 1 1 5718524 10322845 1034973 1034973 1 1 L 1 0 0 0 1 1 3700187 3911546 1 1 5994191 10484598 1271769 223191 1 1 N 1 L 0 0 0 0 586615 1 3732345 3721840 2696339 2696339 7190268 11384572 898779 2995931 16 16 L 0 0 0 0 586615 1 3732345 3721840 2696339 2696339 6591082 10785386 1198373 1198373 16 16 N 2 N 0 N 1 N 2 L 1 0 1 0 1 2758403 1 4240192 1 4151077 1 10806967 919976 1 919976 1 L 1 0 0 0 1 2859678 1 4230377 2396746 5392709 2396746 11684165 2696338 16 599186 16 L 1 0 0 0 1 4152752 1 4036935 1 7623229 1 9916481 1387690 1 339081 1 N 1 N 2 L 0 0 0 0 747589 2844821 1 3993615 2396746 5392709 2396746 11684165 599186 16 2696338 16 L 0 0 0 0 747589 2844821 1 3993615 2396746 4793523 2396746 11084979 898779 16 898779 16 L 0 0 0 0 586615 3732345 1 3721840 2696339 8688234 4194304 10785386 1198373 16 2995931 16 N 0 L 1 0 0 0 1 3252035 3252038 2908702 2995932 6291488 6291488 10485792 3595118 16 16 16 L 1 0 0 0 1 3252035 3252038 2908702 2995932 5692302 5692302 9886606 1797559 16 16 16 N 1 N 2 N 0 N 1 N 2 L 0 1 1 0 2758402 1 1 4240191 4151077 1 1 10806967 1 919976 919976 1 L 0 1 0 0 2859688 1 1 4230372 5392709 2396746 2396746 11684165 16 2696338 599186 16 N 2 L 0 0 0 0 2844821 747589 1 3993615 5392709 2396746 2396746 11684165 16 599186 2696338 16 L 0 0 0 0 2844821 747589 1 3993615 4793523 2396746 2396746 11084979 16 898779 898779 16 N 1 L 0 1 0 0 4152744 1 1 4036928 7623232 1 1 9916479 1 1387689 339084 1 L 0 0 0 0 4199485 1 1 4068427 8688234 2696339 4194304 10785386 16 1198373 2995931 16 N 0 N 1 L 0 1 0 0 2363226 1 3411818 3179345 4493930 2696339 6591082 10785386 16 3295525 16 16 L 0 1 0 0 2363226 1 3411818 3179345 3894743 2696339 5991895 10186199 16 1497966 16 16 L 0 1 0 0 3252034 1 3252036 2908706 7789454 4493898 5692302 9886606 16 3595118 16 16 N 2 N 0 L 0 0 1 0 3252036 3252038 1 2908701 4194336 6291488 4493898 10485792 16 16 3295525 16 L 0 0 1 0 3252036 3252038 1 2908701 7789454 5692302 4493898 9886606 16 16 3595118 16 L 0 0 0 0 3145591 3145591 1078906 2671861 4793523 4793523 4793523 8987827 16 16 16 16 N 0 N 1 N 2 N 0 N 1 N 2 L 4793523 4793523 4793523 8987827 16 16 16 16 0 0 0 0 3145591 3145591 1078906 2671861 N 0 L 7789454 5692302 4493898 9886606 16 16 3595118 16 0 0 1 0 3252036 3252038 1 2908701 L 4194336 6291488 4493898 10485792 16 16 3295525 16 0 0 1 0 3252036 3252038 1 2908701 N 2 N 0 L 7789454 4493898 5692302 9886606 16 3595118 16 16 0 1 0 0 3252034 1 3252036 2908706 N 1 L 3894743 2696339 5991895 10186199 16 1497966 16 16 0 1 0 0 2363226 1 3411818 3179345 L 4493930 2696339 6591082 10785386 16 3295525 16 16 0 1 0 0 2363226 1 3411818 3179345 N 0 N 1 L 8688234 2696339 4194304 10785386 16 1198373 2995931 16 0 0 0 0 4199485 1 1 4068427 L 7623232 1 1 9916479 1 1387689 339084 1 0 1 0 0 4152744 1 1 4036928 N 1 N 2 L 4793523 2396746 2396746 11084979 16 898779 898779 16 0 0 0 0 2844821 747589 1 3993615 L 5392709 2396746 2396746 11684165 16 599186 2696338 16 0 0 0 0 2844821 747589 1 3993615 N 2 L 5392709 2396746 2396746 11684165 16 2696338 599186 16 0 1 0 0 2859688 1 1 4230372 L 4151077 1 1 10806967 1 919976 919976 1 0 1 1 0 2758402 1 1 4240191 N 1 N 2 N 0 L 2995932 5692302 5692302 9886606 1797559 16 16 16 1 0 0 0 1 3252035 3252038 2908702 L 2995932 6291488 6291488 10485792 3595118 16 16 16 1 0 0 0 1 3252035 3252038 2908702 N 0 N 1 L 2696339 8688234 4194304 10785386 1198373 16 2995931 16 0 0 0 0 586615 3732345 1 3721840 N 2 L 2396746 4793523 2396746 11084979 898779 16 898779 16 0 0 0 0 747589 2844821 1 3993615 L 2396746 5392709 2396746 11684165 599186 16 2696338 16 0 0 0 0 747589 2844821 1 3993615 N 1 L 1 7623229 1 9916481 1387690 1 339081 1 1 0 0 0 1 4152752 1 4036935 N 2 L 2396746 5392709 2396746 11684165 2696338 16 599186 16 1 0 0 0 1 2859678 1 4230377 L 1 4151077 1 10806967 919976 1 919976 1 1 0 1 0 1 2758403 1 4240192 N 2 N 0 N 1 L 2696339 2696339 6591082 10785386 1198373 1198373 16 16 0 0 0 0 586615 1 3732345 3721840 L 2696339 2696339 7190268 11384572 898779 2995931 16 16 0 0 0 0 586615 1 3732345 3721840 N 1 L 1 1 5994191 10484598 1271769 223191 1 1 1 0 0 0 1 1 3700187 3911546 L 1 1 5718524 10322845 1034973 1034973 1 1 1 1 0 0 1 1 3604588 3926876 N 0 N 1 N 2 L 2396746 2396746 2396746 11684165 599186 599186 599186 16 0 0 0 0 1066681 1066681 18096 4534703 L 2396746 2396746 2396746 12283351 299593 299593 2396745 16 0 0 0 0 1066681 1066681 18096 4534703 N 2 L 2396746 2396746 2396746 12283351 299593 2396745 299593 16 0 0 0 0 1149202 1 100584 4839116 L 2396778 2396746 2396746 12882538 16 2097152 2097152 16 0 0 0 0 1149202 1 100584 4839116 N 1 N 2 L 2396746 2396746 2396746 12283351 2396745 299593 299593 16 0 0 0 0 1 1149206 100635 4839086 L 2396746 2396778 2396746 12882538 2097152 16 2097152 16 0 0 0 0 1 1149206 100635 4839086 N 2 L 0 0 1 11983725 592593 592593 1 1 0 0 0 0 1 1 224317 5184631 L 0 0 1 11983725 592593 592593 1 1 0 0 0 0 1 1 224317 5184631 N 0 N 1 N 2 N 0 L 4530144 4530144 1 9251159 1 1 3831010 1 1 1 1 1 3180122 3180122 1 3280391 L 4530144 4530144 1 9251159 1 1 3831010 1 1 1 1 1 3180122 3180122 1 3280391 N 0 L 4222097 4222097 1 7982323 1 1 6396707 1 1 1 1835006 1 3555645 3555645 1 3827056 L 2732156 4829339 1 7981320 1 1 6127190 1 1 1 1801579 1 2696296 3744882 1 4030639 N 2 N 0 N 1 L 6834527 1 1 9376997 1 1 3652499 1 1 1 1 1 4271003 1 1 4219965 L 6834527 1 1 9376997 1 1 3652499 1 1 1 1 1 4271003 1 1 4219965 N 1 L 3599733 1 1 10483457 1 1 3332098 1 1 1 1 1 2863824 1 1 4567217 L 3599733 1 1 10483457 1 1 3332098 1 1 1 1 1 2863824 1 1 4567217 N 0 L 5116032 1 1 8342717 1 1 5829496 1 1 1 2776421 1 4270813 76327 1 4787807 N 1 L 3514440 1 1 8849545 1 1 5702576 1 1 1 3101358 1 3397480 251728 1 5040180 L 3514440 1 1 8849545 1 1 5702576 1 1 1 3101358 1 3397480 251728 1 5040180 N 1 N 2 N 0 N 1 L 1 5442912 1 10161046 1 1 3481185 1 1 1 1 1 514145 3659883 1 4093095 L 1 5442912 1 10161046 1 1 3481185 1 1 1 1 1 514145 3659883 1 4093095 N 1 L 1 4891609 1 9837493 324595 1 3470311 1 1 1 1 1 1 3606601 1 4261666 L 1 4891609 1 9837493 324595 1 3470311 1 1 1 1 1 1 3606601 1 4261666 N 0 L 1 5329408 1 8515166 1 1 5896637 1 1 1 2451522 1 949727 4095464 1 4535418 L 1 4887932 1 8199745 1 1 5852434 1 1 1 3038389 1 1 4198722 1 4785074 N 2 N 0 N 1 L 464854 1 1 11451706 1 1 3032899 1 1 1 1 1 1160417 111831 1 5183081 L 464854 1 1 11451706 1 1 3032899 1 1 1 1 1 1160417 111831 1 5183081 N 1 L 1 1 1 11084946 1 1 3009693 1 1 1 1 1 1 251095 1 5544273 L 1 1 1 11084946 1 1 3009693 1 1 1 1 1 1 251095 1 5544273 N 0 L 309612 1 1 9866531 1 1 5458580 1 1 1 3751244 1 1650888 602328 1 5544967 L 1 1 1 9727274 1 1 5331204 1 1 1 4076110 1 777629 777629 1 5797307 N 2 N 0 N 1 N 2 N 0 L 4530142 1 4530142 9251161 1 3831011 1 1 1 1 1 1 3180124 1 3180124 3280386 L 4530142 1 4530142 9251161 1 3831011 1 1 1 1 1 1 3180124 1 3180124 3280386 N 0 N 1 L 6834523 1 1 9376994 1 3652502 1 1 1 1 1 1 4271008 1 1 4219968 L 6834523 1 1 9376994 1 3652502 1 1 1 1 1 1 4271008 1 1 4219968 N 1 L 3599731 1 1 10483457 1 3332098 1 1 1 1 1 1 2863826 1 1 4567212 L 3599731 1 1 10483457 1 3332098 1 1 1 1 1 1 2863826 1 1 4567212 N 2 N 0 L 4222074 1 4222073 7982385 1 6396729 1 1 1 1834881 1 1 3555669 1 3555669 3827024 L 2732162 1 4829343 7981314 1 6127187 1 1 1 1801580 1 1 2696297 1 3744882 4030639 N 0 L 5116031 1 1 8342718 1 5829497 1 1 1 2776422 1 1 4270811 1 76328 4787808 N 1 L 3514440 1 1 8849546 1 5702576 1 1 1 3101359 1 1 3397480 1 251729 5040180 L 3514440 1 1 8849546 1 5702576 1 1 1 3101359 1 1 3397480 1 251729 5040180 N 1 N 2 N 0 N 1 L 1 1 5442912 10161046 1 3481185 1 1 1 1 1 1 514145 1 3659883 4093095 L 1 1 5442912 10161046 1 3481185 1 1 1 1 1 1 514145 1 3659883 4093095 N 1 L 1 1 4891604 9837495 324593 3470315 1 1 1 1 1 1 1 1 3606603 4261662 L 1 1 4891604 9837495 324593 3470315 1 1 1 1 1 1 1 1 3606603 4261662 N 0 N 1 L 464854 1 1 11451706 1 3032899 1 1 1 1 1 1 1160417 1 111831 5183081 L 464854 1 1 11451706 1 3032899 1 1 1 1 1 1 1160417 1 111831 5183081 N 1 L 1 1 1 11084946 1 3009698 1 1 1 1 1 1 1 1 251094 5544271 L 1 1 1 10785365 1 3725538 1 1 1 1123273 1 1 1 1 408627 5674020 N 2 N 0 L 1 1 5329403 8515175 1 5896640 1 1 1 2451524 1 1 949726 1 4095463 4535419 L 1 1 4887932 8199744 1 5852434 1 1 1 3038390 1 1 1 1 4198721 4785075 N 0 L 309612 1 1 9866531 1 5458580 1 1 1 3751240 1 1 1650891 1 602328 5544966 L 1 1 1 9727259 1 5331197 1 1 1 4076108 1 1 777628 1 777628 5797307 N 0 N 1 N 2 N 0 N 1 L 5755809 1 1 8694083 1 2876976 2876976 1 1 1 1 1 4293920 1 1 4431122 L 5529844 1 1 8465574 1 3689455 2640880 1 1 683528 1 1 4359175 1 1 4598128 N 1 L 2497180 1 1 9836358 1 2644930 2644930 1 1 1 1 1 2766257 1 1 4913662 L 2221513 1 1 9674599 1 3456715 2408137 1 1 1291323 1 1 2894441 1 1 4993282 N 0 N 1 L 5913652 1 1 7034350 1 2058687 5310797 1 1 1 3536063 1 4947758 1 1 4656033 L 5913652 1 1 7034350 1 2058687 5310797 1 1 1 3536063 1 4947758 1 1 4656033 N 1 L 2711944 1 1 8057799 1 1822053 5125066 1 1 1 4199732 1 3308470 1 1 5234552 L 2711944 1 1 8057799 1 1822053 5125066 1 1 1 4199732 1 3308470 1 1 5234552 N 2 N 0 N 1 L 5913649 1 1 7034353 1 5310798 2058687 1 1 3536061 1 1 4947759 1 1 4656032 L 5913649 1 1 7034353 1 5310798 2058687 1 1 3536061 1 1 4947759 1 1 4656032 N 1 L 2711944 1 1 8057799 1 5125065 1822053 1 1 4199726 1 1 3308474 1 1 5234549 L 2711944 1 1 8057799 1 5125065 1822053 1 1 4199726 1 1 3308474 1 1 5234549 N 0 L 3515503 1 1 6750318 1 4647949 4647949 1 1 3575358 3575356 1 4509003 1 1 5420776 L 1910324 1 1 7264295 1 4542327 4542327 1 1 3786706 3786704 1 3689210 1 1 5712375 N 1 N 2 N 0 N 1 L 1 1 1 10485761 1 2420627 2420627 1 1 300868 300868 1 1119615 1 1 5511728 L 1 1 1 10049666 1 2995560 2224723 1 1 1388015 1 1 1226158 1 1 5636643 N 1 L 1 1 1 9886581 1 2395118 2395118 1 1 693519 693516 1 1 1 1 5852418 L 1 1 1 9886581 1 2395118 2395118 1 1 693519 693516 1 1 1 1 5852418 N 0 N 1 L 1 1 1 8838647 1 1597459 4922901 1 1 1 4872617 1 1652135 1 1 5832410 L 1 1 1 8838647 1 1597459 4922901 1 1 1 4872617 1 1652135 1 1 5832410 L 1 1 1 8269226 1 1562711 4743922 1 1 1 5545094 1 1 1 1 6428553 N 2 N 0 N 1 L 1 1 1 8838645 1 4922901 1597460 1 1 4872614 1 1 1652136 1 1 5832416 L 1 1 1 8838645 1 4922901 1597460 1 1 4872614 1 1 1652136 1 1 5832416 L 1 1 1 8269226 1 4743922 1562711 1 1 5545116 1 1 1 1 1 6428550 N 0 L 1 1 1 7641807 1 4329890 4329890 1 1 4209508 4209508 1 2049410 1 1 6295800 L 1 1 1 7361403 1 4257975 4257975 1 1 4420918 4420916 1 1229497 1 1 6587537 N 1 N 2 N 0 N 1 N 2 N 0 L 1 4530140 4530140 9251164 3831011 1 1 1 1 1 1 1 1 3180128 3180128 3280377 L 1 4530140 4530140 9251164 3831011 1 1 1 1 1 1 1 1 3180128 3180128 3280377 N 0 L 1 5167175 1 9999339 3489137 1 1 1 1 1 1 0 1 3699909 1 4244069 L 1 4891580 1 9837531 4203919 1 1 1 1 1 1 1 1 3788738 1 4443761 N 2 N 0 L 1 1 5167176 9999338 3489137 1 1 1 1 1 1 0 1 1 3699909 4244069 L 1 1 4891580 9837531 4203919 1 1 1 1 1 1 1 1 1 3788738 4443762 N 0 L 1 1 1 11384540 2934629 1 1 1 1 1 1 1 1 275273 275273 5457462 L 1 1 1 11084949 3668282 1 1 1 810218 1 1 1 1 385613 385613 5578710 N 1 N 2 N 0 L 1 4222095 4222095 7982316 6396707 1 1 1 1835007 1 1 1 1 3555649 3555649 3827062 L 1 4222095 4222095 7982316 6396707 1 1 1 1835007 1 1 1 1 3555649 3555649 3827062 N 0 L 1 5116030 1 8342719 5829497 1 1 1 2776424 1 1 1 1 4270810 76329 4787809 L 1 5116030 1 8342719 5829497 1 1 1 2776424 1 1 1 1 4270810 76329 4787809 N 2 N 0 L 1 1 5116030 8342719 5829497 1 1 1 2776423 1 1 1 1 76328 4270811 4787809 L 1 1 5116030 8342719 5829497 1 1 1 2776423 1 1 1 1 76328 4270811 4787809 N 0 L 1 1 1 9727182 5331161 1 1 1 4076137 1 1 1 1 777615 777615 5797336 L 1 1 1 9370334 5997611 1 1 1 5405301 1 1 1 1 908294 908294 5870187 N 0 N 1 N 2 N 0 L 1 4064629 1 9352228 2759930 1 2759929 1 1 1 1 1 1 3603390 1 4591244 N 1 L 1 3788947 1 9190490 3571716 1 2523137 1 1028959 1 1 1 1 3720790 1 4692533 L 1 3788947 1 9190490 3571716 1 2523137 1 1028959 1 1 1 1 3720790 1 4692533 N 0 L 1 4319324 1 7539383 1940813 1 5216827 1 1 1 3863433 1 1 4136623 1 4935739 N 1 L 1 4143475 1 7291895 2762011 1 4921925 1 1 1 4157655 1 1 4191392 1 5063798 L 1 4143475 1 7291895 2762011 1 4921925 1 1 1 4157655 1 1 4191392 1 5063798 N 2 N 0 L 1 1 1 10186150 2370436 1 2370436 1 476718 1 476718 1 1 298417 1 5806629 N 1 L 1 1 1 10049666 2995562 1 2224722 1 1388012 1 1 1 1 1226159 1 5636642 L 1 1 1 9725748 2851606 1 2184247 1 1600505 1 1 1 1 402340 1 5935130 N 0 L 1 1 1 8547133 1553378 1 4805864 1 1 1 5209061 1 1 824059 1 6131471 N 1 L 1 1 1 8210810 2381883 1 4507302 1 125003 1 5442245 1 1 892236 1 6265403 L 1 1 1 8210810 2381883 1 4507302 1 125003 1 5442245 1 1 892236 1 6265403 N 1 N 2 N 0 N 1 L 1 4495192 1 7786843 4463132 1 2168200 1 2531485 1 1 1 1 3995130 1 4851709 L 1 2887797 1 8305283 4371388 1 2049432 1 2867961 1 1 1 1 3167336 1 5150971 N 1 L 1 4143475 1 7291894 5970501 1 1713435 1 5196034 1 1 1 1 4280713 1 5022450 L 1 4143475 1 7291894 5970501 1 1713435 1 5196034 1 1 1 1 4280713 1 5022450 N 0 L 1 3515498 1 6750322 4647950 1 4647951 1 3575352 1 3575349 1 1 4509016 1 5420758 L 1 3515498 1 6750322 4647950 1 4647951 1 3575352 1 3575349 1 1 4509016 1 5420758 N 2 N 0 N 1 L 1 1 1 9175530 4175271 1 1819870 1 3540979 1 1 1 1 1512057 1 5749874 L 1 1 1 8883487 4055864 1 1773428 1 3877592 1 1 1 1 684558 1 6049477 N 1 L 1 1 1 8210838 5555881 1 1333290 1 6541378 1 1 1 1 967057 1 6217048 L 1 1 1 8210838 5555881 1 1333290 1 6541378 1 1 1 1 967057 1 6217048 N 0 N 1 L 1 1 1 7538190 4038872 1 3910180 1 3339784 1 4405381 1 1 1129764 1 6448914 L 1 1 1 7538190 4038872 1 3910180 1 3339784 1 4405381 1 1 1129764 1 6448914 L 1 1 1 7361399 4257975 1 4257976 1 4420920 1 4420914 1 1 1229497 1 6587537 N 2 N 0 N 1 N 2 N 0 L 1 1 4064629 9352228 2759930 2759930 1 1 1 1 1 1 1 1 3603391 4591243 N 1 L 1 1 3788944 9190493 3571716 2523137 1 1 1028958 1 1 1 1 1 3720787 4692537 L 1 1 3788944 9190493 3571716 2523137 1 1 1028958 1 1 1 1 1 3720787 4692537 N 0 L 1 1 1 10186158 2370407 2370407 1 1 476718 476718 1 1 1 1 298417 5806628 N 1 L 1 1 1 9725744 2851602 2184252 1 1 1600509 2 1 1 1 1 402340 5935130 L 1 1 1 9332422 2676230 2676230 1 1 1173645 1173644 1 1 1 1 518666 6032688 N 2 N 0 L 1 1 4319324 7539383 1940813 5216827 1 1 1 3863434 1 1 1 1 4136623 4935740 N 1 L 1 1 4143475 7291895 2762011 4921925 1 1 1 4157656 1 1 1 1 4191392 5063798 L 1 1 4143475 7291895 2762011 4921925 1 1 1 4157656 1 1 1 1 4191392 5063798 N 0 L 1 1 1 8547133 1553377 4805864 1 1 1 5209060 1 1 1 1 824059 6131471 N 1 L 1 1 1 8210809 2381883 4507302 1 1 125004 5442243 1 1 1 1 892236 6265403 L 1 1 1 8210809 2381883 4507302 1 1 125004 5442243 1 1 1 1 892236 6265403 N 1 N 2 N 0 N 1 L 1 1 4495192 7786844 4463133 2168200 1 1 2531487 1 1 1 1 1 3995130 4851710 L 1 1 4495192 7786844 4463133 2168200 1 1 2531487 1 1 1 1 1 3995130 4851710 N 1 L 1 1 4143475 7291894 5970501 1713435 1 1 5196035 1 1 1 1 1 4280713 5022451 L 1 1 4143475 7291894 5970501 1713435 1 1 5196035 1 1 1 1 1 4280713 5022451 N 0 N 1 L 1 1 1 8883444 4055848 1773458 1 1 3877622 1 1 1 1 1 684560 6049459 L 1 1 1 8547146 3757299 2601946 1 1 3863503 614780 1 1 1 1 773474 6173646 N 1 L 1 1 1 8210843 5555881 1333288 1 1 6541378 1 1 1 1 1 967057 6217048 L 1 1 1 8210843 5555881 1333288 1 1 6541378 1 1 1 1 1 967057 6217048 N 2 N 0 L 1 1 3515493 6750329 4647951 4647952 1 1 3575340 3575338 1 1 1 1 4509041 5420727 L 1 1 3515493 6750329 4647951 4647952 1 1 3575340 3575338 1 1 1 1 4509041 5420727 N 0 N 1 L 1 1 1 7538190 4038871 3910180 1 1 3339784 4405381 1 1 1 1 1129764 6448914 L 1 1 1 7538190 4038871 3910180 1 1 3339784 4405381 1 1 1 1 1129764 6448914 L 1 1 1 7361396 4257975 4257976 1 1 4420919 4420915 1 1 1 1 1229497 6587537 N 0 N 1 N 2 N 0 L 1 1 1 8987799 2030262 2030262 2030262 1 1004902 1004902 1004902 1 1 1 1 6015711 N 1 L 1 1 1 8373757 1992207 1914040 1914040 1 1722425 634562 634562 1 1 1 1 6131582 L 1 1 1 8171169 2264863 2264863 1747381 1 1836547 1836547 260604 1 1 1 1 6277109 N 0 N 1 L 1 1 1 7709203 516285 1564869 4603000 1 1 1 6051661 1 1 1 1 6352859 L 1 1 1 7709203 516285 1564869 4603000 1 1 1 6051661 1 1 1 1 6352859 N 1 L 1 1 1 7059382 2262844 1214268 4098256 1 973406 1 6142327 1 1 1 1 6564254 L 1 1 1 7059382 2262844 1214268 4098256 1 973406 1 6142327 1 1 1 1 6564254 N 2 N 0 N 1 L 1 1 1 7709203 516285 4603000 1564869 1 1 6051660 1 1 1 1 1 6352859 L 1 1 1 7709203 516285 4603000 1564869 1 1 6051660 1 1 1 1 1 6352859 N 1 L 1 1 1 7059382 2262844 4098256 1214268 1 973402 6142324 1 1 1 1 1 6564253 L 1 1 1 7059382 2262844 4098256 1214268 1 973402 6142324 1 1 1 1 1 6564253 N 0 L 1 1 1 6280403 698703 4134301 4134301 1 1 5200823 5200823 1 1 1 1 6955400 L 1 1 1 6280403 698703 4134301 4134301 1 1 5200823 5200823 1 1 1 1 6955400 N 1 N 2 N 0 N 1 L 1 1 1 7709232 3554449 1564849 1564849 1 5000712 1 1 1 1 1 1 6343819 L 1 1 1 7384296 3302054 2438140 1389564 1 4557636 1466121 1 1 1 1 1 6454357 N 1 L 1 1 1 7059351 5146805 1214284 1214284 1 7673363 1 1 1 1 1 1 6547316 L 1 1 1 7059351 5146805 1214284 1214284 1 7673363 1 1 1 1 1 1 6547316 N 0 L 1 1 1 6280403 4134301 698703 4134301 1 5200819 1 5200818 1 1 1 1 6955397 L 1 1 1 6280403 4134301 698703 4134301 1 5200819 1 5200818 1 1 1 1 6955397 N 2 N 0 L 1 1 1 6280404 4134301 4134301 698703 1 5200820 5200820 1 1 1 1 1 6955398 L 1 1 1 6280404 4134301 4134301 698703 1 5200820 5200820 1 1 1 1 1 6955398 N 0 L 1 1 1 5096606 3594089 3594089 3594089 1 4541921 4541920 4541920 1 1 1 1 7412804 L 1 1 1 5096606 3594089 3594089 3594089 1 4541921 4541920 4541920 1 1 1 1 7412804"

theorem cert_ok : certOK (215 / 871) (1 / 2 ^ 24) (certTrees certData) = true := by native_decide

/-- **Interface deliverable** (INTERFACE.md): every direction T u, u on the surface of the cube, is good for
the 11 vertex Gram matrices with D = 215/871. -/
theorem cover_1957 : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
    DirGood (vertR (215 / 871)) (Tmat.mulVec u) := by
  have h := certOK_sound (D := 215 / 871) (η := 1 / 2 ^ 24) (by norm_num) (certTrees certData) cert_ok
  have e : (((215 / 871 : ℚ)) : ℝ) = 215 / 871 := by norm_num
  rw [e] at h
  exact h

end P7Chk

#print axioms P7Chk.cover_1957
#print axioms P7Chk.Tmat_surj

/-! ## Assembly: P7Cell 1957/5000 -/

theorem P7Cell_final : P7Red.P7Cell (1957/5000) :=
  P7Red.P7Cell_of_dirGood (1957/5000) (215/871) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (P7Red.dirGood_of_cover _ P7Chk.Tmat P7Chk.Tmat_surj P7Chk.cover_1957)

#print axioms P7Cell_final
