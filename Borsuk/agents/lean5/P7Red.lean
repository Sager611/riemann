import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.LinearCombination

/-! # P7Red — the mathematical reduction of `P7Cell r₀` to a direction cover (agent lean5)

Interface: Borsuk/agents/lean4/p7lean/INTERFACE.md (FROZEN v1). The shared header below is verbatim.
Deliverables (exact INTERFACE signatures): `P7Red.P7Cell_of_dirGood`, `P7Red.dirGood_of_cover`.

`P7Cell r₀` (= lean4's `Settle4.P7Cell`, Borsuk4Obligations.lean) follows from
* `3/8 < r₀`, `0 < D < 1`, `2 - 5 r₀ ≤ D (3 r₀ - 1)` (LEAN_CERT H1: D ≥ d_max(r₀) = (2 - 5r₀)/(3r₀ - 1));
* `DirGood (vertR D) d` for every direction d ≠ 0: valid multipliers (ν₁, θ₁) for d and (ν₂, θ₂) for -d,
  SHARED by the 11 vertex Gram matrices E_v = `vertR D v` of Δ = conv{0, D e_k}, and vectors c_v with
  c_vᵀ E_v c_v ≤ 1 and G(E_v; d, ν₁, θ₁) + G(E_v; -d, ν₂, θ₂) < c_vᵀ E_v d (the per-patch inequality, LEAN_CERT S9;
  lean4's checker: c_v = d₀/n_v, n_v = sqrtUp(d₀ᵀE_v d₀)).
`dirGood_of_cover` reduces "every d ≠ 0" to the boundary of the cube [-1, 1]⁴ under a surjective T.
Generalization (not part of INTERFACE v1): `DirGoodB` also admits a side with ω = d + ν - 2θ = 0 and Θ ≥ 0
(p7cert's rule B, G = ½ Σ max(d_j, 0)); `P7Cell_of_dirGoodB`, `dirGoodB_of_cover`.

Proof (LEAN_CERT.md S1–S11; P7_note.md Lemmas E, R, S, D, V), cell 0 (other cells by relabelling):
S1 Jung identity, S2 total defect Σ s ≤ D, S3 barycentric coordinates β of s in Δ, S4 Gram = Σ β_v E_v and
(1 - D)/2 |x|² ≤ xᵀE_v x, S5 a-coordinates, S6 Lemma D (weak duality, coordinate free), S7 G affine in E (shared
multipliers), S8 replaced by Cauchy–Schwarz + a variance bound (no square roots), S10 cube boundary + homogeneity,
S11 conclusion, compactness ⇒ diam < 1. -/

open scoped InnerProductSpace

namespace P7Red

-- BEGIN SHARED HEADER (Borsuk/agents/lean4/p7lean/INTERFACE.md §1, FROZEN v1, verbatim)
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
-- END SHARED HEADER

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

#print axioms P7Red.P7Cell_of_dirGood
#print axioms P7Red.dirGood_of_cover
#print axioms P7Red.P7Cell_of_dirGoodB
#print axioms P7Red.dirGoodB_of_cover
#print axioms P7Red.Tmat_example_surj
#print axioms P7Red.P7Cell_1957_of_cover

