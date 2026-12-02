import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.LinearCombination

/-! # Cube-face boxes and multilinear corner weights (agent lean7)

Verbatim copies of lean6's T4Chk box machinery (T4Cell_0369.lean, namespace T4Chk), so that the DR checkers and their
certificate modules import only Mathlib and this file. -/

namespace L7B

structure V3 where
  x0 : ℚ
  x1 : ℚ
  x2 : ℚ

/-- A point u of ℝ⁴ (cube coordinates). -/
structure U4 where
  x0 : ℚ
  x1 : ℚ
  x2 : ℚ
  x3 : ℚ


def cs0 : Fin 8 → ℚ := ![-1, 1, -1, 1, -1, 1, -1, 1]
def cs1 : Fin 8 → ℚ := ![-1, -1, 1, 1, -1, -1, 1, 1]
def cs2 : Fin 8 → ℚ := ![-1, -1, -1, -1, 1, 1, 1, 1]

def corner (c σ : V3) (i : Fin 8) : V3 :=
  ⟨c.x0 + cs0 i * σ.x0, c.x1 + cs1 i * σ.x1, c.x2 + cs2 i * σ.x2⟩

/-- The point of the face u_k = s with free coordinates c. -/
def insQ (k : Fin 4) (s : ℚ) (c : V3) : U4 :=
  match k with
  | 0 => ⟨s, c.x0, c.x1, c.x2⟩
  | 1 => ⟨c.x0, s, c.x1, c.x2⟩
  | 2 => ⟨c.x0, c.x1, s, c.x2⟩
  | 3 => ⟨c.x0, c.x1, c.x2, s⟩

def cL (ax : Fin 3) (c σ : V3) : V3 :=
  match ax with
  | 0 => ⟨c.x0 - σ.x0 / 2, c.x1, c.x2⟩
  | 1 => ⟨c.x0, c.x1 - σ.x1 / 2, c.x2⟩
  | 2 => ⟨c.x0, c.x1, c.x2 - σ.x2 / 2⟩
def cR (ax : Fin 3) (c σ : V3) : V3 :=
  match ax with
  | 0 => ⟨c.x0 + σ.x0 / 2, c.x1, c.x2⟩
  | 1 => ⟨c.x0, c.x1 + σ.x1 / 2, c.x2⟩
  | 2 => ⟨c.x0, c.x1, c.x2 + σ.x2 / 2⟩
def sH (ax : Fin 3) (σ : V3) : V3 :=
  match ax with
  | 0 => ⟨σ.x0 / 2, σ.x1, σ.x2⟩
  | 1 => ⟨σ.x0, σ.x1 / 2, σ.x2⟩
  | 2 => ⟨σ.x0, σ.x1, σ.x2 / 2⟩


noncomputable def U4.vec (u : U4) : Fin 4 → ℝ := ![(u.x0 : ℝ), u.x1, u.x2, u.x3]
noncomputable def V3.vec (c : V3) : Fin 3 → ℝ := ![(c.x0 : ℝ), c.x1, c.x2]

noncomputable def insR (k : Fin 4) (s : ℝ) (x : Fin 3 → ℝ) : Fin 4 → ℝ :=
  match k with
  | 0 => ![s, x 0, x 1, x 2]
  | 1 => ![x 0, s, x 1, x 2]
  | 2 => ![x 0, x 1, s, x 2]
  | 3 => ![x 0, x 1, x 2, s]

/-- Free coordinates of u on the face k. -/
def freeR (k : Fin 4) (u : Fin 4 → ℝ) : Fin 3 → ℝ :=
  match k with
  | 0 => ![u 1, u 2, u 3]
  | 1 => ![u 0, u 2, u 3]
  | 2 => ![u 0, u 1, u 3]
  | 3 => ![u 0, u 1, u 2]


theorem insQ_vec (k : Fin 4) (s : ℚ) (c : V3) : (insQ k s c).vec = insR k (s : ℝ) c.vec := by
  funext m
  fin_cases k <;> fin_cases m <;> simp [insQ, insR, U4.vec, V3.vec]

theorem insR_eq (k : Fin 4) (u : Fin 4 → ℝ) : insR k (u k) (freeR k u) = u := by
  funext m
  fin_cases k <;> fin_cases m <;> rfl

theorem freeR_bound (k : Fin 4) (u : Fin 4 → ℝ) (hu : ∀ j, |u j| ≤ 1) (i : Fin 3) : |freeR k u i| ≤ 1 := by
  fin_cases k <;> fin_cases i <;> exact hu _


theorem fac_nonneg (s t : ℝ) (hs : s = 1 ∨ s = -1) (ht : |t| ≤ 1) : 0 ≤ (1 + s * t) / 2 := by
  have h := abs_le.mp ht
  rcases hs with h' | h' <;> rw [h'] <;> linarith [h.1, h.2]

theorem cs0_pm (i : Fin 8) : ((cs0 i : ℚ) : ℝ) = 1 ∨ ((cs0 i : ℚ) : ℝ) = -1 := by
  fin_cases i <;> simp [cs0]
theorem cs1_pm (i : Fin 8) : ((cs1 i : ℚ) : ℝ) = 1 ∨ ((cs1 i : ℚ) : ℝ) = -1 := by
  fin_cases i <;> simp [cs1]
theorem cs2_pm (i : Fin 8) : ((cs2 i : ℚ) : ℝ) = 1 ∨ ((cs2 i : ℚ) : ℝ) = -1 := by
  fin_cases i <;> simp [cs2]

theorem box_weights (c σ : V3) (x : Fin 3 → ℝ) (h0 : (0:ℝ) < σ.x0) (h1 : (0:ℝ) < σ.x1) (h2 : (0:ℝ) < σ.x2)
    (hx0 : |x 0 - c.x0| ≤ σ.x0) (hx1 : |x 1 - c.x1| ≤ σ.x1) (hx2 : |x 2 - c.x2| ≤ σ.x2) :
    ∃ lam : Fin 8 → ℝ, (∀ i, 0 ≤ lam i) ∧ ∑ i, lam i = 1 ∧ ∀ j, ∑ i, lam i * (corner c σ i).vec j = x j := by
  have a0 : |(x 0 - c.x0) / σ.x0| ≤ 1 := by rw [abs_div, abs_of_pos h0, div_le_one h0]; exact hx0
  have a1 : |(x 1 - c.x1) / σ.x1| ≤ 1 := by rw [abs_div, abs_of_pos h1, div_le_one h1]; exact hx1
  have a2 : |(x 2 - c.x2) / σ.x2| ≤ 1 := by rw [abs_div, abs_of_pos h2, div_le_one h2]; exact hx2
  have n0 := h0.ne'
  have n1 := h1.ne'
  have n2 := h2.ne'
  refine ⟨fun i => (1 + (cs0 i : ℝ) * ((x 0 - c.x0) / σ.x0)) / 2 * ((1 + (cs1 i : ℝ) * ((x 1 - c.x1) / σ.x1)) / 2)
      * ((1 + (cs2 i : ℝ) * ((x 2 - c.x2) / σ.x2)) / 2), fun i => ?_, ?_, fun j => ?_⟩
  · exact mul_nonneg (mul_nonneg (fac_nonneg _ _ (cs0_pm i) a0) (fac_nonneg _ _ (cs1_pm i) a1))
      (fac_nonneg _ _ (cs2_pm i) a2)
  · simp [Fin.sum_univ_eight, cs0, cs1, cs2]
    ring
  · fin_cases j <;> simp [Fin.sum_univ_eight, cs0, cs1, cs2, corner, V3.vec] <;> field_simp <;> ring

theorem insR_avg (k : Fin 4) (s : ℝ) (lam : Fin 8 → ℝ) (hl1 : ∑ i, lam i = 1) (y : Fin 8 → Fin 3 → ℝ)
    (x : Fin 3 → ℝ) (hx : ∀ j, ∑ i, lam i * y i j = x j) :
    insR k s x = fun m => ∑ i, lam i * insR k s (y i) m := by
  have hs : s = ∑ i, lam i * s := by rw [← Finset.sum_mul, hl1, one_mul]
  have e0 := (hx 0).symm
  have e1 := (hx 1).symm
  have e2 := (hx 2).symm
  funext m
  fin_cases k <;> fin_cases m <;> first | exact hs | exact e0 | exact e1 | exact e2

theorem mulVec_avg {ι : Type*} [Fintype ι] (T : Matrix (Fin 4) (Fin 4) ℝ) (lam : ι → ℝ)
    (v : ι → Fin 4 → ℝ) : T.mulVec (fun m => ∑ i, lam i * v i m) = fun m => ∑ i, lam i * T.mulVec (v i) m := by
  funext m
  simp only [Matrix.mulVec, dotProduct, Finset.mul_sum]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring


theorem wavg_neg (lam : Fin 8 → ℝ) (hl0 : ∀ i, 0 ≤ lam i) (hl1 : ∑ i, lam i = 1) (x : Fin 8 → ℝ)
    (hx : ∀ i, x i < 0) : ∑ i, lam i * x i < 0 := by
  obtain ⟨i₀, hi₀⟩ := Finite.exists_max x
  have h1 : ∑ i, lam i * x i ≤ ∑ i, lam i * x i₀ :=
    Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hi₀ i) (hl0 i)
  rw [← Finset.sum_mul, hl1, one_mul] at h1
  linarith [hx i₀]


end L7B
