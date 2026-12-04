import LNThmB

/-! # Barycentric toolkit for a unit regular simplex in ℝⁿ (agent lean58)

For v₀, …, v_n pairwise at distance 1: pt v λ = Σ λ_i v_i; for Σλ = Σμ = 1,
2|pt λ - pt μ|² = |λ - μ|² (dist_pt), 2|pt λ - v_j|² = |λ|² - 2λ_j + 1 (dist_pt_v); every point is pt v λ for a unique λ
with Σλ = 1 (exists_pt, pt_inj). The nearest-vertex cell of v_j inside all unit balls (InCell) is, in coordinates,
InP n (λ ∘ swap 0 j) (inP_of_cell). -/

open scoped InnerProductSpace

namespace Borsuk58
namespace Bary

variable {n : ℕ}

/-- The point with barycentric coordinates λ. -/
def pt (v : Fin (n + 1) → E n) (l : Fin (n + 1) → ℝ) : E n := ∑ i, l i • v i

/-- Nearest-vertex cell of v_j inside all unit balls B(v_i, 1). -/
def InCell (v : Fin (n + 1) → E n) (j : Fin (n + 1)) (x : E n) : Prop :=
  (∀ i, dist x (v i) ≤ 1) ∧ ∀ i, dist x (v j) ≤ dist x (v i)

theorem pt_sub (v : Fin (n + 1) → E n) (l : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) :
    pt v l - v 0 = ∑ k : Fin n, l k.succ • (v k.succ - v 0) := by
  have h1 : pt v l - v 0 = ∑ i, l i • (v i - v 0) := by
    simp only [pt, smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hl, one_smul]
  rw [h1, Fin.sum_univ_succ, sub_self, smul_zero, zero_add]

theorem pt_single (v : Fin (n + 1) → E n) (j : Fin (n + 1)) :
    pt v (fun i => if i = j then 1 else 0) = v j := by
  simp [pt, ite_smul, Finset.sum_ite_eq']

section Simplex

variable (v : Fin (n + 1) → E n) (hv : ∀ i j, i ≠ j → dist (v i) (v j) = 1)
include hv

theorem dist_pt (l m : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) (hm : ∑ i, m i = 1) :
    2 * dist (pt v l) (pt v m) ^ 2 = ∑ i, (l i - m i) ^ 2 := by
  have hsub : pt v l - pt v m = ∑ k : Fin n, (l k.succ - m k.succ) • (v k.succ - v 0) := by
    calc pt v l - pt v m = (pt v l - v 0) - (pt v m - v 0) := by abel
      _ = _ := by
        rw [pt_sub v l hl, pt_sub v m hm, ← Finset.sum_sub_distrib]
        simp only [sub_smul]
  rw [dist_eq_norm, hsub, Reg.norm_comb v hv (fun k => l k.succ - m k.succ),
    Fin.sum_univ_succ (f := fun i => (l i - m i) ^ 2)]
  have hs : ∑ k : Fin n, (l k.succ - m k.succ) = m 0 - l 0 := by
    have h1 := hl
    have h2 := hm
    rw [Fin.sum_univ_succ] at h1 h2
    rw [Finset.sum_sub_distrib]; linarith
  rw [hs]; ring

theorem dist_pt_v (l : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) (j : Fin (n + 1)) :
    2 * dist (pt v l) (v j) ^ 2 = ∑ i, l i ^ 2 - 2 * l j + 1 := by
  have hm : ∑ i, (fun i => if i = j then (1 : ℝ) else 0) i = 1 := by simp
  have h := dist_pt v hv l (fun i => if i = j then 1 else 0) hl hm
  rw [pt_single] at h
  rw [h]
  have e : ∀ i, (l i - (if i = j then (1 : ℝ) else 0)) ^ 2 = l i ^ 2 + (if i = j then 1 - 2 * l i else 0) := by
    intro i; split_ifs <;> ring
  rw [Finset.sum_congr rfl (fun i _ => e i), Finset.sum_add_distrib, Finset.sum_ite_eq']
  simp only [Finset.mem_univ, ite_true]
  ring

theorem exists_pt (hn : 0 < n) (x : E n) : ∃ l : Fin (n + 1) → ℝ, ∑ i, l i = 1 ∧ pt v l = x := by
  obtain ⟨c, hc⟩ := Reg.coords v hv hn x
  refine ⟨Reg.lam c, ?_, ?_⟩
  · rw [Fin.sum_univ_succ]; simp [Reg.lam]
  · have h1 : ∑ i, Reg.lam c i = 1 := by rw [Fin.sum_univ_succ]; simp [Reg.lam]
    have h2 := pt_sub v (Reg.lam c) h1
    simp only [Reg.lam, Fin.cons_succ] at h2
    rw [hc] at h2
    exact sub_left_injective h2

theorem pt_inj (l m : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) (hm : ∑ i, m i = 1) (h : pt v l = pt v m) :
    l = m := by
  have h1 := dist_pt v hv l m hl hm
  rw [h, dist_self] at h1
  have h2 : ∑ i, (l i - m i) ^ 2 = 0 := by linarith
  funext i
  have := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => sq_nonneg (l i - m i))).mp h2 i (Finset.mem_univ i)
  have := pow_eq_zero_iff two_ne_zero |>.mp this
  linarith

/-- The cell conditions in barycentric coordinates. -/
theorem cell_coords (l : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) (j : Fin (n + 1)) (h : InCell v j (pt v l)) :
    (∀ i, l i ≤ l j) ∧ ∀ i, ∑ k, l k ^ 2 ≤ 1 + 2 * l i := by
  constructor
  · intro i
    have h1 := pow_le_pow_left₀ dist_nonneg (h.2 i) 2
    have e1 := dist_pt_v v hv l hl j
    have e2 := dist_pt_v v hv l hl i
    nlinarith
  · intro i
    have h1 := pow_le_one₀ (n := 2) dist_nonneg (h.1 i)
    have e1 := dist_pt_v v hv l hl i
    nlinarith

/-- Conversely, coordinates satisfying the cell conditions give a point of the cell. -/
theorem cell_of_coords (l : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) (j : Fin (n + 1))
    (hmax : ∀ i, l i ≤ l j) (hball : ∀ i, ∑ k, l k ^ 2 ≤ 1 + 2 * l i) : InCell v j (pt v l) := by
  constructor
  · intro i
    have e1 := dist_pt_v v hv l hl i
    have : dist (pt v l) (v i) ^ 2 ≤ 1 := by linarith [hball i]
    nlinarith [dist_nonneg (x := pt v l) (y := v i)]
  · intro i
    have e1 := dist_pt_v v hv l hl j
    have e2 := dist_pt_v v hv l hl i
    have : dist (pt v l) (v j) ^ 2 ≤ dist (pt v l) (v i) ^ 2 := by linarith [hmax i]
    exact (pow_le_pow_iff_left₀ dist_nonneg dist_nonneg two_ne_zero).mp this

end Simplex

/-- Relabelling: the cell of v_j in coordinates λ is the cell of v₀ in coordinates λ ∘ swap 0 j. -/
theorem inP_swap (l : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) (j : Fin (n + 1)) (hmax : ∀ i, l i ≤ l j)
    (hball : ∀ i, ∑ k, l k ^ 2 ≤ 1 + 2 * l i) : ThmA.InP n (fun i => l (Equiv.swap 0 j i)) := by
  have hsq : ∑ i, (l (Equiv.swap 0 j i)) ^ 2 = ∑ i, l i ^ 2 :=
    Equiv.sum_comp (Equiv.swap 0 j) (fun i => l i ^ 2)
  refine ⟨?_, ?_, ?_⟩
  · rw [Equiv.sum_comp (Equiv.swap 0 j) l]; exact hl
  · intro i; simp only [Equiv.swap_apply_left]; exact hmax _
  · intro i; rw [hsq]; exact hball _

end Bary
end Borsuk58

#print axioms Borsuk58.Bary.dist_pt
#print axioms Borsuk58.Bary.exists_pt
#print axioms Borsuk58.Bary.pt_inj
#print axioms Borsuk58.Bary.cell_coords
#print axioms Borsuk58.Bary.inP_swap
