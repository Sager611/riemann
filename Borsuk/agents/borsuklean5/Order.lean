import Tangent
import Mathlib.Algebra.Order.Rearrangement
import Mathlib.Data.Fin.Tuple.Sort

noncomputable section
namespace Five
open Set Equiv

def gaps (x : P) (t : ℝ) : P := ![x 0-x 1,x 1-x 2,x 2-x 3,t]
def order (x : P) : Perm (Fin 4) := Tuple.sort (fun i => -x i)
def sorted (x : P) := x ∘ order x
def sigma (top : Bool) : Perm (Fin 4) :=
  if top then swap 1 3 else (swap 0 3).trans (swap 1 2)

lemma mono (x : P) : Antitone (sorted x) := by
  intro i j h
  have he := Tuple.monotone_sort (fun k => -x k) h
  exact neg_le_neg_iff.mp he

lemma sorted_sum {x : P} (h : ∑ i, x i = 0) : ∑ i, sorted x i = 0 :=
  (Equiv.sum_comp (order x) x).trans h

lemma show_sorted {x : P} (h : ∑ i, x i = 0) (t : ℝ) (i : Fin 4) :
    coords (gaps x t) i.castSucc = x i := by
  rw [Fin.sum_univ_four] at h
  fin_cases i <;> simp [coords,gaps] <;> linarith

lemma show_rev {x : P} (h : ∑ i, x i = 0) (t : ℝ) (i : Fin 4) (top : Bool) :
    rev top (coords (gaps x t)) i.castSucc = x (sigma top i) := by
  rw [Fin.sum_univ_four] at h
  cases top <;> fin_cases i <;> simp [rev,coords,gaps,sigma,swap_apply_def] <;> linarith

lemma show_energy {x : P} (h : ∑ i, x i = 0) (t : ℝ) :
    energy (gaps x t) = (∑ i, x i^2) + t^2 := by
  rw [energy,Fin.sum_univ_castSucc]
  simp only [show_sorted h]
  rfl

lemma sigma_anti (top : Bool) (x y : P) (hx : Antitone x) (hy : Antitone y)
    (ρ : Perm (Fin 4)) (hρ : top → ρ 0 = 0) :
    ∑ i, x i * y (sigma top i) ≤ ∑ i, x i * y (ρ i) := by
  let σ := ρ.trans (sigma top).symm
  let u := y ∘ sigma top
  have hu : ∀ i, u (σ i) = y (ρ i) := by simp [u,σ]
  cases top
  · have hm : Monotone u := by
      intro i j h
      apply hy
      fin_cases i <;> fin_cases j <;> first | decide | simp at *
    have ha : Antivary x u := fun _ _ h => hx (le_of_not_gt (fun e => h.not_ge (hm e.le)))
    simpa only [hu,u,Function.comp_apply] using (ha.sum_mul_le_sum_mul_comp_perm (σ := σ))
  have hs : σ 0 = 0 := by
    have he := hρ rfl
    simp [σ,he,sigma,swap_apply_def]
  let S := Finset.univ.erase (0 : Fin 4)
  have ho : MonotoneOn u S := by
    intro i hi j hj h
    apply hy
    have h₁ := (Finset.mem_erase.mp hi).1
    have h₂ := (Finset.mem_erase.mp hj).1
    fin_cases i <;> fin_cases j <;> first | decide | simp at *
  have ha : AntivaryOn x u S :=
    fun _ hi _ hj h => hx (le_of_not_gt (fun e => h.not_ge (ho hj hi e.le)))
  have ht : {i | σ i ≠ i} ⊆ (S : Set (Fin 4)) := by
    intro i hi
    exact Finset.mem_erase.mpr ⟨fun h => hi (h ▸ hs),Finset.mem_univ _⟩
  have hh := ha.sum_mul_le_sum_mul_comp_perm ht
  have H : ∑ i, x i * u i ≤ ∑ i, x i * u (σ i) := by
    rw [← Finset.sum_erase_add _ _ (Finset.mem_univ 0),← Finset.sum_erase_add
      Finset.univ (fun i => x i * u (σ i)) (Finset.mem_univ 0),hs]
    exact add_le_add_left hh _
  simpa only [hu,u,Function.comp_apply] using H

lemma rearrange (top : Bool) (x y : P) (t u : ℝ) (hx : ∑ i, x i = 0) (hy : ∑ i, y i = 0)
    (he : top → order x 0 = order y 0) :
    (∑ i, (x i - y i)^2) + (t-u)^2 ≤ ds top (gaps (sorted x) t) (gaps (sorted y) u) := by
  let ρ := (order x).trans (order y).symm
  have hρ : top → ρ 0 = 0 := by intro h;simp [ρ,he h]
  have h := sigma_anti top (sorted x) (sorted y) (mono _) (mono _) ρ hρ
  have ha : ∀ i, sorted y (ρ i) = y (order x i) := by simp [sorted,ρ]
  have h' : (∑ i,sorted x i*sorted y (sigma top i)) ≤ ∑ i,sorted x i*y (order x i) := by
    apply le_trans h
    apply Finset.sum_le_sum
    intro i _; exact (congrArg (fun z => sorted x i*z) (ha i)).le
  rw [ds,sqDist,Fin.sum_univ_castSucc (n := 4)]
  simp only [show_sorted (sorted_sum hx),show_rev (sorted_sum hy)]
  have heq : coords (gaps (sorted x) t) (Fin.last 4) -
      rev top (coords (gaps (sorted y) u)) (Fin.last 4) = t-u := by cases top <;> rfl
  rw [heq, ← Equiv.sum_comp (order x) (fun i => (x i-y i)^2)]
  have h₁ := Equiv.sum_comp (sigma top) (fun i => sorted y i ^ 2)
  have h₂ := (Equiv.sum_comp ρ (fun i => sorted y i ^ 2))
  simp only [ha] at h₂
  simp only [sub_sq, Finset.sum_add_distrib,Finset.sum_sub_distrib,
    mul_assoc,← Finset.mul_sum]
  change (∑ i, sorted x i ^2) - 2* (∑ i,sorted x i*y (order x i)) + _ + _ ≤ _
  linarith only [h',h₁,h₂]

end Five
