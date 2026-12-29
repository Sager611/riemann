import Permute
import Label

noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

lemma sorted_gaps (x : P) (t : ℝ) (i : J) (hi : i.val < 3) :
    0 ≤ gaps (sorted x) t i := by
  have h := mono x
  fin_cases i
  · exact sub_nonneg.mpr (h (show (0:J) ≤ 1 by decide))
  · exact sub_nonneg.mpr (h (show (1:J) ≤ 2 by decide))
  · exact sub_nonneg.mpr (h (show (2:J) ≤ 3 by decide))
  simp at hi

def rule (p : J → W) (x : W) := ∀ i, ‖x-p i‖ ≤ 1

structure Context (p : J → W) (e : W) (S : ℝ) (c : Cell) (b : J → J → Coeff) : Prop
    extends Ring4 p S e where
  gramD : Deficit (deficit p)
  row : ∀ i, (∑ j, deficit p i j) ≤ r (freq c)
  total : totalD (deficit p) ≤ r (budget c)
  low : r (minS c) ≤ S
  horiz : horizontal c b = true
  pay : work c b = true

variable {p : J → W} {e : W} {S : ℝ} {c : Cell} {b : J → J → Coeff}
    (m : Context p e S c b)

namespace Context

include m in
lemma reorderCtx (σ : Perm) : Context (p ∘ σ) e S c b := by
  have h := m.gramD
  refine ⟨m.toRing4.perm σ,⟨?_,?_,?_⟩,?_,?_,m.low,m.horiz,m.pay⟩
  · intro i j;rw [permute];exact h.pos _ _
  · intro i;rw [permute];exact h.diag _
  · intro i j;rw [permute,permute];exact h.sym _ _
  · intro i;rw [rows_permute];exact m.row _
  rw [total_permute];exact m.total

abbrev Spec (p : J → W) (c : Cell) := Spectrum (sand (op (deficit p))) (r (freq c))

include m
lemma exists_spec : Nonempty (Spec p c) := by
  obtain ⟨_,h,h',_⟩ := horizontal_data m.horiz
  exact m.gramD.spec m.row (by unfold r;exact_mod_cast (h.trans_lt h'))

lemma bound (s : Spec p c) {k j : J} (hk : k.val < 3) (hj : j.val < 3) :
    (coeff c k j:ℝ)/scale ≤ -2 * ⟪m.toRing4.rotation s (X j),cols p (tail k)⟫ := by
  obtain ⟨h0,h1,_⟩ := horizontal_data m.horiz
  obtain ⟨w,hw,hu,he⟩ := m.gramD.rep (c := c) (by unfold r; exact_mod_cast h0.trans_le h1) m.total
  have hg : (coeff c k j:ℝ)/scale ≤ -Real.sqrt 2 * ⟪X j,
      s.apply Spectrum.root (H0 (tail k)) + s.apply Spectrum.invRoot (vec (op (deficit p)))⟫ := by
    unfold Spec at s
    revert s
    generalize he' : op (deficit p) = A
    intro s'
    rw [← he] at he'
    subst A
    have hl : Law c w s' := by
      refine ⟨by rw [he];exact op_symm m.gramD,hw,hu,by rw [he];exact m.gramD.norm_vec m.row,?_⟩
      have hh : ∀ (Z : Op) (_ : Z = op (deficit p)) (s : Spectrum (sand Z) (r (freq c))),
          ⟪ee,Z ee⟫/2-⟪vec Z,s.apply Spectrum.inv (vec Z)⟫/2 ≤ r (gap c) := by
        intro Z hz s
        subst Z
        rw [m.toRing4.shift_sq s]
        have hl := m.low
        unfold r gap at *
        push_cast
        linarith
      exact hh _ he s'
    exact hl.coefficient m.horiz m.pay hk hj
  rw [← (m.toRing4.rotation s).inner_map_map (X j),m.toRing4.tail_repr,
    real_inner_smul_right] at hg
  linarith only [hg,congrArg (fun t : ℝ => t * ⟪m.toRing4.rotation s (X j),cols p (tail k)⟫)
    (Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2))]

lemma suffix (x : W) (hx : rule p x) (k : J) :
    ‖x‖^2 - 2*⟪x,cols p (tail k)⟫ + S ≤ 1 := by
  have hu (i : J) : ‖x‖^2 - 2*⟪x,p i⟫ + S ≤ 1 := by
    have he := pow_le_pow_left₀ (norm_nonneg _) (hx i) 2
    rw [norm_sub_sq_real,m.sq] at he
    linarith
  rw [col_eq,inner_sum]
  simp only [real_inner_smul_right,Fin.sum_univ_four]
  fin_cases k <;> norm_num [tail,ww] <;> linarith only [hu 0,hu 1,hu 2,hu 3]

def horizontal_coords (s : Spec p c) (x : W) : W := H0 ((m.toRing4.rotation s).symm x)

lemma projection (s : Spec p c) (x : W) :
    x = m.toRing4.rotation s (m.horizontal_coords s x) + ⟪e,x⟫ • e := m.toRing4.split_point s x

lemma energy (s : Spec p c) (x : W) :
    ‖x‖^2 = ‖m.horizontal_coords s x‖^2 + ⟪e,x⟫^2 := by
  let z := (m.toRing4.rotation s).symm x
  have a : ⟪pole,z⟫ = ⟪e,x⟫ := by
    simpa [z,m.toRing4.rot_pole] using ((m.toRing4.rotation s).inner_map_map pole z).symm
  have hh := split_inner z z
  rw [real_inner_self_eq_norm_sq,real_inner_self_eq_norm_sq,a] at hh
  unfold z at hh
  rw [LinearIsometryEquiv.norm_map] at hh
  rw [hh, pow_two ⟪e,x⟫];rfl

end Context
end Five
