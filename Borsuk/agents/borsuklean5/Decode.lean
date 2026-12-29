import Envelope
import Expansion

noncomputable section
namespace Five.Moment

def r (x : ℚ) : ℝ := x
def S (c : Cell) : ℝ := minS c

lemma bounds {x : ℚ} (h : sqrtOK x = true) :
    0 ≤ r (root x) ∧ r (root x) ≤ Real.sqrt (r x) ∧ Real.sqrt (r x) ≤ r (up x) := by
  simp only [sqrtOK,range,decide_eq_true_eq] at h
  obtain ⟨hl,hu,hp,hq⟩ := h
  unfold r
  exact ⟨by exact_mod_cast hl,Real.le_sqrt_of_sq_le (by exact_mod_cast hu),
    (Real.sqrt_le_iff.mpr ⟨by exact_mod_cast hp,by exact_mod_cast hq⟩)⟩

lemma rem_calc (t : ℚ) : r (rem t) = A6 (-r t) - r (root (1-t)) := by
  unfold rem r A6
  norm_num [List.finRange_succ,bin,Function.comp_def]
  ring

lemma inv_calc (t : ℚ) : r (inv t) = 1/r (root (1-t)) - B5 (-r t) := by
  unfold inv r B5
  norm_num [List.finRange_succ,bin,Function.comp_def]
  ring

lemma derr_calc (c : Cell) : r (derr c) = (r (freq c))^7/(32*(1-r (freq c))) := by
  unfold derr r; push_cast; rfl

variable {c : Cell} {b : J → J → Coeff} {k j : J}

lemma horizontal_data (h : horizontal c b = true) :
    0 < freq c ∧ freq c ≤ budget c ∧ budget c < 1 ∧ 0 < root (1-freq c) ∧
    0 ≤ rem (freq c) ∧ 0 ≤ inv (freq c) ∧ sqrtOK (1-freq c) = true ∧
    sqrtOK 2 = true ∧ sqrtOK (limit c) = true := by
  simp only [horizontal,Bool.and_eq_true,decide_eq_true_eq] at h
  exact ⟨h.1.1.1.1.1,h.1.1.1.1.2.1,h.1.1.1.1.2.2.1,h.1.1.1.1.2.2.2.1,
    h.1.1.1.1.2.2.2.2.1,h.1.1.1.1.2.2.2.2.2,h.1.1.1.2,h.1.1.2,h.1.2⟩

lemma membership (i : J) (hi : i.val < 3) : i ∈ [0,1,2] := by fin_cases i <;> simp_all

lemma safe_data (h : horizontal c b = true) (hk : k.val < 3) (hj : j.val < 3) :
    sqrtOK (size j) = true ∧ sqrtOK (ratio k) = true ∧
    (coeff c k j:ℚ)/scale ≤ cap c b k j * (if cap c b k j < 0 then up 2 else root 2) := by
  have hh := List.all_eq_true.mp (Bool.and_eq_true_iff.mp h).2 k (membership k hk)
  have he := List.all_eq_true.mp (Bool.and_eq_true_iff.mp hh).2 j (membership j hj)
  simp only [safe,Bool.and_eq_true,decide_eq_true_eq] at he
  exact ⟨he.1.1,he.1.2,he.2⟩

lemma coeff_spec (h : horizontal c b = true) (hk : k.val < 3) (hj : j.val < 3) :
    (coeff c k j:ℝ)/scale ≤ r (cap c b k j) * Real.sqrt 2 := by
  have ⟨_,_,hd⟩ := safe_data h hk hj
  have h₀ := (horizontal_data h).2.2.2.2.2.2.2.1
  obtain ⟨_,hl,hu⟩ := bounds h₀
  norm_num [r] at hl hu
  unfold r
  split at hd
  next hc =>
    exact le_trans (by exact_mod_cast hd) (mul_le_mul_of_nonpos_left hu (by exact_mod_cast hc.le))
  next hc =>
    exact le_trans (by exact_mod_cast hd) (mul_le_mul_of_nonneg_left hl (by exact_mod_cast le_of_not_gt hc))

end Five.Moment
