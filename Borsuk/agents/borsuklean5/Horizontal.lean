import Reduction

/-! All hypotheses below are intrinsic to the deficit matrix;
the integer checks concern the fixed row only. -/
noncomputable section
namespace Five.Moment
open scoped RealInnerProductSpace

lemma Xnorm (j : J) : ‖X j‖^2 = r (size j) := by
  rw [EuclideanSpace.real_norm_sq_eq,Fin.sum_univ_four]
  fin_cases j <;> norm_num [X,xx,size,r]

lemma ynorm (k : J) : ‖H0 (tail k)‖^2 = r (ratio k) := by
  rw [tail_split,EuclideanSpace.real_norm_sq_eq,Fin.sum_univ_four]
  fin_cases k <;> norm_num [tail,ww,ee,ratio,r]

lemma base_pair (k j : J) : ⟪X j,H0 (tail k)⟫ = -r (constant k j) := by
  rw [tail_split,PiLp.inner_apply,Fin.sum_univ_four]
  fin_cases k <;> fin_cases j <;> norm_num [X,xx,tail,ww,ee,r,constant,Real.inner_apply]

structure Law (c : Cell) (w : I → ℝ) (s : Spectrum (sand (T c w)) (r (freq c))) : Prop where
  sym : (T c w).IsSymmetric
  prob : ∀ i, 0 ≤ w i
  sum : ∑ i,w i = 1
  norm : ‖vec (T c w)‖ ≤ r (freq c)/4
  radius : ⟪ee,T c w ee⟫/2 - ⟪vec (T c w),s.apply Spectrum.inv (vec (T c w))⟫/2 ≤ r (gap c)

def frame (c : Cell) (w : I → ℝ) (s : Spectrum (sand (T c w)) (r (freq c))) (k : J) :=
  s.apply Spectrum.root (H0 (tail k)) + s.apply Spectrum.invRoot (vec (T c w))

variable {c : Cell} {w : I → ℝ} {s : Spectrum (sand (T c w)) (r (freq c))}
    {b : J → J → Coeff} {k j : J}

lemma Law.error_bound (h : Law c w s) (hh : horizontal c b = true)
    (hk : k.val < 3) (hj : j.val < 3) :
    ⟪X j,frame c w s k⟫ -
      ⟪X j,s.apply A6 (H0 (tail k)) + s.apply B5 (vec (T c w))⟫ ≤ r (err c k j) := by
  obtain ⟨hl,_,_,hp,hr,hi,hx,_⟩ := horizontal_data hh
  obtain ⟨hj',hk',_⟩ := safe_data hh hk hj
  have ha := bounds hx
  have h₁ := (bounds hj').2.2
  have h₂ := (bounds hk').2.2
  rw [← Xnorm,Real.sqrt_sq (norm_nonneg _)] at h₁
  rw [← ynorm,Real.sqrt_sq (norm_nonneg _)] at h₂
  have hpos : 0 < r (root (1-freq c)) := by unfold r;exact_mod_cast hp
  have hab : r (root (1-freq c)) ≤ Real.sqrt (1-r (freq c)) := by
    simpa [r] using ha.2.1
  have hab' : 1 / Real.sqrt (1-r (freq c)) ≤ 1 / r (root (1-freq c)) :=
    one_div_le_one_div_of_le hpos hab
  have hrem : 0 ≤ r (rem (freq c)) := by unfold r;exact_mod_cast hr
  have hinv : 0 ≤ r (inv (freq c)) := by unfold r;exact_mod_cast hi
  have hp' : 0 ≤ r (freq c) := by unfold r;exact_mod_cast hl.le
  have he := s.pair_error (X j) (H0 (tail k)) (vec (T c w))
  unfold frame
  apply (le_abs_self _).trans (he.trans _)
  have he' : r (err c k j) = r (up (size j)) * (r (up (ratio k)) * r (rem (freq c)) +
      r (freq c) * r (inv (freq c)) / 4) := by unfold err r; push_cast; rfl
  rw [he']
  apply le_trans _ (mul_le_mul_of_nonneg_right h₁
    (add_nonneg (mul_nonneg ((norm_nonneg _).trans h₂) hrem)
      (div_nonneg (mul_nonneg hp' hinv) (by norm_num))))
  apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
  apply add_le_add
  · apply le_trans _ (mul_le_mul_of_nonneg_right h₂ hrem)
    apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
    rw [rem_calc]; linarith
  rw [show r (freq c)*r (inv (freq c))/4 = r (freq c)/4*r (inv (freq c)) by ring]
  apply le_trans _ (mul_le_mul_of_nonneg_right h.norm hinv)
  apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
  rw [inv_calc]; linarith

theorem Law.coefficient (h : Law c w s) (hh : horizontal c b = true)
    (hf : work c b = true) (hk : k.val < 3) (hj : j.val < 3) :
    (coeff c k j:ℝ)/scale ≤ -Real.sqrt 2 * ⟪X j,frame c w s k⟫ := by
  have he := h.error_bound hh hk hj
  have beta : 0 ≤ rho c k j := by
    have hg := (Bool.and_eq_true_iff.mp
      (List.all_eq_true.mp (List.all_eq_true.mp hf k (membership k hk)) j (membership j hj))).1
    simp only [good,Bool.and_eq_true,decide_eq_true_eq] at hg
    exact hg.1.2 ▸ hg.1.1.2
  have hb : (0:ℝ) ≤ (rho c k j:ℝ)/2 := div_nonneg (by exact_mod_cast beta) (by norm_num)
  have hd := h.radius
  have ht := (abs_le.mp (s.quadratic_error _ h.norm)).2
  rw [← derr_calc] at ht
  have hr := paid hf w h.prob h.sum hk hj
  rw [exact_payment c k j w h.sym s,base_pair] at hr
  have aux : ⟪X j,frame c w s k⟫ ≤ -r (cap c b k j) := by
    have hm := mul_le_mul_of_nonneg_left (show
        ⟪ee,T c w ee⟫/2 - ⟪vec (T c w),s.apply C4 (vec (T c w))⟫/2 ≤
        r (gap c)+r (derr c) by linarith) hb
    unfold r cap at *
    push_cast
    linarith only [hm,hr,he]
  apply (coeff_spec hh hk hj).trans
  linarith only [mul_le_mul_of_nonneg_left aux (Real.sqrt_nonneg 2)]

#print axioms Law.coefficient
end Five.Moment
