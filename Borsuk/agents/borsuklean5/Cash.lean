import Rise

/-! Fifth-ball cap in the ambient frame. -/
noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

variable {c : Cell} {b : J → J → Coeff} {R h : ℝ} {S : ℝ}
    {p : J → W} {u e : W} {m : J → ℝ} {μ H : ℝ}

def excess (c : Cell) : ℝ := (r (G c)/r (mu c)-1)/(4*Real.sqrt 2) +
  Real.sqrt (3/4)*r (yr c)*(1-Real.sqrt (1-r (freq c)))

def gamma (c : Cell) : ℝ := r (G c)/(4*Real.sqrt 2*r (lower c))

lemma bound_cap (v : Band c b R h) (Y : W) (hy : ‖Y‖ ≤ r (yr c)) :
    excess c ≤ (r (G c)/r (mu c)-1)/(4*r (root 2)) +
      r (up (3/4))*r (yr c)*(1-r (root (1-freq c))) := by
  have hr := bounds (horizontal_data v.hor).2.2.2.2.2.2.2.1
  have hl := bounds (horizontal_data v.hor).2.2.2.2.2.2.1
  have hp := bounds (Bool.and_eq_true_iff.mp (Bool.and_eq_true_iff.mp (Bool.and_eq_true_iff.mp v.vert).1).1).2
  have hc : r (mu c) ≤ 1/5 := by unfold r mu;push_cast;exact min_le_left _ _
  have hm : 0 ≤ r (G c)/r (mu c)-1 := by
    rw [sub_nonneg,le_div_iff₀ v.mpositive]
    linarith [v.gle,v.u,v.high]
  have h₀ : 0 < r (root 2) := by
    have he : (0:ℚ) < root 2 := by norm_num [root,q,Nat.sqrt_pos]
    unfold r; exact_mod_cast he
  have h₁ : r (root 2) ≤ Real.sqrt 2 := by simpa [r] using hr.2.1
  have h₂ : r (root (1-freq c)) ≤ Real.sqrt (1-r (freq c)) := by simpa [r] using hl.2.1
  have h₃ : Real.sqrt (3/4) ≤ r (up (3/4)) := by exact le_trans (le_of_eq (congrArg Real.sqrt (show (3:ℝ)/4 = r (3/4) by norm_num [r]))) hp.2.2
  have hn : 0 < r (freq c) := by unfold r; exact_mod_cast (horizontal_data v.hor).1
  have hd : 0 ≤ 1-Real.sqrt (1-r (freq c)) := by
    have := Real.sq_sqrt (sub_nonneg.mpr v.small.le)
    nlinarith
  unfold excess
  exact add_le_add (div_le_div_of_nonneg_left hm (by positivity)
    (mul_le_mul_of_nonneg_left h₁ (by norm_num)))
    (mul_le_mul (mul_le_mul_of_nonneg_right h₃ ((norm_nonneg _).trans hy))
      (sub_le_sub le_rfl h₂) hd
      (mul_nonneg ((Real.sqrt_nonneg _).trans h₃) ((norm_nonneg _).trans hy)))

lemma columnIdentity (_f : Foot p u e h H) (l : Light p u m μ R)
    (ctx : Context (projected p e h) e (R-h^2) c b)
    (s : Context.Spec (projected p e h) c) :
    Real.sqrt 2 * ⟪X 2,s.apply Spectrum.root (ctx.horizontal_coords s u)⟫ =
      ∑ i, X 2 i * fifth p u i := by
  let rot := ctx.toRing4.rotation s
  have hx : sum (X 2) = 0 := by
    unfold sum;norm_num [X,xx,Fin.sum_univ_four]
  have hA := s.center Spectrum.root (X 2) (by simp [Spectrum.root]) hx
  have he : rot (s.apply Spectrum.root (X 2)) = Real.sqrt 2 • cols p (X 2) := by
    rw [Ring4.eval_root,Ring4.extended_eq,X_fixed,pole_inner,hx,zero_div,zero_smul,add_zero]
    unfold projected
    rw [col_eq,col_eq]
    simp only [smul_add,Finset.sum_add_distrib,← Finset.sum_smul]
    rw [show ∑ i,X 2 i = 0 from hx,zero_smul,smul_zero,add_zero]
  have hg : ⟪s.apply Spectrum.root (X 2),ctx.horizontal_coords s u⟫ =
      ⟪Real.sqrt 2 • cols p (X 2),u⟫ := by
    unfold Context.horizontal_coords
    rw [← H0_symm,H0_id hA,← rot.inner_map_map,he]
    rw [show rot ((ctx.toRing4.rotation s).symm u) = u from rot.apply_symm_apply _]
  rw [← s.self,hg,real_inner_smul_left,← mul_assoc,← pow_two,Real.sq_sqrt (by norm_num),
    col_eq,sum_inner]
  simp only [real_inner_smul_left,l.fifth_eq]
  unfold sum at hx
  simp only [Fin.sum_univ_four] at hx ⊢
  linarith only [hx,congrArg (fun w : ℝ => w*R) hx]

lemma projected_column (f : Foot p u e h H) (l : Light p u m μ R)
    (ctx : Context (projected p e h) e (R-h^2) c b)
    (s : Context.Spec (projected p e h) c) :
    ⟪X 2,s.apply Spectrum.root (ctx.horizontal_coords s u)⟫ ≤
      ((1-2*R)/μ-1)/(4*Real.sqrt 2) := by
  rw [le_div_iff₀ (by positivity)]
  have he (i : J) : X 2 i ≤ 1/4 := by fin_cases i <;> norm_num [X,xx]
  have hg := Finset.sum_le_sum (s := Finset.univ)
    fun i _ => mul_le_mul_of_nonneg_right (he i) (l.fifth_nonneg i)
  rw [← Finset.mul_sum] at hg
  linarith only [hg,l.row_fifth,columnIdentity f l ctx s]

lemma improved (v : Band c b R h) (f : Foot p u e h H) (l : Light p u m μ R)
    (ctx : Context (projected p e h) e (R-h^2) c b)
    (s : Context.Spec (projected p e h) c) :
    ⟪X 2,ctx.horizontal_coords s u⟫ ≤ excess c + gamma c * (H-r (rise c)) := by
  let Y := ctx.horizontal_coords s u
  have he : ‖Y‖^2+H^2 = R := by
    simpa [f.2.2.1,l.last,Y] using (ctx.energy s u).symm
  have hy := v.sq_y l f he
  have h₀ := real_inner_le_norm (X 2) (Y-s.apply Spectrum.root Y)
  rw [inner_sub_right,norm_sub_rev] at h₀
  have hx : ‖X 2‖ = Real.sqrt (3/4) := by
    rw [← Real.sqrt_sq (norm_nonneg (X 2)),Xnorm];norm_num [r,size]
  have hn : 0 < r (freq c) := by unfold r;exact_mod_cast (horizontal_data v.hor).1
  have h₁ := s.root_drift Y
  have hp : 0 ≤ 1-Real.sqrt (1-r (freq c)) := by
    have := Real.sq_sqrt (sub_nonneg.mpr v.small.le)
    nlinarith
  have h₂ := mul_le_mul_of_nonneg_left (h₁.trans (mul_le_mul_of_nonneg_left hy hp)) (norm_nonneg (X 2))
  rw [hx] at h₀ h₂
  have hg := div_le_div_of_nonneg_right (v.gamma l f) (by positivity : 0 ≤ 4*Real.sqrt 2)
  have ht := projected_column f l ctx s
  have eq : gamma c*(H-r (rise c)) = (r (G c)/r (lower c)*(H-r (rise c)))/(4*Real.sqrt 2) := by
    unfold gamma;ring
  rw [eq]
  rw [add_div] at hg
  unfold excess
  change ⟪X 2,Y⟫ ≤ _
  change ⟪X 2,s.apply Spectrum.root Y⟫ ≤ _ at ht
  linarith only [hg,h₀,h₂,ht]

end Five
