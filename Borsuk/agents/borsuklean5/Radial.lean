import Chart

noncomputable section
namespace Small
open scoped RealInnerProductSpace
variable {v : Gen} {p q : J → ℝ} {x y : E}

lemma chart_eval (h : Regular v) (hp : weights p) :
    let a := fromWeight p
    let m := combine v p
    clean v m =
      ⟨(3*U-5*a.s)/(Real.sqrt 24*U),Real.sqrt 5*a.s/(Real.sqrt 24*U),
        Real.sqrt 15*a.d/(Real.sqrt 24*U), Real.sqrt 15*a.f/(Real.sqrt 24*U)⟩ := by
  simp only [clean,basis4,ax,ay,az,at',fromWeight,Matrix.cons_val_zero,Matrix.cons_val_one,
    Matrix.cons_val_two,Matrix.cons_val_three]
  simp only [real_inner_smul_left,inner_add_left,h.dot,hp.2]
  change Vec.mk _ _ ⟪(Real.sqrt 10/5) • (v 0-v 1),combine v p⟫ ⟪(Real.sqrt 10/5) • (v 2-v 3),combine v p⟫ = _
  simp only [real_inner_smul_left,inner_sub_left,h.dot,hp.2]
  have hs := hp.2
  simp [sum4,Fin.sum_univ_four] at hs
  have he : p 0 = 1-p 1-p 2-p 3 := by linarith
  rw [he,u,show Real.sqrt 24 = 2*Real.sqrt 2*Real.sqrt 3 by
    apply (sq_eq_sq₀ (Real.sqrt_nonneg _) (by positivity)).mp
    norm_num [mul_pow,Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3),
      Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]]
  rw [show (15:ℝ) = 3*5 by norm_num,Real.sqrt_mul (by norm_num : (0:ℝ) ≤ 3),
      show (10:ℝ) = 2*5 by norm_num,Real.sqrt_mul (by norm_num : (0:ℝ) ≤ 2)]
  have he₂ := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  have he₃ := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  have he₅ := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 5)
  congr 1 <;> field_simp <;> ring_nf <;> simp [he₂,he₅] <;> ring

lemma direction_repr (h : Regular v) (hp : weights p)
    {t : ℝ} (ht : 0 < t) (hx : x = t • combine v p) :
    physical v x = data (fromWeight p) false (‖x‖*U) := by
  let a := fromWeight p
  have he : Real.sqrt (w a.s a.d a.f) = Real.sqrt 24 * ‖combine v p‖ * U := by
    rw [raw_norm h hp,Real.sqrt_mul (by positivity),Real.sqrt_mul (by norm_num),
      Real.sqrt_sq (norm_nonneg _),Real.sqrt_sq u0.le]
  have hm := weights.nz h hp
  have hu := u0
  have eq : physical v x = coords (clean v (combine v p)) (t*(U:ℝ)^2) := by
    rw [hx]
    simp [physical,clean,real_inner_smul_right,coords,Vec.map]
    ring_nf
    simp
  rw [eq,chart_eval h hp,hx,norm_smul,Real.norm_eq_abs,abs_of_pos ht]
  simp only [data,orient,vector,Bool.false_eq_true,↓reduceIte]
  rw [he]
  simp only [coords,Vec.map]
  congr 1 <;> field_simp

lemma length_legal (h : Regular v) (hp : weights p) (hq : weights q)
    (hl : largeAngle v p q) (he : prominent p)
    {t u : ℝ} (ht : 0 < t) (hu : 0 < u) (hx : x = t • combine v p)
    (hy : y = u • combine v q)
    (hr : ‖x‖^2 ≤ 30922/100000) (hr' : ‖y‖^2 ≤ 30922/100000) (hd : ‖x-y‖ = 1) :
    feasibleLength (fromWeight p).s (fromWeight p).d (fromWeight p).f (‖x‖*U) := by
  let a := fromWeight p
  let A := combine v p
  let B := combine v (two p)
  have hn : 0 < ‖A‖ := weights.nz h hp
  have ha := shape_ok h hp hq hl he
  have z : 0 < w a.s a.d a.f := wpos ha.2.1
  let v₂ := 15461*b a.s a.f*(U:ℝ)^2/(50000*w a.s a.d a.f)
  have hv : 0 ≤ v₂ := by
    have := bpos (f:=a.f) ha.2.1
    unfold v₂; positivity
  have eq : v₂ * ‖A‖^2 = (30922/100000)*‖B‖^2 * (U:ℝ)^2 := by
    unfold v₂
    rw [raw_proj h hp,raw_norm h hp]
    have := u0
    change 15461*(24*‖B‖^2*U^2)*U^2/(50000*(24*‖A‖^2*U^2))*‖A‖^2 = _
    field_simp
    ring
  have hc : -⟪x,y⟫ ≤ t * ‖B‖*‖y‖ := by
    have hh := ((two_valid h hp he).lower hq).trans (real_inner_le_norm _ _)
    rw [hx,hy,real_inner_smul_left,real_inner_smul_right,norm_smul,Real.norm_eq_abs,abs_of_pos hu]
    unfold B
    linarith only [mul_le_mul_of_nonneg_left hh (mul_pos ht hu).le]
  have hh : ‖y‖*U*‖B‖ ≤ Real.sqrt v₂ * ‖A‖ := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [mul_pow,mul_pow,mul_pow,Real.sq_sqrt hv,eq]
    linarith only [mul_le_mul_of_nonneg_right hr'
      (mul_nonneg (sq_nonneg ‖B‖) (sq_nonneg (U:ℝ)))]
  have ht' : -⟪x,y⟫*U ≤ ‖x‖*Real.sqrt v₂ := by
    have hn' : ‖x‖ = t*‖A‖ := by rw [hx,norm_smul,Real.norm_eq_abs,abs_of_pos ht]
    rw [hn']
    linarith only [mul_le_mul_of_nonneg_right hc u0.le,mul_le_mul_of_nonneg_left hh ht.le]
  constructor
  · have hh' : Real.sqrt (69078000000000+v₂) ≤ ‖x‖*U+Real.sqrt v₂ := by
      apply (Real.sqrt_le_iff).mpr
      refine ⟨by have := u0; positivity,?_⟩
      have ha' := congrArg (· ^2) hd
      rw [norm_sub_sq_real] at ha'
      rw [Small.u] at ht' ⊢
      linarith only [ht',ha',hr',Real.sq_sqrt hv]
    change 69078000000000/(Real.sqrt (69078000000000+v₂)+Real.sqrt v₂) ≤ _
    rw [div_le_iff₀ (by positivity)]
    linarith only [Real.sq_sqrt hv,Real.sq_sqrt (show 0 ≤ 69078000000000+v₂ by positivity),
      mul_le_mul_of_nonneg_right hh'
        (show 0 ≤ Real.sqrt (69078000000000+v₂)+Real.sqrt v₂ by positivity)]
  apply le_of_sq_le_sq _ (by norm_num [rt])
  rw [mul_pow,Small.u];norm_num [rt];linarith

end Small
