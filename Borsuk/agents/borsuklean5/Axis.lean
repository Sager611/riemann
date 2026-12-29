import Cap

noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

variable {c : Cell} {b : J → J → Coeff} {R h : ℝ} {S : ℝ}
    {p : J → W} {u e : W} {m : J → ℝ} {μ H : ℝ} {x : W}

lemma width (x : W) {z : P} (hx : sum x = 0)
    (hz : z = gaps x.ofLp (z 3)) (h₁ : 0 ≤ z 0) (h₂ : 0 ≤ z 1) (h₃ : 0 ≤ z 2) :
    3*(z 2)^2/4 ≤ ‖x‖^2 := by
  have he : x 3 = (-z 0 - 2*z 1 - 3*z 2)/4 := by
    conv_rhs => rw [hz]
    exact (show_sorted hx _ 3).symm
  have hx' : x 0+x 1+x 2+x 3=0 := by simpa [sum,Fin.sum_univ_four] using hx
  have ht : 3*(z 2)^2/4 ≤ (4/3)*(x 3)^2 := by
    linarith only [pow_le_pow_left₀ (show 0 ≤ 3*z 2/4 by positivity)
      (show 3*z 2/4 ≤ -x 3 by linarith) 2]
  apply ht.trans
  rw [EuclideanSpace.real_norm_sq_eq,Fin.sum_univ_four]
  rw [show x 3 = -(x 0+x 1+x 2) by linarith]
  linarith only [sq_nonneg (x 0-x 1),sq_nonneg (x 0-x 2),sq_nonneg (x 1-x 2)]

lemma height_orth {s : ℝ} (m : Context p e s c b) (d : Context.Spec p c) (x y : W) :
    ⟪x,y⟫ = ⟪m.horizontal_coords d x,m.horizontal_coords d y⟫ + ⟪e,x⟫ * ⟪e,y⟫ := by
  have he (x : W) : ⟪pole,(m.toRing4.rotation d).symm x⟫ = ⟪e,x⟫ := by
    simpa [m.toRing4.rot_pole] using
      ((m.toRing4.rotation d).inner_map_map pole ((m.toRing4.rotation d).symm x)).symm
  rw [← (m.toRing4.rotation d).symm.inner_map_map x y,split_inner,he,he]; rfl

lemma exact_fifth (v : Band c b R h) (f : Foot p u e h H) (l : Light p u m μ R)
    (ctx : Context (projected p e h) e (R-h^2) c b)
    (d : Context.Spec (projected p e h) c)
    (hx : ‖x‖^2 ≤ R) (hu : ‖x-u‖ ≤ 1) {z : P}
    (hz : z = gaps (ctx.horizontal_coords d x).ofLp (z 3))
    (h₁ : 0 ≤ z 0) (h₂ : 0 ≤ z 1) (h₃ : 0 ≤ z 2) :
    ‖x‖^2-2*r (rise c)*⟪e,x⟫-Real.sqrt 3*r (yr c)*z 0-2*r (yr c)*z 1-
      2*r (zr c)*z 2 ≤ 1-r (L c) := by
  let Y := ctx.horizontal_coords d u
  let y := ctx.horizontal_coords d x
  have hy : ‖Y‖ ≤ r (yr c) := v.sq_y l f (by simpa [f.2.2.1,l.last,Y] using (ctx.energy d u).symm)
  have hy' := (norm_nonneg _).trans hy
  have h₀ : sum y = 0 := H0_sum _
  have hx' := ctx.energy d x
  have hwidth := (width y h₀ hz h₁ h₂ h₃).trans
    (show ‖y‖^2 ≤ R from le_trans (le_add_of_nonneg_right (sq_nonneg _)) (hx'.ge.trans hx))
  have hl : ‖X 0‖ = Real.sqrt 3/2 := by
    apply (sq_eq_sq₀ (norm_nonneg _) (by positivity)).mp
    rw [Xnorm,div_pow,Real.sq_sqrt (by norm_num)]
    norm_num [r,size]
  have hm : ‖X 1‖ = 1 := by
    apply (sq_eq_sq₀ (norm_nonneg _) zero_le_one).mp
    rw [Xnorm];norm_num [r,size]
  have hk : ‖X 2‖ = Real.sqrt (3/4) := by
    rw [← Real.sqrt_sq (norm_nonneg _),Xnorm]; norm_num [r,size]
  have a := (real_inner_le_norm (X 0) Y).trans (mul_le_mul_of_nonneg_left hy (norm_nonneg _))
  have b' := (real_inner_le_norm (X 1) Y).trans (mul_le_mul_of_nonneg_left hy (norm_nonneg _))
  have g := (real_inner_le_norm (X 2) Y).trans (mul_le_mul_of_nonneg_left hy (norm_nonneg _))
  rw [hl] at a
  rw [hm,one_mul] at b'
  rw [hk] at g
  let A := Real.sqrt 3*r (yr c)*z 0 + 2*r (yr c)*z 1
  have hA : 0 ≤ A := by unfold A;positivity
  have hu' := pow_le_pow_left₀ (norm_nonneg _) hu 2
  rw [norm_sub_sq_real,l.last,height_orth ctx d,f.2.2.1] at hu'
  have he : ⟪y,Y⟫ = z 0 * ⟪X 0,Y⟫ + z 1 * ⟪X 1,Y⟫ + z 2 * ⟪X 2,Y⟫ := by
    have eg := gaps_decomp y h₀ (z 3)
    rw [← hz] at eg
    rw [eg,inner_add_left,inner_add_left,real_inner_smul_left,real_inner_smul_left,
      real_inner_smul_left]
  have Hcap : ‖x‖^2-2*H*⟪e,x⟫-A-2*⟪X 2,Y⟫*z 2 ≤ 1-R := by
    change ‖x‖^2 - 2*(⟪y,Y⟫ + ⟪e,x⟫*H) + R ≤ (1:ℝ)^2 at hu'
    unfold A
    linarith only [hu',he,mul_le_mul_of_nonneg_left a h₁,mul_le_mul_of_nonneg_left b' h₂]
  have hh := cap_final v Y hy hx hA h₃ hwidth (v.rise_le l f) (improved v f l ctx d) g Hcap
  unfold A at hh
  linarith only [hh]

end Five
