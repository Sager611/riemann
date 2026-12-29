import SmallDist
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

noncomputable section
namespace Small
open Set

lemma trig_id (a : ℝ) : K a ^2 + Sn a ^2 = 1 := by
  unfold K Sn
  linarith only [Real.sin_sq_add_cos_sq a,congrArg (fun t : ℝ => t) (Real.sq_sqrt
    (by norm_num : (0:ℝ) ≤ 5)),
    congrArg (fun t : ℝ => t*(Real.sin a ^2+Real.cos a ^2))
      (Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 5))]

lemma angle_hi : outerArc ≤ 3/2 := by norm_num [outerArc,arc]

lemma rotmono : AntitoneOn Sn (Icc 0 (3/2:ℝ)) := by
  intro x hx y hy hxy
  have ht := Real.cos_le_cos_of_nonneg_of_le_pi hx.1 (by linarith [Real.pi_gt_three,hy.2]) hxy
  have hs := Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith [hx.1,Real.pi_gt_three])
    (by linarith [Real.pi_gt_three,hy.2]) hxy
  unfold Sn
  linarith only [hs,mul_le_mul_of_nonneg_left ht (Real.sqrt_nonneg 5)]

lemma posK {a : ℝ} (ha : a ∈ Icc 0 (3/2:ℝ)) : 0 ≤ K a := by
  have h₀ := Real.pi_gt_three
  have hc := Real.cos_nonneg_of_mem_Icc (show a ∈ Icc (-(Real.pi/2)) (Real.pi/2) from
    ⟨by linarith [ha.1],by linarith [ha.2]⟩)
  have hs := Real.sin_nonneg_of_nonneg_of_le_pi ha.1 (by linarith [ha.2])
  unfold K;positivity

lemma other : |Sn (3/2)| ≤ Sn outerArc ∧ 0 < Sn outerArc := by
  have a := bracket_spec (by decide : 17500 ≤ 150000) values.2.2.2.1
  have b := bracket_spec (by decide : 150000 ≤ 150000) values.2.2.2.2
  have he := lower_cos (x := outerArc) (a:=984726538904) (b:=984726538905)
    (c:=174108137593) (d:=174108137594) (by decide) (by decide)
    (by unfold outerArc; norm_num at a ⊢;exact a)
  have hg := lower_cos (x:=3/2) (a:=70737201667) (b:=70737201668)
    (c:=997494986604) (d:=997494986605) (by decide) (by decide)
    (by norm_num [arc] at b ⊢;exact b)
  norm_num [T] at he hg
  rw [abs_le]
  exact ⟨⟨by linarith,by linarith⟩,by linarith⟩

lemma phase_outer {a : ℝ} (ha : outerArc ≤ a) (hb : a ≤ 3/2) :
    Compatible true (K a) |Sn a| := by
  have h₀ : outerArc ∈ Icc 0 (3/2:ℝ) := ⟨by norm_num [outerArc,arc],angle_hi⟩
  have h₁ : a ∈ Icc 0 (3/2:ℝ) := ⟨h₀.1.trans ha,hb⟩
  have hu : |Sn a| ≤ Sn outerArc := by
    rw [abs_le]
    exact ⟨(abs_le.mp other.1).1.trans (rotmono h₁ ⟨by norm_num,le_rfl⟩ hb),rotmono h₀ h₁ ha⟩
  have hh : K outerArc ≤ K a := by
    apply le_of_sq_le_sq _ (posK h₁)
    linarith only [trig_id a,trig_id outerArc,pow_le_pow_left₀ (abs_nonneg _) hu 2,sq_abs (Sn a)]
  exact ⟨outer_compatible.1.trans (mul_le_mul_of_nonneg_right hh t0.le),
    (mul_le_mul_of_nonneg_right (hu.trans (le_abs_self _)) t0.le).trans outer_compatible.2⟩

lemma phase_inner {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ outerArc) :
    K a ≤ K b ∧ Sn b ≤ Sn a := by
  have h₁ : a ∈ Icc 0 (3/2:ℝ) := ⟨ha,hab.trans (hb.trans angle_hi)⟩
  have h₂ : b ∈ Icc 0 (3/2:ℝ) := ⟨ha.trans hab,hb.trans angle_hi⟩
  have h₃ := rotmono h₁ h₂ hab
  have hp := other.2.le.trans (rotmono h₂ ⟨h₂.1.trans hb,angle_hi⟩ hb)
  refine ⟨le_of_sq_le_sq ?_ (posK h₂),h₃⟩
  linarith only [trig_id a,trig_id b,pow_le_pow_left₀ hp h₃ 2]

lemma cross_nonneg {p q : Params} (h : Legal p) (e : Legal q) :
    let x := vector p.s p.d p.f
    let y := vector q.s q.d q.f
    0 ≤ x.x*y.x - x.y*y.y ∧ 0 ≤ x.x*y.y+x.y*y.x := by
  have aux {a : Params} (h : Legal a) : (vector a.s a.d a.f).y ≤ (vector a.s a.d a.f).x := by
    unfold vector; dsimp
    apply div_le_div_of_nonneg_right _ (Real.sqrt_nonneg _)
    apply mul_le_mul_of_nonneg_right _ u0.le
    have hh : Real.sqrt 5 ≤ 3 := by
      exact le_of_sq_le_sq (by rw [Real.sq_sqrt (by norm_num)];norm_num) (by norm_num)
    linarith only [mul_le_mul_of_nonneg_right hh h.1,h.2.1,u0]
  have hx := first_pos h
  have hy := first_pos e
  exact ⟨sub_nonneg.mpr (mul_le_mul (aux h) (aux e) hy.2 hx.1.le),
    add_nonneg (mul_nonneg hx.1.le hy.2) (mul_nonneg hx.2 hy.1.le)⟩

def feasibleRad (p : Params) (x : ℝ) := feasibleLength p.s p.d p.f x

lemma monotone {p q : Params} {x y a b : ℝ} (h : Legal p) (e : Legal q)
    (hx : feasibleRad p x) (hy : feasibleRad q y) (ha : 0 ≤ a)
    (hab : a ≤ b) (hb : b ≤ outerArc) (hd : di (data p false x) (rotate b (data q true y)) ≤ (U:ℝ)^4) :
    di (data p false x) (rotate a (data q true y)) ≤ (U:ℝ)^4 := by
  have he := phase_inner ha hab hb
  have hh := cross_nonneg h e
  have hu : crossTerm (vector p.s p.d p.f) (vector q.s q.d q.f) (K a) (Sn a) ≤
      crossTerm (vector p.s p.d p.f) (vector q.s q.d q.f) (K b) (Sn b) :=
    add_le_add_left (add_le_add_left (sub_le_sub (mul_le_mul_of_nonneg_right he.1 hh.1)
      (mul_le_mul_of_nonneg_right he.2 hh.2)) _) _
  have hp := (min_positive h).le.trans hx.1
  have hq := (min_positive e).le.trans hy.1
  have hs := dist_exact h e x y a
  have ht := dist_exact h e x y b
  unfold distTest at hs ht
  linarith only [hs,ht,hd,mul_le_mul_of_nonneg_left hu (by positivity : 0 ≤ 2*x*y)]

end Small
