import Pairs
import Slide

noncomputable section
namespace Small
open scoped RealInnerProductSpace

lemma back_prod (v : Gen) (x : E) :
    rotated (clean (v ∘ opposite) x) = clean v x := by
  let a := ⟪v 0,x⟫+⟪v 1,x⟫
  let b := ⟪v 2,x⟫+⟪v 3,x⟫
  let α := Real.sqrt 2*(Real.sqrt 3)⁻¹
  let β := Real.sqrt 2*(Real.sqrt 15)⁻¹
  have he (v : Gen) : clean v x =
      ⟨α*(⟪v 0,x⟫+⟪v 1,x⟫),β*(2*(⟪v 0,x⟫+⟪v 1,x⟫)+3*(⟪v 2,x⟫+⟪v 3,x⟫)),
        Real.sqrt 10/5*(⟪v 0,x⟫-⟪v 1,x⟫),Real.sqrt 10/5*(⟪v 2,x⟫-⟪v 3,x⟫)⟩ := by
    change Vec.mk ⟪Real.sqrt 2 • ax v,x⟫ ⟪Real.sqrt 2 • ay v,x⟫ ⟪az v,x⟫ ⟪at' v,x⟫ = _
    simp only [ax,ay,az,at',α,β,real_inner_smul_left,inner_add_left,inner_sub_left,mul_assoc]
  have h₀ : α = Real.sqrt 5*β := by
    unfold α β
    rw [show (15:ℝ) = 3*5 by norm_num,Real.sqrt_mul (by norm_num : (0:ℝ) ≤ 3)]
    field_simp
  have h₁ : Real.sqrt 5*α = 5*β := by
    rw [h₀,← mul_assoc,← sq,Real.sq_sqrt (by norm_num)]
  rw [he,he]
  simp only [Function.comp_apply,show opposite 0 = 3 by decide,
    show opposite 1 = 2 by decide,show opposite 2 = 1 by decide,show opposite 3 = 0 by decide,
    rotated]
  congr 1
  · rw [← mul_assoc (Real.sqrt 5),← h₀];ring
  · rw [← mul_assoc (Real.sqrt 5),h₁];ring
  · ring
  ring

lemma swap_rep {v : Gen} (x : E) {p : Params} {t : ℝ}
    (h : physical (v ∘ opposite) x = data p false t) :
    physical v x = data p true t := by
  have aux (x : Vec ℝ) (s : ℝ) : rotated (coords x s) = coords (rotated x) s := by
    simp [rotated,coords,Vec.map];ring_nf;simp
  unfold physical data at *
  rw [← back_prod v x,← aux,h,aux]
  rfl

def admissible (v : Gen) (x y : E) :=
  x ∈ side v ∧ y ∈ side (v ∘ opposite) ∧ ‖x-y‖ = 1 ∧ ‖x‖^2 ≤ 30922/100000 ∧
  ‖y‖^2 ≤ 30922/100000 ∧ ∃ p q, weights p ∧ weights q ∧
    ∃ t u : ℝ, 0 < t ∧ 0 < u ∧ x = t • combine v p ∧ y = u • combine v q

lemma pick_end {v : Gen} {x y : E} (h : Regular v)
    (hx : x ∈ side v) (hd : ‖x-y‖ = 1)
    (hr : ‖x‖^2 ≤ 30922/100000) (hr' : ‖y‖^2 ≤ 30922/100000)
    {p q : J → ℝ} (hp : weights p) (hq : weights q)
    {t u : ℝ} (ht : 0 < t) (hu : 0 < u) (he : x = t • combine v p)
    (he' : y = u • combine v q) :
    ∃ a : Params, Legal a ∧ feasibleRad a (‖x‖*U) ∧ physical v x = data a false (‖x‖*U) := by
  have hh := (separation hr hr' hd).2.2
  rw [he,he'] at hh
  have hg := pressure ht hu hh
  have hm := (side_perm h ht he 1).mp hx
  obtain ⟨hs,ha⟩ := leading_pair h hp hq hg hm
  exact ⟨_,ha,length_legal h hp hq hg hs ht hu he he' hr hr' hd,direction_repr h hp ht he⟩

lemma duo {v : Gen} (h : Regular v) {x y : E} (e : admissible v x y) :
    ∃ a : Duo, physical v x = data a.p false a.x ∧ physical v y = data a.q true a.y := by
  obtain ⟨hx,hy,hd,hr,hr',p,q,hp,hq,t,u,ht,hu,he,he'⟩ := e
  obtain ⟨a,ha,la,ea⟩ := pick_end h hx hd hr hr' hp hq ht hu he he'
  have hg := h.perm opposite
  have hh : y = u • combine (v ∘ opposite) (perm opposite q) := by rw [eq_perm,he']
  have hi : x = t • combine (v ∘ opposite) (perm opposite p) := by rw [eq_perm,he]
  obtain ⟨b,hb,lb,eb⟩ := pick_end hg hy (by rw [norm_sub_rev,hd]) hr' hr
    (hq.perm _) (hp.perm _) hu ht hh hi
  have ey := swap_rep y eb
  have heq := physical_diam h x y
  rw [ea,ey,hd,one_pow,one_mul] at heq
  exact ⟨⟨a,b,_,_,ha,hb,la,lb,heq⟩,ea,ey⟩

end Small
