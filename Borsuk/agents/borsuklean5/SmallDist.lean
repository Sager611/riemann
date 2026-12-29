import Numbers
import SmallLeaves

noncomputable section
namespace Small

def rotate (a : ℝ) (x : Vec ℝ) : Vec ℝ :=
  ⟨Real.cos a*x.x-Real.sin a*x.y,Real.sin a*x.x+Real.cos a*x.y,x.z,x.t⟩

lemma product_rotate (x y : Vec ℝ) (a : ℝ) :
    prod x (rotate a y) = Real.cos a*(x.x*y.x+x.y*y.y) +
      Real.sin a*(x.y*y.x-x.x*y.y)+x.z*y.z+x.t*y.t := by
  unfold prod rotate;dsimp;ring

lemma prod_self (x : Vec ℝ) : prod x x = norm x := by unfold prod norm;ring

lemma rotate_norm (x : Vec ℝ) (a : ℝ) : norm (rotate a x) = norm x := by
  unfold norm rotate;dsimp
  linarith only [congrArg (fun t : ℝ => t*(x.x^2+x.y^2)) (Real.sin_sq_add_cos_sq a)]

lemma rot_law (x : Vec ℝ) (a b : ℝ) : rotate (a+b) x = rotate a (rotate b x) := by
  unfold rotate;rw [Real.cos_add,Real.sin_add]
  congr 1 <;> ring

lemma cross_exact (x y : Vec ℝ) (a : ℝ) :
    prod x (rotate a (rotated y)) = -crossTerm x y (K a) (Sn a) := by
  rw [product_rotate]
  unfold rotated K Sn crossTerm
  dsimp;ring

lemma approx_le (x y : Vec ℝ) (a : ℝ) (c s : ℤ)
    (hc : |Real.cos a*T-c| ≤ 1) (hs : |Real.sin a*T-s| ≤ 1)
    (hd : di x (rotate a y) ≤ (U:ℝ)^4) : approx x y c s ≤ 0 := by
  rw [di,rotate_norm,product_rotate] at hd
  have aux (e u v : ℝ) (he : |e| ≤ 1) :
      2*(e*(u*v)) ≤ u^2+v^2 ∧ -(u^2+v^2) ≤ 2*(e*(u*v)) := by
    have hh := bound_error e u v he
    have hg := bound_error (-e) u v (by rwa [abs_neg])
    constructor <;> linarith
  have a₁ := (aux _ x.x y.x hc).1
  have a₂ := (aux _ x.y y.y hc).1
  have a₃ := (aux _ x.y y.x hs).1
  have a₄ := (aux _ x.x y.y hs).2
  have h₀ := mul_le_mul_of_nonneg_left hd t0.le
  unfold approx rotor
  unfold norm at h₀ ⊢
  linarith only [a₁,a₂,a₃,a₄,h₀,sq_nonneg x.z,sq_nonneg x.t,sq_nonneg y.z,sq_nonneg y.t]

lemma angle_error {a : ℕ} {c s : ℤ} (ha : a ≤ 150000) (h : bracket a c s = true) :
    |Real.cos (arc a)*T-c| ≤ 1 ∧ |Real.sin (arc a)*T-s| ≤ 1 := by
  obtain ⟨a,b,d,f⟩ := bracket_spec ha h
  rw [abs_le,abs_le];constructor <;> constructor <;> linarith

lemma saturation (x y z w : Vec ℝ) (h₁ : di x (rotate shortArc y) ≤ (U:ℝ)^4)
    (h₂ : di z (rotate buffer y) ≤ (U:ℝ)^4)
    (h₃ : di x (rotate middle w) ≤ (U:ℝ)^4)
    (h₄ : (U:ℝ)^4 ≤ di z w) : saturated x y z w := by
  obtain ⟨a,b⟩ := angle_error (by decide : 13962 ≤ 150000) values.1
  obtain ⟨c,d⟩ := angle_error (by decide : 2762 ≤ 150000) values.2.2.1
  obtain ⟨e,f⟩ := angle_error (by decide : 11200 ≤ 150000) values.2.1
  exact ⟨approx_le _ _ _ _ _ a b h₁,approx_le _ _ _ _ _ c d h₂,
    approx_le _ _ _ _ _ e f h₃,h₄⟩

lemma vec_norm {p : Params} (h : Legal p) :
    norm (vector p.s p.d p.f) = (U:ℝ)^2 := by
  have hw := wpos (d:=p.d) (f:=p.f) h.2.1
  unfold norm vector
  dsimp only
  simp only [div_pow,mul_pow,Real.sq_sqrt hw.le,Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 15),
    Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 5)]
  field_simp
  unfold w;ring

lemma data_norm {p : Params} (h : Legal p) (j : Bool) (x : ℝ) : norm (data p j x) = x^2*U^2 := by
  have he (v : Vec ℝ) : norm (rotated v) = norm v := by
    unfold norm rotated;dsimp
    linarith only [congrArg (fun t : ℝ => t*(v.x^2+v.y^2)) (Real.sq_sqrt
      (by norm_num : (0:ℝ) ≤ 5))]
  have hf (v : Vec ℝ) : norm (coords v x) = x^2 * norm v := by
    unfold norm coords Vec.map;dsimp;ring
  unfold data
  rw [hf]
  cases j <;> simp [orient,he,vec_norm h]

lemma dist_exact {p q : Params} (h : Legal p) (g : Legal q) (x y a : ℝ) :
    di (data p false x) (rotate a (data q true y)) - (U:ℝ)^4 = distTest p q x y (K a) (Sn a) := by
  rw [di,rotate_norm,data_norm h,data_norm g]
  let X := vector p.s p.d p.f
  let Y := vector q.s q.d q.f
  have he : prod (data p false x) (rotate a (data q true y)) = x*y*prod X (rotate a (rotated Y)) := by
    change prod (coords X x) (rotate a (coords (rotated Y) y)) = _
    rw [product_rotate,product_rotate]
    simp only [coords,Vec.map];ring
  rw [he,cross_exact];unfold distTest X Y;ring

end Small
