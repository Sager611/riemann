import Poly

/-! Interpretation of integer homogeneous points. -/
noncomputable section
namespace Five.H

def pt (p : H) : P := ![(p.x:ℝ)/p.d,(p.y:ℝ)/p.d,(p.z:ℝ)/p.d,(p.t:ℝ)/p.d]

lemma dot_eval (p a : H) (h : 0 < p.d) : a.eval p.pt = a.dot p / (p.d:ℝ) := by
  have hp : (0:ℝ) < p.d := by exact_mod_cast h
  simp [expr,pt,dot]
  field_simp

lemma common_dvd (p : H) : p.common ∣ p.x ∧ p.common ∣ p.y ∧ p.common ∣ p.z ∧
    p.common ∣ p.t ∧ p.common ∣ p.d := by
  have aux (a b x : ℤ) (h : a ∣ Int.gcd b x) : a ∣ b ∧ a ∣ x :=
    ⟨h.trans (Int.gcd_dvd_left _ _),h.trans (Int.gcd_dvd_right _ _)⟩
  have h : p.common ∣ Int.gcd p.x (Int.gcd p.y (Int.gcd p.z (Int.gcd p.t p.d))) :=
    dvd_refl _
  obtain ⟨hx,h⟩ := aux _ _ _ h
  obtain ⟨hy,h⟩ := aux _ _ _ h
  obtain ⟨hz,h⟩ := aux _ _ _ h
  exact ⟨hx,hy,hz,aux _ _ _ h⟩

lemma shrink_spec (p : H) (h : 0 < p.d) : 0 < p.shrink.d ∧ p.shrink.pt = p.pt := by
  obtain ⟨a,b,c,t,d⟩ := common_dvd p
  have hg : 0 < p.common := lt_of_le_of_ne (by unfold common;omega)
    (fun e => h.ne' (by rw [← e,zero_dvd_iff] at d; exact d))
  have hd : 0 < p.d / p.common := by
    have hu := Int.ediv_mul_cancel d
    by_contra! h'
    linarith only [hu,h,mul_nonpos_of_nonpos_of_nonneg h' hg.le]
  have aux (i : ℤ) (hi : p.common ∣ i) :
      ((i/p.common : ℤ) : ℝ) / ((p.d/p.common : ℤ) : ℝ) = (i:ℝ) / p.d := by
    have he : ((i/p.common : ℤ):ℝ)*p.common = i := by exact_mod_cast Int.ediv_mul_cancel hi
    have hu : ((p.d/p.common : ℤ):ℝ)*p.common = p.d := by exact_mod_cast Int.ediv_mul_cancel d
    have h₀ : (0:ℝ) < ((p.d/p.common : ℤ):ℝ) := by exact_mod_cast hd
    have h₁ : (0:ℝ) < p.d := by exact_mod_cast h
    rw [div_eq_div_iff h₀.ne' h₁.ne',← he,← hu]
    ring
  exact ⟨hd,by simp only [shrink,pt,divide,aux _ a,aux _ b,aux _ c,aux _ t]⟩

lemma meet_spec {p q a : H} (hp : 0 < p.d) (hq : 0 < q.d)
    (hl : a.dot p < 0) (hr : 0 < a.dot q) :
    0 < (a.meet p q).d ∧ ∃ r s : ℝ, 0 < r ∧ 0 < s ∧ r+s = 1 ∧
      (a.meet p q).pt = r • p.pt + s • q.pt ∧ a.eval (a.meet p q).pt = 0 := by
  let v := (scale (a.dot q) p).sub (scale (a.dot p) q)
  have hv : 0 < v.d := sub_pos.mpr
    ((mul_neg_of_neg_of_pos hl hq).trans (mul_pos hr hp))
  have he := v.shrink_spec hv
  have e : a.dot v = 0 := by unfold v dot sub scale;ring
  have h₀ : (0:ℝ) < p.d := by exact_mod_cast hp
  have h₁ : (0:ℝ) < q.d := by exact_mod_cast hq
  have h₂ : (0:ℝ) < a.dot q := by exact_mod_cast hr
  have h₃ : (a.dot p:ℝ) < 0 := by exact_mod_cast hl
  have h₅ : 0 < -(a.dot p:ℝ) := neg_pos.mpr h₃
  have h₄ : (0:ℝ) < v.d := by exact_mod_cast hv
  have hd : (v.d:ℝ) = (a.dot q:ℝ)*p.d - (a.dot p:ℝ)*q.d := by unfold v sub scale;push_cast;rfl
  refine ⟨he.1,(a.dot q:ℝ)*p.d/v.d, -(a.dot p:ℝ)*q.d/v.d,by positivity,by positivity,?_,?_,?_⟩
  · rw [← add_div,div_eq_one_iff_eq h₄.ne'];linarith
  · rw [meet,he.2]
    have aux (i : H → ℤ) (h : (i v:ℝ) = (a.dot q:ℝ)*i p - (a.dot p:ℝ)*i q) :
        (i v:ℝ)/v.d = (a.dot q:ℝ)*p.d/v.d*((i p:ℝ)/p.d) +
          -(a.dot p:ℝ)*q.d/v.d*((i q:ℝ)/q.d) := by
      rw [h];field_simp;ring
    ext j
    fin_cases j
    · exact aux H.x (by simp [v,sub,scale])
    · exact aux H.y (by simp [v,sub,scale])
    · exact aux H.z (by simp [v,sub,scale])
    exact aux H.t (by simp [v,sub,scale])
  rw [meet,he.2,dot_eval _ _ hv,e]
  simp

end Five.H
