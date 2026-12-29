import Ratios
import BoxLogic

noncomputable section
namespace Small

def Hits (v : Vec I) (x : Vec ℝ) :=
  Mem v.x x.x ∧ Mem v.y x.y ∧ Mem v.z x.z ∧ Mem v.t x.t

def rotated (x : Vec ℝ) : Vec ℝ :=
  ⟨(-2*x.x+Real.sqrt 5*x.y)/3,(Real.sqrt 5*x.x+2*x.y)/3,-x.t,-x.z⟩

lemma swap_hits {v : Vec I} {x : Vec ℝ} (h : Hits v x) (h₁ : 0 ≤ x.x) (h₂ : 0 ≤ x.y) :
    Hits (swap v) (rotated x) := by
  obtain ⟨⟨a,b⟩,⟨c,d⟩,⟨e,f⟩,g,k⟩ := h
  have ht := t0
  have hl : 2236067977499 ≤ Real.sqrt 5 * T := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [mul_pow,Real.sq_sqrt (by norm_num),t];norm_num
  have hu : Real.sqrt 5 * T ≤ 2236067977500 := by
    apply le_of_sq_le_sq _ (by norm_num)
    rw [mul_pow,Real.sq_sqrt (by norm_num),t];norm_num
  unfold Hits swap rotated Mem
  simp only [I.neg]
  refine ⟨⟨?_,?_⟩,⟨?_,?_⟩,⟨?_,?_⟩,?_,?_⟩
  · apply (floor_le (by norm_num [T])).trans
    rw [div_le_iff₀ (by norm_num [T])];push_cast
    linarith only [mul_le_mul_of_nonneg_right hl h₂,c,mul_le_mul_of_nonneg_right b ht.le]
  · apply le_trans _ (ceil_ge (by norm_num [T]))
    rw [le_div_iff₀ (by norm_num [T])];push_cast
    linarith only [mul_le_mul_of_nonneg_right hu h₂,d,mul_le_mul_of_nonneg_right a ht.le]
  · apply (floor_le (by norm_num [T])).trans
    rw [div_le_iff₀ (by norm_num [T])];push_cast
    linarith only [mul_le_mul_of_nonneg_right hl h₁,a,mul_le_mul_of_nonneg_right c ht.le]
  · apply le_trans _ (ceil_ge (by norm_num [T]))
    rw [le_div_iff₀ (by norm_num [T])];push_cast
    linarith only [mul_le_mul_of_nonneg_right hu h₁,b,mul_le_mul_of_nonneg_right d ht.le]
  all_goals push_cast;linarith

lemma first_pos {s d f : ℝ} (h : feasible s d f) :
    0 < (vector s d f).x ∧ 0 ≤ (vector s d f).y := by
  have hu := u0
  have hs := h.1
  have hp := wpos (d:=d) (f:=f) h.2.1
  have he : 0 < 3*(U:ℝ)-5*s := by linarith [h.2.1]
  unfold vector
  constructor <;> dsimp only <;> positivity

lemma dir_hits {a : Box} {s d f : ℝ} (h : feasible s d f) (z : Inside a s d f)
    (hu : GoodBox a) : Hits (direction a) (vector s d f) := by
  obtain ⟨hs,hd,hf⟩ := z
  have hp := wpos (d := d) (f := f) h.2.1
  have h₀ : (0:ℝ) ≤ a.s.l := by exact_mod_cast hu.1
  have h₁ : 10*(a.s.h:ℝ) ≤ U := by exact_mod_cast hu.2
  have hl : 10*(a.s.l:ℝ) ≤ U := by linarith [h.2.1,hs.1]
  have ho : (0:ℤ) ≤ a.s.h := by
    have := h.1.trans hs.2
    exact_mod_cast this
  have he (s : ℤ) : ((uv s:ℤ):ℝ) = 3*U-5*(s:ℝ) := by unfold uv;push_cast;rfl
  have h₂ := first_pos h
  refine ⟨⟨le_of_sq_le_sq ?_ h₂.1.le,le_of_sq_le_sq ?_ up_pos⟩,
    ⟨le_of_sq_le_sq ?_ h₂.2,le_of_sq_le_sq ?_ up_pos⟩,
    sign_bounds hs hd hf h₁,?_⟩
  · apply scale_ratio (sq_nonneg _) (wint_pos h₁) hp
    rw [wint,Int.cast_pow,he]
    exact cmono hs.2 h₁ h.1 hd.top2 hf.top2
  · apply scale_ratio' (wint_pos hl) hp
    rw [wint,Int.cast_pow,he]
    exact cmono hs.1 h.2.1 h₀ hd.bot2 hf.bot2
  · apply scale_ratio (mul_nonneg (mul_nonneg (by decide) hu.1) hu.1) (wint_pos hl) hp
    rw [wint,mul_pow,Real.sq_sqrt (by norm_num)]
    push_cast
    have he := mul_le_mul_of_nonneg_left (zmono hs.1 h.2.1 h₀ hd.top2 hf.top2)
      (by norm_num : (0:ℝ) ≤ 5)
    simp only [div_eq_mul_inv] at he ⊢
    linarith only [he]
  · apply scale_ratio' (wint_pos h₁) hp
    rw [wint,mul_pow,Real.sq_sqrt (by norm_num)]
    push_cast
    have he := mul_le_mul_of_nonneg_left (zmono hs.2 h₁ h.1 hd.bot2 hf.bot2)
      (by norm_num : (0:ℝ) ≤ 5)
    simp only [div_eq_mul_inv] at he ⊢
    linarith only [he]
  have hh := sign_bounds hs hf hd h₁
  unfold signs at hh
  rw [show w s f d = w s d f by unfold w;ring] at hh
  exact hh

end Small
