import Axis
noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

variable {c : Cell} {b : J → J → Coeff} {R h : ℝ} {S : ℝ}
    {p : J → W} {u e : W} {m : J → ℝ} {μ : ℝ} {x : W}

lemma eps_bound (v : Band c b R h) (t : ℝ) (ht : t^2 ≤ R) (h₀ : 16*h^2 ≤ R) :
    |t+h| ≤ r (eps c) ∧ r (eps c) ≤ 1 := by
  have he : R ≤ r (U c) := by
    apply v.u.trans
    unfold r limit
    split
    · rw [Rat.cast_min];exact min_le_left _ _
    exact le_rfl
  have aux : |t+h| ≤ |t|+h := by simpa [abs_of_pos v.hp] using abs_add_le t h
  unfold eps
  split
  next hh =>
    have hl := he.trans (show r (U c) ≤ 367/1000 by
      simpa [r] using (Rat.cast_le (K := ℝ)).mpr hh)
    have hh' : h ≤ 152/1000 := by
      nlinarith only [hl,h₀]
    have hb : |t| ≤ 606/1000 :=
      le_of_sq_le_sq (by rw [sq_abs];linarith) (by norm_num)
    norm_num [r];linarith
  have hb : |t| ≤ 624/1000 :=
    le_of_sq_le_sq (by rw [sq_abs];linarith [v.high,v.u]) (by norm_num)
  norm_num [r];linarith [v.z,v.up]

lemma perturb (v : Band c b R h) {t : ℝ} (ht : |t+h| ≤ r (eps c)) :
    (2*h-r (lower c)-r (upperR c))*(t+h) ≤ r (errH c) := by
  have h₁ : |2*h-r (lower c)-r (upperR c)| ≤ r (upperR c) - r (lower c) := by
    rw [abs_le];constructor <;> linarith only [v.a,v.z]
  apply (le_abs_self _).trans
  rw [abs_mul]
  have he : r (errH c) = (r (upperR c)-r (lower c))*r (eps c) := by
    unfold r errH;push_cast;ring
  rw [he]
  exact mul_le_mul h₁ ht (abs_nonneg _) (sub_nonneg.mpr (v.a.trans v.z))

def shifted (z : P) (h : ℝ) := ![z 0,z 1,z 2,z 3+h]

lemma vertical_forms (v : Band c b R h) :
    ∃ a f : H, c.forms[3]? = some a ∧ c.forms[4]? = some f ∧
      a.x ≤ 0 ∧ a.y ≤ 0 ∧ a.z ≤ 0 ∧
      (a.d:ℝ)/scale + |(a.t:ℝ)/scale+r (lower c)+r (upperR c)| ≤
        -min (r (limit c)-r (lower c)^2) (36384/100000) - r (errH c) ∧
      (f.x:ℝ)/scale ≤ -Real.sqrt 3 * r (yr c) ∧
      (f.y:ℝ)/scale ≤ -2 * r (yr c) ∧
      (f.z:ℝ)/scale ≤ -2 * r (zr c) ∧
      (f.d:ℝ)/scale + |(f.t:ℝ)/scale+2*r (rise c)+r (lower c)+r (upperR c)| ≤
        r (L c)-1+r (lower c)^2+2*r (rise c)*r (lower c)-r (errH c) := by
  have h := v.vert
  simp only [vertical,Bool.and_eq_true] at h
  obtain ⟨hs,h⟩ := h
  split at h
  next a f ha hf =>
    refine ⟨a,f,ha,hf,?_⟩
    obtain ⟨hx,hy,hz,h₁,h₂,h₃,h₄,h₅⟩ := of_decide_eq_true h
    refine ⟨hx,hy,hz,?_,?_,?_,?_,?_⟩
    · simpa [r,K] using (Rat.cast_le (K := ℝ)).mpr h₁
    · have hp := (bounds hs.2).2.2
      have hq : (0:ℝ) ≤ r (yr c) := by
        have he := (bounds hs.1.1).2.2
        exact (Real.sqrt_nonneg _).trans he
      apply le_trans _ (mul_le_mul_of_nonneg_right (neg_le_neg (by simpa [r] using hp :
        Real.sqrt 3 ≤ r (up 3))) hq)
      simpa [r] using (Rat.cast_le (K := ℝ)).mpr h₂
    · simpa [r] using (Rat.cast_le (K := ℝ)).mpr h₃
    · simpa [r] using (Rat.cast_le (K := ℝ)).mpr h₄
    simpa [r] using (Rat.cast_le (K := ℝ)).mpr h₅
  contradiction

lemma line_bound (p : H) (z : P) : p.eval z / scale =
    (p.x:ℝ)/scale*z 0 + (p.y:ℝ)/scale*z 1 + (p.z:ℝ)/scale*z 2 +
      (p.t:ℝ)/scale*z 3 + p.d/(scale:ℝ) := by rw [expr];ring

lemma adjustment (a x : ℝ) (hx : |x| ≤ 1) : a*x ≤ |a| := by
  apply (le_abs_self _).trans
  rw [abs_mul];exact mul_le_of_le_one_right (abs_nonneg _) hx

end Five
