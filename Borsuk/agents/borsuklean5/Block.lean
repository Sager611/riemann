import Radius

noncomputable section
namespace Small

def diag (q : Quad) := q.a.y = q.b.x ∧ q.a.z = q.c.x ∧ q.a.t = q.d.x ∧
  q.b.z = q.c.y ∧ q.b.t = q.d.y ∧ q.c.t = q.d.z

def hitRad (x v : Vec ℝ) (t : ℝ) := x.x = t*v.x ∧ x.y = t*v.y ∧ x.z = t*v.z ∧ x.t = t*v.t
def ideal (q : Quad) (x : Vec ℝ) : ℝ :=
  q.a.x*x.x^2 + q.b.y*x.y^2 + q.c.z*x.z^2 + q.d.t*x.t^2 +
  2*(q.a.y*x.x*x.y+q.a.z*x.x*x.z+q.a.t*x.x*x.t+
     q.b.z*x.y*x.z+q.b.t*x.y*x.t+q.c.t*x.z*x.t) +
  2*(q.lin.x*x.x+q.lin.y*x.y+q.lin.z*x.z+q.lin.t*x.t)*(U:ℝ)^2

lemma center_spec {a b l r : ℤ} {t : ℝ} (h : center a b l r = true)
    (hl : (l:ℝ) ≤ t) (hu : t ≤ rt) : a*t*t+b*t ≤ (r:ℝ) := by
  have H := of_decide_eq_true h
  have hh : (a:ℝ)*l*l+(b:ℝ)*l ≤ (r:ℝ) := by exact_mod_cast H.1
  have hr : (a:ℝ)*rt*rt+(b:ℝ)*rt ≤ (r:ℝ) := by exact_mod_cast H.2.1
  by_cases hp : (0:ℝ) ≤ a
  · rcases le_total 0 ((a:ℝ)*(t+l)+b) with h'|h'
    · have h₀ : (0:ℝ) ≤ a*(rt+t)+b := by linarith only [h',mul_nonneg hp (sub_nonneg.mpr (hl.trans hu))]
      linarith only [hr,mul_nonneg (sub_nonneg.mpr hu) h₀]
    linarith only [hh,mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hl) h']
  have hn := lt_of_not_ge hp
  rcases H.2.2 with hg|hg|hg|hg
  · exact (hp (by exact_mod_cast hg)).elim
  · have hb : (b:ℝ) ≤ -2*(a:ℝ)*l := by exact_mod_cast hg
    have hh' : (a:ℝ)*(t+l)+b ≤ 0 := by
      linarith only [hb,mul_nonpos_of_nonpos_of_nonneg hn.le (sub_nonneg.mpr hl)]
    linarith only [hh,mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hl) hh']
  · have hb : -2*(a:ℝ)*rt ≤ b := by exact_mod_cast hg
    have h₀ : 0 ≤ (a:ℝ)*(rt+t)+b := by
      linarith only [hb,mul_nonpos_of_nonpos_of_nonneg hn.le (sub_nonneg.mpr hu)]
    linarith only [hr,mul_nonneg (sub_nonneg.mpr hu) h₀]
  have hb : (b:ℝ)*b ≤ -4*(a:ℝ)*r := by exact_mod_cast hg
  apply le_of_mul_le_mul_left _ (neg_pos.mpr hn)
  linarith only [hb,sq_nonneg (2*(a:ℝ)*t+b)]

lemma width_spec (a b : ℤ) {l : ℤ} {t : ℝ} (hl : (l:ℝ) ≤ t) (hu : t ≤ rt) :
    |t*a+b*(U:ℝ)^2| ≤ (width a b l:ℝ) := by
  have hh := le_max_left (mag (g a b l)) (mag (g a b rt))
  have hr := le_max_right (mag (g a b l)) (mag (g a b rt))
  have cast (i : ℤ) : (mag (g a b i):ℝ) = |i*(a:ℝ)+b*(U:ℝ)^2| := by
    rw [mag_spec];unfold g;push_cast;rw [sq]
  have hh' : |l*(a:ℝ)+b*(U:ℝ)^2| ≤ (width a b l:ℝ) := by rw [← cast];exact_mod_cast hh
  have hr' : |rt*(a:ℝ)+b*(U:ℝ)^2| ≤ (width a b l:ℝ) := by rw [← cast];exact_mod_cast hr
  rcases le_total 0 (a:ℝ) with h|h
  · rw [abs_le]
    exact ⟨le_trans (abs_le.mp hh').1 (add_le_add_left (mul_le_mul_of_nonneg_right hl h) _),
      le_trans (add_le_add_left (mul_le_mul_of_nonneg_right hu h) _) (abs_le.mp hr').2⟩
  rw [abs_le]
  exact ⟨le_trans (abs_le.mp hr').1 (add_le_add_left (mul_le_mul_of_nonpos_right hu h) _),
    le_trans (add_le_add_left (mul_le_mul_of_nonpos_right hl h) _) (abs_le.mp hh').2⟩

lemma linear (a b : ℤ) {l : ℤ} {t x : ℝ} (hl : (l:ℝ) ≤ t) (hu : t ≤ rt) (ht : 0 ≤ t)
    {h : ℤ} (hx : |x| ≤ h) :
    t*(t*a+b*(U:ℝ)^2)*x ≤ (rt:ℝ)*width a b l*h := by
  apply (le_abs_self _).trans
  rw [abs_mul,abs_mul,abs_of_nonneg ht]
  have h₀ := width_spec a b hl hu
  have h₁ := (abs_nonneg _).trans h₀
  exact mul_le_mul (mul_le_mul hu h₀ (abs_nonneg _) (ht.trans hu)) hx
    (abs_nonneg _) (mul_nonneg (ht.trans hu) h₁)

lemma diagonal (a : ℤ) {t x : ℝ} (ht : 0 ≤ t) (hu : t ≤ rt) {h : ℤ} (hx : |x| ≤ h) :
    t^2*(a*x^2) ≤ (rt:ℝ)^2*(max a 0*(h:ℝ)*h) := by
  have hh : x^2 ≤ (h:ℝ)^2 := by simpa only [sq_abs] using pow_le_pow_left₀ (abs_nonneg _) hx 2
  rw [Int.cast_max,Int.cast_zero,mul_assoc,← sq]
  apply le_trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right (le_max_left _ _)
    (sq_nonneg _)) (sq_nonneg _))
  exact mul_le_mul (pow_le_pow_left₀ ht hu 2)
    (mul_le_mul_of_nonneg_left hh (le_max_right _ _)) (mul_nonneg (le_max_right _ _) (sq_nonneg _))
    (sq_nonneg _)

lemma offdiag (a : ℤ) {t x y : ℝ} (ht : 0 ≤ t) (hu : t ≤ rt)
    {h k : ℤ} (hx : |x| ≤ h) (hy : |y| ≤ k) :
    t^2*(a*x*y) ≤ (rt:ℝ)^2*(mag a*(h:ℝ)*k) := by
  apply (le_abs_self _).trans
  rw [abs_mul,abs_mul,abs_mul,abs_of_nonneg (sq_nonneg _),mag_spec]
  exact mul_le_mul (pow_le_pow_left₀ ht hu 2)
    (mul_le_mul (mul_le_mul_of_nonneg_left hx (abs_nonneg _)) hy (abs_nonneg _)
      (mul_nonneg (abs_nonneg _) ((abs_nonneg _).trans hx))) (by positivity) (sq_nonneg _)

end Small
