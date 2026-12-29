import Turning

noncomputable section
namespace Small

def spin (p : Params) : Params := ⟨p.s,-p.d,-p.f⟩
def unsigned (p : Params) : Params := ⟨p.s,|p.d|,|p.f|⟩

lemma legal_spin {p : Params} (h : Legal p) : Legal (spin p) := by
  simpa [Legal,feasible,spin,w,b] using h

lemma legal_unsigned {p : Params} (h : Legal p) : Legal (unsigned p) := by
  simpa [Legal,feasible,unsigned,w,b] using h

lemma length_spin {p : Params} {x : ℝ} (h : feasibleRad p x) : feasibleRad (spin p) x := by
  simpa [feasibleRad,feasibleLength,minimum,b,w,spin] using h

lemma length_unsigned {p : Params} {x : ℝ} (h : feasibleRad p x) :
    feasibleRad (unsigned p) x := by
  simpa [feasibleRad,feasibleLength,minimum,b,w,unsigned] using h

lemma spinning (p q : Params) (x y a : ℝ) :
    di (data (spin p) false x) (rotate a (data (spin q) true y)) =
    di (data p false x) (rotate a (data q true y)) := by
  have he (p : Params) : vector (spin p).s (spin p).d (spin p).f =
      ⟨(vector p.s p.d p.f).x,(vector p.s p.d p.f).y,-(vector p.s p.d p.f).z,
        -(vector p.s p.d p.f).t⟩ := by simp [vector,spin,w,neg_div]
  simp [di,prod,norm,data,orient,he,coords,Vec.map,rotate,rotated]

lemma swap_order {p q : Params} (h : Legal p) (e : Legal q) (x y a : ℝ) :
    di (data q false y) (rotate a (data p true x)) =
    di (data p false x) (rotate a (data q true y)) := by
  have hu := dist_exact h e x y a
  have hv := dist_exact e h y x a
  unfold distTest crossTerm at hu hv
  linarith only [hu,hv]

def pairGood (p q : Params) (x y : ℝ) (a : ℝ) :=
  di (data p false x) (rotate a (data q true y)) ≤ (U:ℝ)^4

lemma unsigned_mem {p : Params} (h : Legal p) : Covers positive (unsigned p) := by
  have he := initial (legal_unsigned h)
  refine ⟨he.1,⟨?_,he.2.1.2⟩,?_,he.2.2.2⟩
  · change ((0:ℤ):ℝ) ≤ |p.d|;simp
  change ((0:ℤ):ℝ) ≤ |p.f|;simp

lemma unsigned_data (p : Params) :
    vector (unsigned p).s (unsigned p).d (unsigned p).f =
      let v := vector p.s p.d p.f
      ⟨v.x,v.y,|v.z|,|v.t|⟩ := by
  have hp := u0
  simp [vector,unsigned,w,abs_div,abs_mul,abs_of_pos hp,abs_of_nonneg (Real.sqrt_nonneg _)]

lemma outer_impossible (hc : separate positive positive 60 = true) {p q : Params}
    {x y a : ℝ} (h : Legal p) (e : Legal q) (hx : feasibleRad p x) (hy : feasibleRad q y)
    (ht : outerArc ≤ a) (hu : a ≤ 3/2) : ¬ pairGood p q x y a := by
  have hb : GoodBox positive := by norm_num [GoodBox,positive,first,full,U]
  have hg := separate_ok (phase_outer ht hu) (legal_unsigned h) (legal_unsigned e)
    (length_unsigned hx) (length_unsigned hy) hb hb (unsigned_mem h) (unsigned_mem e) 60 hc
  intro hd
  have he := dist_exact h e x y a
  have ht := cross_nonneg h e
  have hp := (min_positive h).le.trans hx.1
  have hq := (min_positive e).le.trans hy.1
  unfold outerDist at hg
  unfold distTest at he
  rw [unsigned_data,unsigned_data] at hg
  let v := vector p.s p.d p.f
  let w := vector q.s q.d q.f
  have aux : crossTerm v w (K a) (Sn a) ≥ crossTerm
      ⟨v.x,v.y,|v.z|,|v.t|⟩ ⟨w.x,w.y,-|w.z|,-|w.t|⟩ (K a) |Sn a| := by
    unfold crossTerm
    dsimp
    rw [mul_neg,mul_neg,← abs_mul,← abs_mul]
    have hn : 0 ≤ v.x*w.y+v.y*w.x := ht.2
    have hh := mul_le_mul_of_nonneg_right (le_abs_self (Sn a)) hn
    linarith only [hh,neg_le_abs (v.z*w.t),neg_le_abs (v.t*w.z)]
  unfold pairGood at hd
  have hu' := mul_le_mul_of_nonneg_left aux (by positivity : 0 ≤ 2*x*y)
  unfold v w at hu'
  linarith only [hu',hg,he,hd]

end Small
