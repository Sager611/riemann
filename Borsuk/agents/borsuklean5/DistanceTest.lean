import TreeBound

noncomputable section
namespace Small

def crossTerm (a b : Vec ℝ) (k l : ℝ) :=
  k*(a.x*b.x-a.y*b.y)-l*(a.x*b.y+a.y*b.x)+a.z*b.t+a.t*b.z

def score (outer : Bool) (x y : Vec I) :=
  let c := x.x.l*y.x.l - x.y.h*y.y.h
  let z := x.x.h*y.y.h+x.y.h*y.x.h
  if outer then 786256902960*c-617899735030*z-T*(x.z.top*y.t.top+x.t.top*y.z.top)
  else 763908125840*c-645325015225*z+T*(x.z.low y.t+x.t.low y.z)

def minK (outer : Bool) : ℝ := if outer then 786256902960 else 763908125840
def maxL (outer : Bool) : ℝ := if outer then 617899735030 else 645325015225

def Compatible (outer : Bool) (k l : ℝ) := minK outer ≤ k*T ∧ l*T ≤ maxL outer

lemma adverse {a b : I} {x y : ℝ} (h : Mem a x) (g : Mem b y) :
    -(a.top:ℝ)*b.top ≤ x*y := by
  rw [neg_mul]
  exact neg_le.mp ((neg_le_abs _).trans (by
    rw [abs_mul]
    exact mul_le_mul h.top g.top (abs_nonneg _) ((abs_nonneg _).trans h.top)))

lemma score_bound {x y : Vec ℝ} {a b : Vec I}
    {k l : ℝ} {o : Bool} (h : Compatible o k l) (hx : Hits a x) (hy : Hits b y)
    (ha : 0 ≤ a.x.l) (hb : 0 ≤ b.x.l) (hc : 0 ≤ a.y.l) (hd : 0 ≤ b.y.l)
    (he : 0 ≤ a.x.l*b.x.l - a.y.h*b.y.h) :
    (score o a b:ℝ) ≤ T*(if o then crossTerm x ⟨y.x,y.y,-y.z,-y.t⟩ k l else crossTerm x y k l) := by
  have x₀ := le_trans (by exact_mod_cast ha : (0:ℝ) ≤ a.x.l) hx.1.1
  have y₀ := le_trans (by exact_mod_cast hb : (0:ℝ) ≤ b.x.l) hy.1.1
  have x₁ := le_trans (by exact_mod_cast hc : (0:ℝ) ≤ a.y.l) hx.2.1.1
  have y₁ := le_trans (by exact_mod_cast hd : (0:ℝ) ≤ b.y.l) hy.2.1.1
  have hp := mul_le_mul hx.1.1 hy.1.1 (by exact_mod_cast hb) x₀
  have hu := mul_le_mul hx.2.1.2 hy.2.1.2 y₁ (x₁.trans hx.2.1.2)
  have he' : (0:ℝ) ≤ a.x.l*(b.x.l:ℝ)-a.y.h*(b.y.h:ℝ) := by exact_mod_cast he
  have hm : 0 ≤ k*T := le_trans (by cases o <;> norm_num [minK]) h.1
  have hk := mul_le_mul h.1 (sub_le_sub hp hu) he' hm
  have hh := add_le_add (mul_le_mul hx.1.2 hy.2.1.2 y₁ (x₀.trans hx.1.2))
    (mul_le_mul hx.2.1.2 hy.1.2 y₀ (x₁.trans hx.2.1.2))
  have hl := mul_le_mul h.2 hh (by positivity) (by cases o <;> norm_num [maxL])
  unfold crossTerm
  cases o
  · have hf := mul_le_mul_of_nonneg_left
      (add_le_add (hx.2.2.1.low hy.2.2.2) (hx.2.2.2.low hy.2.2.1)) t0.le
    simp [score,minK,maxL] at hk hl ⊢
    linarith only [hk,hl,hf]
  have neg {a : I} {x : ℝ} (h : Mem a x) : Mem a.neg (-x) := by
    unfold I.neg Mem;push_cast;exact ⟨neg_le_neg h.2,neg_le_neg h.1⟩
  have hf := mul_le_mul_of_nonneg_left
    (add_le_add (adverse hx.2.2.1 (neg hy.2.2.2)) (adverse hx.2.2.2 (neg hy.2.2.1))) t0.le
  have e (i : I) : i.neg.top = i.top := by simp [I.top,I.neg,max_comm]
  rw [e,e] at hf
  simp [score,minK,maxL] at hk hl ⊢
  linarith only [hk,hl,hf]

def distTest (p q : Params) (x y k l : ℝ) :=
  (U:ℝ)^2*(x^2+y^2-(U:ℝ)^2) + 2*x*y*
    crossTerm (vector p.s p.d p.f) (vector q.s q.d q.f) k l

def outerDist (p q : Params) (x y k l : ℝ) :=
  let v := vector q.s q.d q.f
  (U:ℝ)^2*(x^2+y^2-(U:ℝ)^2) + 2*x*y*
    crossTerm (vector p.s p.d p.f) ⟨v.x,v.y,-v.z,-v.t⟩ k l

lemma test_ok {p q : Params} {a b : Box} {o : Bool} {x y k l : ℝ}
    (h : Compatible o k l) (hp : Legal p) (hq : Legal q)
    (ht : feasibleLength p.s p.d p.f x) (ht' : feasibleLength q.s q.d q.f y)
    (h₁ : Covers a p) (h₂ : Covers b q) (ha : GoodBox a) (hb : GoodBox b)
    (he : dtest a b o = true) : 0 < (if o then outerDist p q x y k l else distTest p q x y k l) := by
  have hh := of_decide_eq_true he
  obtain ⟨hl,hn,hx,hy,hd⟩ := hh
  have hx' : (0:ℝ) ≤ len a := by exact_mod_cast hx
  have hy' : (0:ℝ) ≤ len b := by exact_mod_cast hy
  have hxx := (len_spec hp h₁ ha).trans ht.1
  have hyy := (len_spec hq h₂ hb).trans ht'.1
  have hw := width_mono hp h₁ ha
  have hw' := width_mono hq h₂ hb
  have hg := score_bound h (dir_hits hp h₁ ha) (dir_hits hq h₂ hb) hw.1 hw'.1 hw.2.1 hw'.2.1 hl
  have hu : (0:ℝ) ≤ (score o (direction a) (direction b):ℝ) := by
    exact_mod_cast le_of_lt hn
  have hc : (0:ℝ) < T*(U:ℝ)^2*((len a:ℝ)^2+(len b:ℝ)^2-(U:ℝ)^2) +
      2*len a*(len b:ℝ)*score o (direction a) (direction b) := by
    simp only [sq];exact_mod_cast hd
  have hk := mul_le_mul (mul_le_mul hxx hyy hy' (hx'.trans hxx)) hg hu
    (mul_nonneg (hx'.trans hxx) (hy'.trans hyy))
  have hs := mul_le_mul_of_nonneg_left
    (add_le_add (pow_le_pow_left₀ hx' hxx 2) (pow_le_pow_left₀ hy' hyy 2))
    (mul_nonneg t0.le (sq_nonneg (U:ℝ)))
  apply pos_of_mul_pos_right _ t0.le
  cases o <;> simp only [distTest,outerDist,Bool.false_eq_true,↓reduceIte] at hk ⊢ <;>
    linarith only [hs,hc,hk]

end Small
