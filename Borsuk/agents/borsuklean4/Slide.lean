import Bits

noncomputable section
namespace Three.Dense

structure Slide where
  B : Basis
  t : ℝ
  r : ℝ
  lo : 0 ≤ t
  hi : r ≤ 1
  lt : t < r
  short : r-t ≤ 1/1000000

def Flip (z : Slide) (x : Pt) := tint z.B z.t x ≠ tint z.B z.r x

lemma sign_false {q : ℝ} (h : sgn q = false) : q < 0 := by
  simp [sgn] at h; exact h

lemma sign_true {q : ℝ} (h : sgn q = true) : 0 ≤ q := by
  simp [sgn] at h; exact h

variable {x y : Pt} {p : V} {z : Slide}

lemma bit_const (h : bit z.t p ≠ bit z.r p) :
    bit z.t p = fixed p ∧ bit z.r p = !(fixed p) := by
  have ht := z.lt.trans_le z.hi
  have hr := z.hi
  have he : (1-z.t)*cut z.r p - (1-z.r)*cut z.t p = -(z.r-z.t)*p.x := by
    unfold cut;ring
  have hv := sub_pos.mpr z.lt
  have h₀ := sub_pos.mpr ht
  have h₁ := sub_nonneg.mpr hr
  have eq : bit z.t p = fixed p := by
    rw [bit,ite_eq_right ht.ne] at h ⊢
    rcases hr.eq_or_lt with rfl'|rlt
    · simp [bit,rfl'] at h
      exact h
    rw [bit,ite_eq_right rlt.ne] at h
    unfold fixed
    cases a : sgn (cut z.t p) <;> cases b : sgn p.x <;> try rfl
    · have h' : sgn (cut z.r p) = true := by grind
      linarith only [he,mul_nonneg h₀.le (sign_true h'),
        mul_neg_of_pos_of_neg (sub_pos.mpr rlt) (sign_false a),
        mul_nonneg hv.le (sign_true b)]
    have h' : sgn (cut z.r p) = false := by grind
    linarith only [he,mul_neg_of_pos_of_neg h₀ (sign_false h'),
      mul_nonneg h₁ (sign_true a), mul_neg_of_pos_of_neg hv (sign_false b)]
  exact ⟨eq,by grind⟩

lemma Flip.bits (h : Flip z x) :
    bit z.t (z.B.side x) = fixed (z.B.side x) ∧ bit z.r (z.B.side x) = !(fixed (z.B.side x)) := by
  apply bit_const (z := z)
  intro he
  apply h
  simp only [tint,he]

def vec (t : ℝ) : V := ⟨1-t,t⟩
def len (t : ℝ) := Real.sqrt (vec t).sq
def axis (t : ℝ) : V := ⟨(1-t)/len t,t/len t⟩

lemma length_ge (t : ℝ) : 1/2 ≤ len t := by
  apply Real.le_sqrt_of_sq_le
  unfold vec V.sq V.dot
  nlinarith [sq_nonneg (2*t-1)]
lemma length_pos (t : ℝ) : 0 < len t := by linarith [length_ge t]
lemma axis_sq (t : ℝ) : (axis t).sq = 1 := by
  have he : (axis t).sq = (vec t).sq / (len t)^2 := by unfold axis vec V.sq V.dot;ring
  rw [he,← show (len t)^2 = (vec t).sq from Real.sq_sqrt (V.sq_nonneg _)]
  exact div_self (pow_ne_zero _ (length_pos _).ne')

def pm (b : Bool) (v : V) := if b then v else neg v
namespace Slide

def base (z : Slide) := z.B.glob (axis z.t)
def ref (z : Slide) (x : Pt) : V :=
  let v := pm (fixed (z.B.side x)) (z.base)
  if 9/10 ≤ x.i then v else neg (StepVec z.B.up v)

lemma base_sq (z : Slide) : z.base.sq = 1 := (z.B.gdot _ _).trans (axis_sq _)

lemma ref_sq (z : Slide) (x : Pt) : (z.ref x).sq = 1 := by
  have h := z.base_sq
  unfold V.sq V.dot at h
  unfold ref pm
  split_ifs <;> cases z.B.up <;> simp [V.sq,V.dot,neg,StepVec,V.left] <;> linarith

lemma ref_I (hi : I x) (z : Slide) : signed z.base (z.ref x) := by
  simp only [ref,ite_eq_left (show 9/10 ≤ x.i from hi),signed,pm]
  split <;> simp

lemma ref_turn (z : Slide) (gx : x.good) (gy : y.good) (o : Opp x y)
    (fx : Flip z x) (fy : Flip z y) (he : tint z.B z.r x = tint z.B z.t y) :
    z.ref y = StepVec z.B.up (z.ref x) := by
  rcases o with ⟨hi,hj⟩|⟨hj,hi⟩
  · rw [tint_i _ _ hi,tint_j _ _ gy hj,fx.bits.2,fy.bits.1,Prod.mk.injEq] at he
    have hh : ¬ 9/10 ≤ y.i := (disjoint gy · hj)
    simp only [ref,ite_eq_left hi,ite_eq_right hh,he.1]
    cases z.B.up <;> cases fixed (z.B.side y) <;> simp [pm,StepVec,neg,V.left]
  rw [tint_j _ _ gx hj,tint_i _ _ hi,fx.bits.2,fy.bits.1,Prod.mk.injEq] at he
  have hh : ¬ 9/10 ≤ x.i := (disjoint gx · hj)
  simp only [ref,ite_eq_left hi,ite_eq_right hh,he.2]
  cases z.B.up <;> cases fixed (z.B.side y) <;> simp [pm,StepVec,neg,V.left]

lemma translate (z : Slide) (x : Pt) :
    (z.ref x).dot x.b = (pm (fixed (z.B.side x)) (axis z.t)).dot (z.B.side x) := by
  have hz : z.ref x = z.B.glob
      (if 9/10 ≤ x.i then pm (fixed (z.B.side x)) (axis z.t)
        else (pm (fixed (z.B.side x)) (axis z.t)).left) := by
    unfold ref base
    have h (u : V) (b : Bool) : pm b (z.B.glob u) = z.B.glob (pm b u) := by
      cases b
      · simp [pm,Basis.glob,neg,add_comm]
      rfl
    rw [h]
    split
    · rfl
    exact (z.B.twist _).symm
  rw [hz,z.B.global_dot]
  simp only [Basis.side]
  split
  · rfl
  simp only [V.dot,V.left,StepVec,↓reduceIte];ring

end Slide
end Three.Dense

namespace Three.Dense

variable {z : Slide} {x y : Pt} {p : V} {s : ℝ}

lemma alignment {a : V} (ha : a.sq = 1) (hp : p.sq = s^2) (hs : 0 ≤ s)
    (h : 0 ≤ a.dot p) (e : |a.det p| ≤ s/100000) :
    (1-1/1000000000)*s ≤ a.dot p := by
  apply le_of_sq_le_sq _ h
  have he : (a.dot p)^2 + (a.det p)^2 = s^2 := by
    rw [← hp, ← one_mul p.sq, ← ha];unfold V.sq V.dot V.det;ring
  have hh := (sq_le_sq₀ (abs_nonneg _) (div_nonneg hs (by norm_num))).2 e
  rw [sq_abs] at hh
  linarith only [he,hh,sq_nonneg s]

lemma near_of_sign (z : Slide) (hp : p.sq = s^2) (hs : 0 ≤ s)
    (hx : 0 ≤ p.x) (h : 0 ≤ cut z.t p) (h' : cut z.r p ≤ 0) :
    (1-1/1000000000)*s ≤ (axis z.t).dot p := by
  have hx' : p.x ≤ s := by unfold V.sq V.dot at hp; nlinarith [sq_nonneg p.y]
  have hy' : p.y ≤ s := by unfold V.sq V.dot at hp; nlinarith [sq_nonneg p.x]
  have ht := z.lt.trans_le z.hi
  have hl := z.lo
  have hy : 0 ≤ p.y := by
    apply nonneg_of_mul_nonneg_right _ (sub_pos.mpr ht)
    unfold cut at h
    linarith only [h,mul_nonneg hl hx]
  apply alignment (axis_sq _) hp hs
  · have he := length_pos z.t
    unfold axis V.dot
    exact add_nonneg (mul_nonneg (div_nonneg (by linarith) he.le) hx)
      (mul_nonneg (div_nonneg hl he.le) hy)
  have he : (axis z.t).det p = cut z.t p / len z.t := by unfold axis V.det cut; ring
  rw [he,abs_of_nonneg (div_nonneg h (length_pos _).le), div_le_iff₀ (length_pos _)]
  have he' := mul_le_mul z.short (add_le_add hx' hy') (add_nonneg hx hy) (by norm_num)
  unfold cut at *
  linarith only [h',he',mul_le_mul_of_nonneg_left (length_ge z.t) hs,hs]

lemma Flip.close (h : Flip z x) : follows x (z.ref x) := by
  let p := z.B.side x
  have hx : Pos (fixed p) p.x := sign_pos _
  have ht : Pos (fixed p) (cut z.t p) := by rw [← h.bits.1];exact bit_pos _ _
  have hr : Pos (!(fixed p)) (cut z.r p) := by rw [← h.bits.2];exact bit_pos _ _
  have he : (1-1/1000000000)*x.rad ≤ (z.ref x).dot x.b := by
    rw [Slide.translate]
    change _ ≤ (pm (fixed p) _).dot p
    have hl : p.sq = x.rad^2 := z.B.len x
    cases a : fixed p <;> rw [a] at hx ht hr
    · have h₁ : p.x ≤ 0 := hx
      have h₂ : cut z.t p ≤ 0 := ht
      have h₃ : 0 ≤ cut z.r p := hr
      have hv : (neg p).sq = x.rad^2 := by simpa [V.sq,V.dot,neg] using hl
      rw [show (pm false (axis z.t)).dot p = (axis z.t).dot (neg p) by
        simp [pm,neg,V.dot]]
      apply near_of_sign z hv x.rad0 (neg_nonneg.mpr h₁)
      · unfold neg cut; unfold cut at h₂; linarith
      unfold neg cut;unfold cut at h₃;linarith
    exact near_of_sign z hl x.rad0 hx ht hr
  have hv := z.ref_sq x
  have hb := x.rad_sq
  let u := z.ref x
  have hn : (x.b.x-u.x*x.rad)^2 + (x.b.y-u.y*x.rad)^2 ≤ (x.rad/10000)^2 := by
    unfold V.sq V.dot at hv hb he
    unfold u
    linarith only [mul_le_mul_of_nonneg_right he x.rad0, hb,
      congrArg (fun w : ℝ => w*x.rad^2) hv, sq_nonneg x.rad]
  have h0 := div_nonneg x.rad0 (by norm_num : (0:ℝ) ≤ 10000)
  refine ⟨z.ref_sq _,?_,?_⟩
  · apply (sq_le_sq₀ (abs_nonneg _) h0).mp
    rw [sq_abs]
    exact (le_add_of_nonneg_right (sq_nonneg _)).trans hn
  apply (sq_le_sq₀ (abs_nonneg _) h0).mp
  rw [sq_abs]
  exact (le_add_of_nonneg_left (sq_nonneg _)).trans hn

lemma perpendicular (z : Slide) (gx : x.good) (gy : y.good) (o : Opp x y) :
    (z.ref x).dot (z.ref y) = 0 := by
  have swap {x y : Pt} (hi : I x) (hj : J y) (g : y.good) :
      (z.ref x).dot (z.ref y) = 0 := by
    have h : ¬ 9/10 ≤ y.i := (disjoint g · hj)
    simp only [Slide.ref,ite_eq_left (show 9/10 ≤ x.i from hi),ite_eq_right h]
    cases z.B.up <;> cases fixed (z.B.side x) <;> cases fixed (z.B.side y) <;>
      simp [StepVec,V.dot,pm,V.left,neg] <;> ring
  rcases o with ⟨a,b⟩|⟨a,b⟩
  · exact swap a b gy
  rw [V.comm]; exact swap b a gx

end Three.Dense
