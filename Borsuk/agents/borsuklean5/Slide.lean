import Symmetry
import Circle

/-! A sequence of same-label diameters determines pairs of endpoints.
At increasing phases, the later first endpoint and earlier second
endpoint give the expanding distance. -/
noncomputable section
namespace Small

def stepA := 2*Real.pi/24796
def angle (i : Circle) := (i.val:ℝ)*stepA

structure Duo where
  p : Params
  q : Params
  x : ℝ
  y : ℝ
  hp : Legal p
  hq : Legal q
  hx : feasibleRad p x
  hy : feasibleRad q y
  eq : di (data p false x) (data q true y) = (U:ℝ)^4

def Family (S : Finset Circle) (d : Circle → Duo) :=
  ∀ i ∈ S, ∀ k : ℕ, (i+(k:Circle)) ∈ S →
    pairGood (d (i+k)).p (d i).q (d (i+k)).x (d i).y (k*stepA)

def Ban :=
  ∀ (p q : Params) (x y : ℝ) (r : Duo), Legal p → Legal q →
    feasibleRad p x → feasibleRad q y → |q.d| ≤ p.d →
    pairGood p q x y shortArc → pairGood r.p q r.x y buffer →
    pairGood p r.q x r.y middle → False

lemma ps : 0 < stepA := by unfold stepA;positivity
lemma angle_bounds :
    shortArc ≤ 551*stepA ∧ middle ≤ 442*stepA ∧ buffer ≤ 109*stepA ∧
    690*stepA ≤ outerArc ∧ outerArc ≤ 691*stepA ∧ 5919*stepA ≤ 3/2 := by
  norm_num [shortArc,middle,buffer,outerArc,arc,stepA]
  all_goals repeat' constructor
  all_goals linarith only [Real.pi_gt_d6,Real.pi_lt_d6]

lemma family_gap (hc : separate positive positive 60 = true) {S : Finset Circle}
    {d : Circle → Duo} (h : Family S d) (i : Circle) (hi : i ∈ S) (k : ℕ)
    (hl : 691 ≤ k) (hu : k ≤ 5919) : i+(k:Circle) ∉ S := by
  intro hk
  have hh : 691*stepA ≤ k*stepA := mul_le_mul_of_nonneg_right (by exact_mod_cast hl) ps.le
  have he : k*stepA ≤ 5919*stepA := mul_le_mul_of_nonneg_right (by exact_mod_cast hu) ps.le
  exact outer_impossible hc (d (i+k)).hp (d i).hq (d (i+k)).hx (d i).hy
    (angle_bounds.2.2.2.2.1.trans hh) (he.trans angle_bounds.2.2.2.2.2) (h i hi k hk)

lemma Ban.abs (h : Ban) (p q : Params) (x y : ℝ) (r : Duo) (hp : Legal p)
    (hq : Legal q) (hx : feasibleRad p x) (hy : feasibleRad q y) (ho : |q.d| ≤ |p.d|)
    (h₁ : pairGood p q x y shortArc) (h₂ : pairGood r.p q r.x y buffer)
    (h₃ : pairGood p r.q x r.y middle) : False := by
  rcases le_total 0 p.d with hl|hl
  · rw [abs_of_nonneg hl] at ho
    exact h p q x y r hp hq hx hy ho h₁ h₂ h₃
  have h₀ : ∀ p q x y, di (data (spin p) false x) (data (spin q) true y) =
      di (data p false x) (data q true y) := by
    intro p q x y
    simpa [rotate] using spinning p q x y 0
  let r' : Duo := ⟨spin r.p,spin r.q,r.x,r.y,legal_spin r.hp,legal_spin r.hq,
    length_spin r.hx,length_spin r.hy,(h₀ ..).trans r.eq⟩
  apply h (spin p) (spin q) x y r' (legal_spin hp) (legal_spin hq) (length_spin hx) (length_spin hy)
  · simpa [spin,abs_of_nonpos hl] using ho
  all_goals unfold pairGood;rwa [spinning]

def between (x y : Duo) (a : ℝ) := pairGood y.p x.q y.x x.y a

lemma between_rev {x y : Duo} {a : ℝ} (h : between x y a) : pairGood x.q y.p x.y y.x a := by
  unfold pairGood;rw [swap_order y.hp x.hq];exact h

def invert (r : Duo) : Duo :=
  ⟨r.q,r.p,r.y,r.x,r.hq,r.hp,r.hy,r.hx,by
    have hh := swap_order r.hp r.hq r.x r.y 0
    simp [rotate] at hh
    exact hh.trans r.eq⟩

lemma between.smaller {x y : Duo} {a b : ℝ} (h : between x y b) (ha : 0 ≤ a)
    (hl : a ≤ b) (hu : b ≤ outerArc) : between x y a :=
  monotone y.hp x.hq y.hx x.hy ha hl hu h

lemma family_cut (hban : Ban) {S : Finset Circle} {d : Circle → Duo} (h : Family S d)
    (i : Circle) (hi : i ∈ S) (k : ℕ) (hl : 551 ≤ k) (hu : k ≤ 690) (hj : i+(k:Circle) ∈ S) :
    (∀ m : ℕ, 442 ≤ m → m+109 ≤ k → i+(m:Circle) ∉ S) ∨
    (∀ m : ℕ, 109 ≤ m → m+442 ≤ k → i+(m:Circle) ∉ S) := by
  let x := d i
  let y := d (i+k)
  have he : k*stepA ≤ outerArc := le_trans (mul_le_mul_of_nonneg_right
    (by exact_mod_cast hu : (k:ℝ) ≤ 690) ps.le) angle_bounds.2.2.2.1
  have hh : between x y (k*stepA) := h i hi k hj
  have h₁ := hh.smaller (a := shortArc) (by norm_num [shortArc,arc])
    (angle_bounds.1.trans (mul_le_mul_of_nonneg_right (by exact_mod_cast hl) ps.le)) he
  have aux {a b : ℝ} {m : ℕ} (hm : m ≤ k) (ha : 0 ≤ a) (hb : 0 ≤ b)
      (hl : a ≤ m*stepA) (hu : b ≤ (k-m:ℕ)*stepA) (hm' : i+(m:Circle) ∈ S) :
      between x (d (i+m)) a ∧ between (d (i+m)) y b := by
    have hi' : between x (d (i+m)) (m*stepA) := h i hi m hm'
    have hz : i+(m:Circle)+((k-m:ℕ):Circle) = i+k := by
      rw [Nat.cast_sub hm];abel
    have hf := h _ hm' (k-m) (by rw [hz];exact hj)
    rw [hz] at hf
    have hg : between (d (i+m)) y ((k-m:ℕ)*stepA) := hf
    exact ⟨hi'.smaller ha hl ((mul_le_mul_of_nonneg_right (by exact_mod_cast hm) ps.le).trans he),
      hg.smaller hb hu ((mul_le_mul_of_nonneg_right (by exact_mod_cast Nat.sub_le k m) ps.le).trans he)⟩
  rcases le_total |x.q.d| |y.p.d| with h₀|h₀
  · right
    intro m hm hm' hz
    obtain ⟨a,b⟩ := aux (m:=m) (a:=buffer) (b:=middle) (by omega)
      (by norm_num [buffer,arc]) (by norm_num [middle,arc])
      (angle_bounds.2.2.1.trans (mul_le_mul_of_nonneg_right (by exact_mod_cast hm) ps.le))
      (angle_bounds.2.1.trans (mul_le_mul_of_nonneg_right
        (by exact_mod_cast (show 442 ≤ k-m by omega)) ps.le)) hz
    exact hban.abs y.p x.q y.x x.y _ y.hp x.hq y.hx x.hy h₀ h₁ a b
  left
  intro m hm hm' hz
  obtain ⟨a,b⟩ := aux (m:=m) (a:=middle) (b:=buffer) (by omega)
    (by norm_num [middle,arc]) (by norm_num [buffer,arc])
    (angle_bounds.2.1.trans (mul_le_mul_of_nonneg_right (by exact_mod_cast hm) ps.le))
    (angle_bounds.2.2.1.trans (mul_le_mul_of_nonneg_right
      (by exact_mod_cast (show 109 ≤ k-m by omega)) ps.le)) hz
  exact hban.abs x.q y.p x.y y.x (invert (d (i+m))) x.hq y.hp x.hy y.hx h₀
    (between_rev h₁) (between_rev b) (between_rev a)

end Small
