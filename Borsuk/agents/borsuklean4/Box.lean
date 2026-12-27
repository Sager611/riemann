import Terms
import Checker

/-! Fixed point intervals. Empty and inverted boxes are allowed.
All soundness lemmas refer only to points enclosed by the box. -/
namespace Three.Cert

noncomputable def val (a : ℤ) := (a : ℝ) / (Q : ℝ)

lemma qpos : 0 < (Q : ℝ) := by norm_num [Q]
lemma qI : 0 < Q := by decide

@[simp] lemma val_le {a b : ℤ} : val a ≤ val b ↔ a ≤ b := by
  simp [val, div_le_div_iff_of_pos_right qpos]

@[simp] lemma val_lt {a b : ℤ} : val a < val b ↔ a < b := by
  simp [val, div_lt_div_iff_of_pos_right qpos]

@[simp] lemma vzero : val 0 = 0 := by simp [val]
@[simp] lemma vone : val Q = 1 := div_self qpos.ne'
@[simp] lemma val_add (a b : ℤ) : val (a+b) = val a + val b := by simp [val, add_div]
@[simp] lemma val_sub (a b : ℤ) : val (a-b) = val a - val b := by simp [val, sub_div]
@[simp] lemma val_neg (a : ℤ) : val (-a) = -val a := by simp [val, neg_div]
@[simp] lemma val_min (a b : ℤ) : val (min a b) = min (val a) (val b) :=
  (show Monotone val from fun _ _ h => val_le.mpr h).map_min
@[simp] lemma val_max (a b : ℤ) : val (max a b) = max (val a) (val b) :=
  (show Monotone val from fun _ _ h => val_le.mpr h).map_max

lemma down_spec (a : ℤ) {b : ℤ} (hb : 0 < b) : ((a/b : ℤ) : ℝ) * b ≤ a := by
  exact_mod_cast Int.ediv_mul_le a hb.ne'

lemma up_spec (a : ℤ) {b : ℤ} (hb : 0 < b) : (a : ℝ) ≤ (up a b : ℝ) * b := by
  have h := down_spec (-a) hb
  push_cast at h
  unfold up; push_cast; linarith

lemma down_div (a : ℤ) {b : ℤ} (hb : 0 < b) :
    val (a * Q / b) ≤ (a:ℝ) / b := by
  have h := down_spec (a * Q) hb
  rw [Int.cast_mul] at h
  exact (div_le_div_iff₀ qpos (by exact_mod_cast hb : (0:ℝ) < b)).2 h

lemma up_div (a : ℤ) {b : ℤ} (hb : 0 < b) :
    (a:ℝ) / b ≤ val (up (a * Q) b) := by
  have h := up_spec (a * Q) hb
  rw [Int.cast_mul] at h
  exact (div_le_div_iff₀ (by exact_mod_cast hb : (0:ℝ) < b) qpos).2 h

lemma up_prod {a b d : ℤ} (hd : 0 < d) :
    val a * val b / val d ≤ val (up (a*b) d) := by
  have h := up_spec (a * b) hd
  rw [Int.cast_mul] at h
  have hq := qpos
  have hp : (0:ℝ) < d := by exact_mod_cast hd
  unfold val
  field_simp
  linarith only [h]

namespace Box

structure Has (a : Box) (x : ℝ) : Prop where
  lo : val a.l ≤ x
  hi : x ≤ val a.h

variable {a b : Box} {x y : ℝ}

lemma unit : one.Has 1 := ⟨vone.le, vone.ge⟩
lemma point_spec (n : ℤ) : (point n).Has (val n) := ⟨le_rfl, le_rfl⟩
lemma span_spec (n : ℤ) {d : ℤ} (hd : 0 < d) : (span n d).Has ((n:ℝ) / d) :=
  ⟨down_div n hd, up_div n hd⟩

lemma Has.add (h : a.Has x) (g : b.Has y) : (a+b).Has (x+y) := by
  constructor
  · exact (val_add _ _).le.trans (add_le_add h.lo g.lo)
  exact (add_le_add h.hi g.hi).trans (val_add _ _).ge

lemma Has.sub (h : a.Has x) (g : b.Has y) : (a-b).Has (x-y) :=
  ⟨(val_sub _ _).le.trans (sub_le_sub h.lo g.hi), (sub_le_sub h.hi g.lo).trans (val_sub _ _).ge⟩

lemma Has.neg (h : a.Has x) : (-a).Has (-x) :=
  ⟨(val_neg _).le.trans (neg_le_neg h.hi), (neg_le_neg h.lo).trans (val_neg _).ge⟩

lemma Has.meet (h : a.Has x) (g : b.Has x) : (a.meet b).Has x :=
  ⟨(val_max _ _).le.trans (max_le h.lo g.lo), (le_min h.hi g.hi).trans (val_min _ _).ge⟩

lemma rect {l r p q u v : ℝ} (hl : l ≤ x) (hr : x ≤ r) (hp : p ≤ y) (hq : y ≤ q)
    (h₁ : u ≤ l*p ∧ l*p ≤ v) (h₂ : u ≤ l*q ∧ l*q ≤ v)
    (h₃ : u ≤ r*p ∧ r*p ≤ v) (h₄ : u ≤ r*q ∧ r*q ≤ v) :
    u ≤ x*y ∧ x*y ≤ v := by
  have line {a b c d : ℝ} (ha : a ≤ b) (hb : b ≤ c)
      (h : u ≤ a*d ∧ a*d ≤ v) (g : u ≤ c*d ∧ c*d ≤ v) :
      u ≤ b*d ∧ b*d ≤ v := by
    rcases le_total 0 d with he | he
    · exact ⟨h.1.trans (mul_le_mul_of_nonneg_right ha he),
        (mul_le_mul_of_nonneg_right hb he).trans g.2⟩
    exact ⟨g.1.trans (mul_le_mul_of_nonpos_right hb he),
      (mul_le_mul_of_nonpos_right ha he).trans h.2⟩
  rw [mul_comm]
  apply line hp hq
  · rw [mul_comm]; exact line hl hr h₁ h₃
  rw [mul_comm]; exact line hl hr h₂ h₄

lemma Has.mul (h : a.Has x) (g : b.Has y) : (a*b).Has (x*y) := by
  have aux {l r i j : ℤ} (hl : l ≤ i*j) (hr : i*j ≤ r) :
      val (l/Q) ≤ val i * val j ∧ val i * val j ≤ val (up r Q) := by
    have h₁ : ((l/Q : ℤ) : ℝ) * Q ≤ (i:ℝ)*j :=
      (down_spec l qI).trans (by exact_mod_cast hl)
    have h₂ : (i:ℝ)*j ≤ (up r Q:ℝ)*Q := (le_trans (by exact_mod_cast hr) (up_spec r qI))
    have hq := qpos
    unfold val
    constructor <;> field_simp
    · exact h₁
    linarith only [h₂]
  have h₁ := rect (u := val (a.mul b).l) (v := val (a.mul b).h) h.lo h.hi g.lo g.hi
  have h₂ : val (a.mul b).l ≤ x*y ∧ x*y ≤ val (a.mul b).h := by
    apply h₁
    all_goals unfold Box.mul; apply aux <;> omega
  exact ⟨h₂.1, h₂.2⟩

end Box
end Three.Cert
