import Traverse
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Working scale U for directional, radial and actual point coordinates. -/
noncomputable section
namespace Small

def Mem (a : I) (x : ℝ) := (a.l:ℝ) ≤ x ∧ x ≤ a.h
def Inside (a : Box) (s d f : ℝ) := Mem a.s s ∧ Mem a.d d ∧ Mem a.f f

lemma u : (U:ℝ) = 10000000 := by norm_num [U]
lemma u0 : 0 < (U:ℝ) := by rw [u];norm_num
lemma t : (T:ℝ) = 1000000000000 := by norm_num [T]
lemma t0 : 0 < (T:ℝ) := by rw [t];norm_num

variable {a b : I} {x y : ℝ}

lemma Mem.bot (h : Mem a x) : (a.bot:ℝ) ≤ |x| := by
  unfold I.bot
  push_cast
  exact max_le (abs_nonneg _) (max_le (h.1.trans (le_abs_self _))
    (le_trans (neg_le_neg h.2) (neg_le_abs _)))

lemma Mem.top (h : Mem a x) : |x| ≤ (a.top:ℝ) := by
  unfold I.top
  push_cast
  rw [abs_le]
  exact ⟨neg_le.mp ((neg_le_neg h.1).trans (le_max_right _ _)),h.2.trans (le_max_left _ _)⟩

lemma Mem.bot2 (h : Mem a x) : (a.bot:ℝ)^2 ≤ x^2 := by
  have hp : (0:ℝ) ≤ a.bot := by unfold I.bot;push_cast;exact le_max_left _ _
  simpa only [sq_abs] using pow_le_pow_left₀ hp h.bot 2

lemma Mem.top2 (h : Mem a x) : x^2 ≤ (a.top:ℝ)^2 := by
  simpa only [sq_abs] using pow_le_pow_left₀ (abs_nonneg _) h.top 2

lemma Mem.cap (h : Mem a x) {z : ℤ} (hz : |x| ≤ z) : Mem (a.cap z) x := by
  unfold Mem I.cap
  push_cast
  exact ⟨max_le h.1 (abs_le.mp hz).1,le_min h.2 (abs_le.mp hz).2⟩

lemma Mem.nonempty (h : Mem a x) : a.empty = false := by
  have hl : a.l ≤ a.h := by exact_mod_cast h.1.trans h.2
  simp [I.empty,hl]

lemma floor_le {p q : ℤ} (hq : 0 < q) :
    ((p/q:ℤ):ℝ) ≤ (p:ℝ)/q := by
  rw [le_div_iff₀ (by exact_mod_cast hq : (0:ℝ) < q)]
  exact_mod_cast Int.ediv_mul_le p (ne_of_gt hq)

lemma ceil_ge {p q : ℤ} (hq : 0 < q) :
    (p:ℝ)/q ≤ (ceil p q:ℝ) := by
  have hh := floor_le (p := -p) hq
  unfold ceil;push_cast
  push_cast at hh
  rw [neg_div] at hh
  linarith only [hh]

lemma down_pos (n : ℤ) : 0 ≤ (down n:ℝ) := by
  simp only [down];split <;> positivity

lemma down_sq {n : ℤ} (hh : 0 ≤ n) : (down n:ℝ)^2 ≤ n := by
  simp only [down];split
  next h => rw [sq];exact_mod_cast h
  norm_num;exact_mod_cast hh

lemma up_pos {n : ℤ} : 0 ≤ (up n:ℝ) := by
  simp only [up];split
  · positivity
  split
  · positivity
  next h =>
    push_cast
    have hu : (0:ℤ) < n := lt_of_le_of_lt (by positivity) (lt_of_not_ge h)
    positivity

lemma up_sq (n : ℤ) : (n:ℝ) ≤ (up n:ℝ)^2 := by
  rw [sq]
  simp only [up];split
  next h => exact_mod_cast h
  split
  next h => exact_mod_cast h
  push_cast
  nlinarith [sq_nonneg ((n:ℝ)+1/2)]

lemma rad_down {n w : ℤ} (hn : 0 ≤ n) (hw : 0 < w) :
    (rad n w:ℝ)^2 ≤ (n:ℝ)*U^2/w := by
  have hd : 0 ≤ n*(U*U)/w := Int.ediv_nonneg (by unfold U; positivity) hw.le
  exact (down_sq hd).trans (by simpa [sq] using floor_le (p := n*(U*U)) hw)

lemma rad_up {n w : ℤ} (hw : 0 < w) :
    (n:ℝ)*U^2/w ≤ (ru n w:ℝ)^2 := by
  apply le_trans _ (up_sq _)
  simpa [sq] using ceil_ge (p := n*(U*U)) hw

lemma Mem.mid (h : Mem a x) : |x-a.mid| ≤ (a.rad:ℝ) := by
  have h₀ : a.mid*2 ≤ a.l+a.h := by unfold I.mid;omega
  have he : (a.mid:ℝ)*2 ≤ a.l+a.h := by exact_mod_cast h₀
  unfold I.rad;push_cast
  rw [abs_le];constructor <;> linarith [h.1,h.2]

lemma mag_spec (n : ℤ) : (mag n:ℝ) = |(n:ℝ)| := by
  simp [mag,abs_eq_max_neg]

lemma Mem.low (h : Mem a x) (g : Mem b y) : (a.low b:ℝ) ≤ x*y := by
  unfold I.low;push_cast
  rcases le_total 0 y with hy|hy
  · apply le_trans _ (mul_le_mul_of_nonneg_right h.1 hy)
    rcases le_total 0 (a.l:ℝ) with hl|hl
    · exact le_trans (min_le_of_left_le (min_le_left _ _)) (mul_le_mul_of_nonneg_left g.1 hl)
    exact le_trans (min_le_of_left_le (min_le_right _ _)) (mul_le_mul_of_nonpos_left g.2 hl)
  apply le_trans _ (mul_le_mul_of_nonpos_right h.2 hy)
  rcases le_total 0 (a.h:ℝ) with hl|hl
  · exact le_trans (min_le_of_right_le (min_le_left _ _)) (mul_le_mul_of_nonneg_left g.1 hl)
  exact le_trans (min_le_of_right_le (min_le_right _ _)) (mul_le_mul_of_nonpos_left g.2 hl)

end Small
