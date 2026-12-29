import SmallI
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Real.Pi.Bounds

namespace Small

def P : ℤ := 10^48

structure Around where
  c : ℤ
  s : ℤ
  err : ℤ

def Around.dbl (a : Around) : Around :=
  ⟨(a.c*a.c-a.s*a.s)/P,2*a.c*a.s/P,3*a.err+1⟩

def exact (a : Around) (x : ℝ) :=
  |(a.c:ℝ)-Real.cos x*P| ≤ a.err ∧ |(a.s:ℝ)-Real.sin x*P| ≤ a.err

def short (a : Around) := decide (0 ≤ a.err ∧ 2*(mag a.c + mag a.s) ≤ 3*P)

def checkTrig (a : Around) : ℕ → Bool
  | 0 => true
  | n+1 => short a && checkTrig a.dbl n

def lastTrig (a : Around) : ℕ → Around
  | 0 => a
  | n+1 => lastTrig a.dbl n

lemma near (x : ℤ) : |((x/P:ℤ):ℝ)*P - x| ≤ (P:ℝ) := by
  have hh : x/P*P+x%P=x := by rw [add_comm,mul_comm,Int.emod_add_mul_ediv]
  have h : |x/P*P - x| ≤ P := by
    rw [abs_le]
    have hn := Int.emod_nonneg x (by decide : P ≠ 0)
    have hu := Int.emod_lt_of_pos x (by decide : 0 < P)
    omega
  exact_mod_cast h

lemma rotation_bound (x : ℝ) : |Real.cos x| + |Real.sin x| ≤ 3/2 := by
  apply le_of_sq_le_sq _ (by norm_num)
  linarith only [sq_nonneg (|Real.cos x|-|Real.sin x|),sq_abs (Real.cos x),sq_abs (Real.sin x),
    Real.sin_sq_add_cos_sq x]

lemma dbl_spec {a : Around} {x : ℝ} (h : exact a x) (g : short a = true) :
    exact a.dbl (2*x) := by
  have hp : (0:ℝ) < P := by norm_num [P]
  have hs : (0:ℝ) ≤ a.err := by exact_mod_cast (of_decide_eq_true g).1
  have he : 2*(|(a.c:ℝ)|+|(a.s:ℝ)|) ≤ 3*P := by exact_mod_cast (of_decide_eq_true g).2
  have eq : Real.cos (2*x) = Real.cos x ^2 - Real.sin x ^2 := by
    rw [Real.cos_two_mul];linarith [Real.sin_sq_add_cos_sq x]
  have mul {u : ℝ} (hu : |u| ≤ a.err) (v : ℝ) :
      -(|v| *a.err) ≤ u*v ∧ u*v ≤ |v| *a.err := by
    rw [← abs_le,abs_mul,mul_comm]
    exact mul_le_mul_of_nonneg_left hu (abs_nonneg _)
  have aux := mul_le_mul_of_nonneg_right he hs
  have hg := mul_le_mul_of_nonneg_right (rotation_bound x) (mul_nonneg hp.le hs)
  have cc := mul h.1 (a.c:ℝ)
  have cs := mul h.1 (a.s:ℝ)
  have sc := mul h.2 (a.c:ℝ)
  have ss := mul h.2 (a.s:ℝ)
  have rc := mul h.1 (Real.cos x*P)
  have rs := mul h.2 (Real.sin x*P)
  have rr := mul h.1 (Real.sin x*P)
  have rt := mul h.2 (Real.cos x*P)
  simp only [abs_mul,abs_of_pos hp] at rc rs rr rt
  constructor
  · have hh := near (a.c*a.c-a.s*a.s)
    rw [abs_le] at hh
    push_cast at hh
    unfold Around.dbl
    rw [eq,abs_le];push_cast
    constructor <;> apply le_of_mul_le_mul_right _ hp <;> linarith only [aux,hg,cc,ss,rc,rs,hh]
  have hh := near (2*a.c*a.s)
  rw [abs_le] at hh
  push_cast at hh
  unfold Around.dbl
  rw [Real.sin_two_mul,abs_le];push_cast
  constructor <;> apply le_of_mul_le_mul_right _ hp <;> linarith only [aux,hg,cs,sc,rr,rt,hh]

lemma trig {a : Around} {x : ℝ} (h : exact a x) (n : ℕ) (g : checkTrig a n = true) :
    exact (lastTrig a n) (2^n*x) := by
  induction n generalizing a x with
  | zero => simpa [lastTrig]
  | succ n ih =>
    obtain ⟨h₁,h₂⟩ := Bool.and_eq_true_iff.mp g
    rw [lastTrig,pow_succ,mul_assoc]
    exact ih (dbl_spec h h₁) h₂

def start (i : ℕ) : Around :=
  let v : ℤ := i*P/(100000*2^34)
  ⟨P-(v*v)/(2*P),v,10^18⟩

lemma initial_trig (i : ℕ) (hi : i ≤ 150000) :
    exact (start i) ((i:ℝ)/(100000*2^34)) := by
  let x := (i:ℝ)/(100000*2^34)
  have hp : 0 < (P:ℝ) := by norm_num [P]
  have hx : 0 ≤ x := by unfold x;positivity
  have hu : x ≤ 1/10^10 := by
    have hg : (i:ℝ) ≤ 150000 := by exact_mod_cast hi
    unfold x;linarith
  have hs := Real.abs_sub_sin_le x
  rw [abs_le,abs_of_nonneg hx] at hs
  have hc := Real.abs_sub_sin_le (x/2)
  rw [abs_le,abs_of_nonneg (by positivity : 0 ≤ x/2)] at hc
  have hq : 0 ≤ Real.sin (x/2) := Real.sin_nonneg_of_nonneg_of_le_pi
    (by positivity) (by linarith [Real.pi_gt_three])
  have ht := Real.sin_le (by positivity : 0 ≤ x/2)
  have he : Real.cos x = 1 - 2*Real.sin (x/2)^2 := by
    have := Real.cos_two_mul (x/2)
    rw [mul_div_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0)] at this
    linarith [Real.sin_sq_add_cos_sq (x/2)]
  have heq : (((i:ℤ)*P/(100000*2^34):ℤ):ℝ) = x*P := by
    have h : (100000*2^34:ℤ) ∣ P := by decide
    have ha := Int.ediv_mul_cancel (dvd_mul_of_dvd_right h (i:ℤ))
    unfold x
    rw [div_mul_eq_mul_div,eq_div_iff (by norm_num : (100000*2^34:ℝ) ≠ 0)]
    exact_mod_cast ha
  have hd : (x/2)^2 - Real.sin (x/2)^2 ≤ x^4/48 := by
    linarith only [mul_le_mul_of_nonneg_left hc.2 hx,sq_nonneg (x/2-Real.sin (x/2))]
  have hf := pow_le_pow_left₀ hq ht 2
  have hg := pow_le_pow_left₀ hx hu 4
  have hh := pow_le_pow_left₀ hx hu 3
  have ht' : (0:ℝ) ≤ x/2-Real.sin (x/2) := sub_nonneg.mpr ht
  change exact (start i) x
  unfold exact start
  dsimp only
  constructor
  · let v : ℤ := i*P/(100000*2^34)
    have hne := near ((v*v)/2)
    have hv : ((v*v/2:ℤ):ℝ) = (x*P)^2/2 := by
      have h : 2 ∣ v := by
        unfold v
        rw [Int.mul_ediv_assoc _ (by decide : (100000*2^34:ℤ) ∣ P)]
        exact dvd_mul_of_dvd_right (by decide) _
      rw [eq_div_iff (by norm_num : (2:ℝ) ≠ 0),← heq,sq]
      exact_mod_cast Int.ediv_mul_cancel (dvd_mul_of_dvd_left h v)
    rw [abs_le,hv,Int.ediv_ediv_of_nonneg (by norm_num : (0:ℤ) ≤ 2)] at hne
    push_cast
    rw [abs_le]
    constructor <;> apply le_of_mul_le_mul_right _ hp <;>
      simp only [v] at hne <;>
      norm_num [P] at hne ⊢ <;> linarith only [hne,hd,hf,hg,he]
  rw [heq,abs_le];norm_num [P]
  constructor <;> linarith only [hs,hh]

end Small
