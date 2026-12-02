import L7DRChk
import L7DRRed

/-! # Soundness of the DR5TREE checker (agent lean7)

treeFileOK Q j i F = true ⇒ for every real y ∈ ℝ¹¹ satisfying the file rows and the BOUNDS box of slice j, with
E(y) (Gram matrix of cell i) symmetric PSD: every direction d ≠ 0 is good, DirGoodE E(y) c(y) d, where c(y) are the
offsets of the rule of slice j (LEAN_IFACE v3 §3). -/

open scoped InnerProductSpace

namespace DRC
open L7B P7Red P7Red.DRT

/-! ## 1. Arrays, order operations, sums -/

theorem AV.g_ofFn {n : ℕ} (f : Fin n → ℚ) (i : ℕ) (h : i < n) : (AV.ofFn f).g i = f ⟨i, h⟩ := by
  simp [AV.g, AV.ofFn, Array.getD, h]

@[simp] theorem mk4_v4 (f : Fin 4 → ℚ) (j : Fin 4) : (mk4 f).v4 j = f j := by
  simp only [mk4, AV.v4]
  exact AV.g_ofFn f j.val j.isLt

@[simp] theorem mk11_v11 (f : Fin 11 → ℚ) (k : Fin 11) : (mk11 f).v11 k = f k := by
  simp only [mk11, AV.v11]
  exact AV.g_ofFn f k.val k.isLt

@[simp] theorem mk44_m44 (f : Fin 4 → Fin 4 → ℚ) (j l : Fin 4) : (mk44 f).m44 j l = f j l := by
  simp only [mk44, AV.m44]
  rw [AV.g_ofFn _ (4 * j.val + l.val) (by omega)]
  show f ⟨(4 * j.val + l.val) / 4, _⟩ ⟨(4 * j.val + l.val) % 4, _⟩ = f j l
  congr 1 <;> apply Fin.ext <;> simp only <;> omega

@[simp] theorem mkE_e (f : Fin 11 → Fin 4 → Fin 4 → ℚ) (k : Fin 11) (j l : Fin 4) : (mkE f).e k j l = f k j l := by
  simp only [mkE, AV.e]
  rw [AV.g_ofFn _ (16 * k.val + 4 * j.val + l.val) (by omega)]
  show f ⟨(16 * k.val + 4 * j.val + l.val) / 16, _⟩ ⟨(16 * k.val + 4 * j.val + l.val) % 16 / 4, _⟩
    ⟨(16 * k.val + 4 * j.val + l.val) % 4, _⟩ = f k j l
  congr 1 <;> first | omega | (apply Fin.ext; simp only; omega)

@[simp] theorem mkC_c (f : Fin 11 → Fin 4 → ℚ) (k : Fin 11) (j : Fin 4) : (mkC f).c k j = f k j := by
  simp only [mkC, AV.c]
  rw [AV.g_ofFn _ (4 * k.val + j.val) (by omega)]
  show f ⟨(4 * k.val + j.val) / 4, _⟩ ⟨(4 * k.val + j.val) % 4, _⟩ = f k j
  congr 1 <;> apply Fin.ext <;> simp only <;> omega

theorem qmax_eq (a b : ℚ) : qmax a b = max a b := by unfold qmax; rw [max_def]
theorem qmin_eq (a b : ℚ) : qmin a b = min a b := by unfold qmin; rw [min_def]
theorem qabs_eq (a : ℚ) : qabs a = |a| := by
  unfold qabs
  split_ifs with h
  · rw [abs_of_neg h]
  · rw [abs_of_nonneg (not_lt.mp h)]

theorem sum11_eq (f : Fin 11 → ℚ) : sum11 f = ∑ k, f k := (Fin.sum_univ_def f).symm

/-! ## 2. Real objects: the configuration vector y, Gram matrix and offsets of a cell -/

/-- s = (y_0, …, y_9). -/
def sOf (y : Fin 11 → ℝ) : Fin 10 → ℝ := fun k => y k.castSucc

/-- The rule of a slice at y: W_a(y) = W0 a + Σ_k Wm a k y_k. -/
noncomputable def WR (rule : Fin 5 → ℚ) (y : Fin 11 → ℝ) (a : Fin 5) : ℝ :=
  (W0 rule a : ℝ) + ∑ k, (Wm rule a k : ℝ) * y k

noncomputable def uR (m k : Fin 10) : ℝ := if m = k then 1 else 0

theorem sum_uR (s : Fin 10 → ℝ) (m : Fin 10) : ∑ k, s k * uR m k = s m := by
  simp [uR]

theorem aff1 (s : Fin 10 → ℝ) (a : Fin 10) :
    1 - s a = (1 - 0) + ∑ k, s k * ((1 - uR a k) - (1 - 0)) := by
  have h : ∀ k, s k * ((1 - uR a k) - (1 - 0)) = -(s k * uR a k) := fun k => by ring
  simp only [h, Finset.sum_neg_distrib, sum_uR]
  ring

theorem aff3 (s : Fin 10 → ℝ) (a b c : Fin 10) :
    ((1 - s a) + (1 - s b) - (1 - s c)) / 2 = ((1 - 0) + (1 - 0) - (1 - 0)) / 2
      + ∑ k, s k * (((1 - uR a k) + (1 - uR b k) - (1 - uR c k)) / 2 - ((1 - 0) + (1 - 0) - (1 - 0)) / 2) := by
  have h : ∀ k, s k * (((1 - uR a k) + (1 - uR b k) - (1 - uR c k)) / 2 - ((1 - 0) + (1 - 0) - (1 - 0)) / 2)
      = (s k * uR c k - s k * uR a k - s k * uR b k) / 2 := fun k => by ring
  simp only [h, ← Finset.sum_div, Finset.sum_sub_distrib, sum_uR]
  ring

theorem Egram_aff (i : Fin 5) (s : Fin 10 → ℝ) (j l : Fin 4) :
    Egram i s j l = Egram i (fun _ => (0:ℝ)) j l
      + ∑ k, s k * (Egram i (fun k' => uR k' k) j l - Egram i (fun _ => (0:ℝ)) j l) := by
  unfold Egram
  split_ifs
  · exact aff1 s _
  · exact aff3 s _ _ _

theorem Egram_cast (i : Fin 5) (s : Fin 10 → ℚ) (j l : Fin 4) :
    ((Egram i s j l : ℚ) : ℝ) = Egram i (fun k => (s k : ℝ)) j l := by
  unfold Egram
  split_ifs <;> push_cast <;> rfl

theorem pIdx_symm (a b : Fin 5) : pIdx a b = pIdx b a := by
  fin_cases a <;> fin_cases b <;> rfl

theorem Egram_symm {α : Type} [Field α] (i : Fin 5) (s : Fin 10 → α) (j l : Fin 4) : Egram i s j l = Egram i s l j := by
  unfold Egram
  by_cases h : j = l
  · subst h; rfl
  · rw [if_neg h, if_neg (Ne.symm h), pIdx_symm (cellPerm i j.succ)]
    ring

/-- E(y) = Ez + Σ_k y_k Ey_k (cell frame). -/
theorem ER_aff (i : Fin 5) (y : Fin 11 → ℝ) (j l : Fin 4) :
    Egram i (sOf y) j l = ((Ez i j l : ℚ) : ℝ) + ∑ k : Fin 11, y k * ((Ey i k j l : ℚ) : ℝ) := by
  rw [Fin.sum_univ_castSucc]
  have hu : ∀ k₀ : Fin 10, (fun k' : Fin 10 => ((unitS k₀.castSucc k' : ℚ) : ℝ)) = fun k' => uR k' k₀ := by
    intro k₀
    funext k'
    simp only [unitS, uR, Fin.val_castSucc, Fin.ext_iff]
    split_ifs <;> simp
  have hl : (fun k' : Fin 10 => ((unitS (Fin.last 10) k' : ℚ) : ℝ)) = fun _ => 0 := by
    funext k'
    simp only [unitS, Fin.val_last]
    rw [if_neg (by omega)]
    simp
  have h0 : (fun _ : Fin 10 => ((0 : ℚ) : ℝ)) = fun _ => 0 := by funext; simp
  simp only [Ez, Ey, Rat.cast_sub, Egram_cast, hu, hl, h0, sub_self, mul_zero, add_zero]
  exact Egram_aff i (sOf y) j l

/-- c(y) = c0 + Σ_k y_k cy_k (cell frame). -/
theorem cW_aff (rule : Fin 5 → ℚ) (i : Fin 5) (y : Fin 11 → ℝ) (j : Fin 4) :
    cW (fun a => WR rule y (cellPerm i a)) j = ((c0v rule i j : ℚ) : ℝ) + ∑ k, y k * ((cyv rule i k j : ℚ) : ℝ) := by
  simp only [cW, WR, c0v, cyv]
  push_cast
  have e : ∑ k, y k * (((Wm rule (cellPerm i j.succ) k : ℝ) - (Wm rule (cellPerm i 0) k : ℝ)) / 2)
      = ((∑ k, (Wm rule (cellPerm i j.succ) k : ℝ) * y k) - ∑ k, (Wm rule (cellPerm i 0) k : ℝ) * y k) / 2 := by
    rw [← Finset.sum_sub_distrib, Finset.sum_div]
    exact Finset.sum_congr rfl fun k _ => by ring
  rw [e]
  ring

/-! ## 3. Bilinear forms: casts and affine decompositions -/

theorem qf4_cast (M x z : AV) :
    ((qf4 M x z : ℚ) : ℝ) = qf (fun j l => (M.m44 j l : ℝ)) (fun j => (x.v4 j : ℝ)) (fun j => (z.v4 j : ℝ)) := by
  simp only [qf4, qf, Fin.sum_univ_four]
  push_cast
  ring

theorem qfE_cast (M : AV) (k : Fin 11) (x z : AV) :
    ((qfE M k x z : ℚ) : ℝ) = qf (fun j l => (M.e k j l : ℝ)) (fun j => (x.v4 j : ℝ)) (fun j => (z.v4 j : ℝ)) := by
  simp only [qfE, qf, Fin.sum_univ_four]
  push_cast
  ring

theorem qf_add_M (A B : Fin 4 → Fin 4 → ℝ) (x z : Fin 4 → ℝ) :
    qf (fun j l => A j l + B j l) x z = qf A x z + qf B x z := by
  simp only [qf, Fin.sum_univ_four]
  ring

theorem qf_affM (A : Fin 4 → Fin 4 → ℝ) (B : Fin 11 → Fin 4 → Fin 4 → ℝ) (y : Fin 11 → ℝ) (x z : Fin 4 → ℝ) :
    qf (fun j l => A j l + ∑ k, y k * B k j l) x z = qf A x z + ∑ k, y k * qf (B k) x z := by
  have h1 := qf_add_M A (fun j l => ∑ k, y k * B k j l) x z
  rw [L5.qf_sum] at h1
  exact h1

theorem qf_add_right (M : Fin 4 → Fin 4 → ℝ) (x z w : Fin 4 → ℝ) :
    qf M x (fun j => z j + w j) = qf M x z + qf M x w := by
  simp only [qf, Fin.sum_univ_four]
  ring

theorem qf_div_left (M : Fin 4 → Fin 4 → ℝ) (x z : Fin 4 → ℝ) (t : ℝ) :
    qf M (fun j => x j / t) z = qf M x z / t := by
  simp only [qf, Fin.sum_univ_four]
  ring

theorem qf_neg_right (M : Fin 4 → Fin 4 → ℝ) (x z : Fin 4 → ℝ) :
    qf M x (fun j => -z j) = -qf M x z := by
  simp only [qf, Fin.sum_univ_four]
  ring

theorem qf_lin_right {ι : Type*} [Fintype ι] (M : Fin 4 → Fin 4 → ℝ) (x : Fin 4 → ℝ) (lam : ι → ℝ)
    (w : ι → Fin 4 → ℝ) : qf M x (fun j => ∑ i, lam i * w i j) = ∑ i, lam i * qf M x (w i) := by
  simp only [qf, Fin.sum_univ_four, Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

theorem sum_lin3 (y a b c : Fin 11 → ℝ) (p : ℝ) :
    ∑ k, y k * (a k / p + b k / 2 - c k) = (∑ k, y k * a k) / p + (∑ k, y k * b k) / 2 - ∑ k, y k * c k := by
  rw [Finset.sum_div, Finset.sum_div, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun k _ => by ring

theorem sum_lin4 (y : Fin 11 → ℝ) (w : Fin 4 → ℝ) (B : Fin 11 → Fin 4 → ℝ) :
    ∑ k, y k * (w 0 * B k 0 + w 1 * B k 1 + w 2 * B k 2 + w 3 * B k 3)
      = w 0 * ∑ k, y k * B k 0 + w 1 * ∑ k, y k * B k 1 + w 2 * ∑ k, y k * B k 2 + w 3 * ∑ k, y k * B k 3 := by
  simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun k _ => by ring

/-- GbP with E(y), c(y) affine in y is affine in y. -/
theorem GbP_aff (E0 : Fin 4 → Fin 4 → ℝ) (EY : Fin 11 → Fin 4 → Fin 4 → ℝ) (c0 : Fin 4 → ℝ)
    (cy : Fin 11 → Fin 4 → ℝ) (y : Fin 11 → ℝ) (d ν θ : Fin 4 → ℝ) (t : ℝ) :
    GbP (fun j l => E0 j l + ∑ k, y k * EY k j l) (fun j => c0 j + ∑ k, y k * cy k j) d ν θ t
      = GbP E0 c0 d ν θ t + ∑ k, y k *
          (qf (EY k) (fun j => d j + ν j - 2 * θ j) (fun j => d j + ν j - 2 * θ j) / (4 * ((∑ j, θ j) + t))
          + ((d 0 + ν 0 - 2 * θ 0) * EY k 0 0 + (d 1 + ν 1 - 2 * θ 1) * EY k 1 1
            + (d 2 + ν 2 - 2 * θ 2) * EY k 2 2 + (d 3 + ν 3 - 2 * θ 3) * EY k 3 3) / 2
          - (ν 0 * cy k 0 + ν 1 * cy k 1 + ν 2 * cy k 2 + ν 3 * cy k 3)) := by
  unfold GbP
  rw [qf_affM, sum_lin3]
  have e1 := sum_lin4 y (fun j => d j + ν j - 2 * θ j) (fun k j => EY k j j)
  have e2 := sum_lin4 y ν cy
  rw [e1, e2]
  simp only [Fin.sum_univ_four]
  ring

/-! ## 4. Bound certificates -/

/-- R·y for a row. -/
noncomputable def rowDot (r : Row) (y : Fin 11 → ℝ) : ℝ := ∑ k, (r.R.v11 k : ℝ) * y k

theorem rows_comb (rowAt : ℕ → Row) (ent : List (ℕ × ℚ)) (y : Fin 11 → ℝ) (hpos : ∀ p ∈ ent, 0 < p.2)
    (hrows : ∀ p ∈ ent, rowDot (rowAt p.1) y ≤ (rowAt p.1).H) :
    ∑ k, (((ent.map fun p => p.2 * (rowAt p.1).R.v11 k).sum : ℚ) : ℝ) * y k
      ≤ (((ent.map fun p => p.2 * (rowAt p.1).H).sum : ℚ) : ℝ) := by
  induction ent with
  | nil => simp
  | cons a l ih =>
    simp only [List.map_cons, List.sum_cons, Rat.cast_add, Rat.cast_mul, add_mul, Finset.sum_add_distrib]
    have h1 : ∑ k, (a.2 : ℝ) * ((rowAt a.1).R.v11 k : ℝ) * y k = (a.2 : ℝ) * rowDot (rowAt a.1) y := by
      rw [rowDot, Finset.mul_sum]
      exact Finset.sum_congr rfl fun k _ => by ring
    have h2 := ih (fun p hp => hpos p (by simp [hp])) (fun p hp => hrows p (by simp [hp]))
    have h3 := hrows a (by simp)
    have h4 : (0 : ℝ) < a.2 := by exact_mod_cast hpos a (by simp)
    rw [h1]
    nlinarith

theorem max_term (e lo hi y : ℝ) (h1 : lo ≤ y) (h2 : y ≤ hi) : e * y ≤ max (e * lo) (e * hi) := by
  rcases le_total 0 e with h | h
  · exact le_max_of_le_right (mul_le_mul_of_nonneg_left h2 h)
  · exact le_max_of_le_left (mul_le_mul_of_nonpos_left h1 h)

theorem min_term (e lo hi y : ℝ) (h1 : lo ≤ y) (h2 : y ≤ hi) : min (e * lo) (e * hi) ≤ e * y := by
  rcases le_total 0 e with h | h
  · exact min_le_of_left_le (mul_le_mul_of_nonneg_left h1 h)
  · exact min_le_of_right_le (mul_le_mul_of_nonpos_left h2 h)

theorem entPos_iff (ent : List (ℕ × ℚ)) : entPos ent = true ↔ ∀ p ∈ ent, 0 < p.2 := by
  simp [entPos]

theorem bound_core (c0 A : ℚ) (c B lo hi : Fin 11 → ℚ) (y : Fin 11 → ℝ) (hlo : ∀ k, (lo k : ℝ) ≤ y k)
    (hhi : ∀ k, y k ≤ hi k) (hB : ∑ k, (B k : ℝ) * y k ≤ A) :
    (c0 : ℝ) + ∑ k, (c k : ℝ) * y k ≤ ((c0 + A + ∑ k, max ((c k - B k) * lo k) ((c k - B k) * hi k) : ℚ) : ℝ) := by
  push_cast
  have h1 : ∀ k, ((c k : ℝ) - B k) * y k ≤ max (((c k : ℝ) - B k) * lo k) (((c k : ℝ) - B k) * hi k) :=
    fun k => max_term _ _ _ _ (hlo k) (hhi k)
  have h2 := Finset.sum_le_sum fun k (_ : k ∈ Finset.univ) => h1 k
  have h3 : ∑ k, (c k : ℝ) * y k = ∑ k, ((c k : ℝ) - B k) * y k + ∑ k, (B k : ℝ) * y k := by
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by ring
  linarith

/-- **Bound certificate**: on the box and the rows used, c0 + c·y ≤ certVal. -/
theorem certVal_sound (rowAt : ℕ → Row) (c0 : ℚ) (c : AV) (ent : List (ℕ × ℚ)) (lo hi : AV)
    (hpos : entPos ent = true) (y : Fin 11 → ℝ) (hlo : ∀ k, (lo.v11 k : ℝ) ≤ y k) (hhi : ∀ k, y k ≤ hi.v11 k)
    (hrows : ∀ p ∈ ent, rowDot (rowAt p.1) y ≤ (rowAt p.1).H) :
    (c0 : ℝ) + ∑ k, (c.v11 k : ℝ) * y k ≤ certVal rowAt c0 c ent lo hi := by
  rw [entPos_iff] at hpos
  have hc := rows_comb rowAt ent y hpos hrows
  have h := bound_core c0 ((ent.map fun p => p.2 * (rowAt p.1).H).sum) (fun k => c.v11 k)
    (fun k => (ent.map fun p => p.2 * (rowAt p.1).R.v11 k).sum) (fun k => lo.v11 k) (fun k => hi.v11 k) y hlo hhi hc
  simp only [certVal, eVec, mk11_v11, sum11_eq, qmax_eq]
  exact h

/-! ## 5. Lemma L, ranges, pieces -/

theorem lemmaL (n δ ra rb dmax : ℝ) (hra : 0 < ra) (hab : ra ≤ rb) (hn1 : ra ^ 2 ≤ n) (hn2 : n ≤ rb ^ 2)
    (hδ : |δ| ≤ dmax) :
    ra + (n - ra ^ 2) / (ra + rb) + δ * (2 / (ra + rb))
      - dmax * max |1 / ra - 2 / (ra + rb)| |1 / rb - 2 / (ra + rb)| ≤ (n + δ) / Real.sqrt n := by
  have hn0 : 0 ≤ n := le_trans (sq_nonneg ra) hn1
  have hrb : 0 < rb := lt_of_lt_of_le hra hab
  set t := Real.sqrt n with ht
  have htt : t ^ 2 = n := Real.sq_sqrt hn0
  have ht1 : ra ≤ t := by
    calc ra = Real.sqrt (ra ^ 2) := (Real.sqrt_sq hra.le).symm
      _ ≤ t := Real.sqrt_le_sqrt hn1
  have ht2 : t ≤ rb := by
    calc t ≤ Real.sqrt (rb ^ 2) := Real.sqrt_le_sqrt hn2
      _ = rb := Real.sqrt_sq hrb.le
  have htpos : 0 < t := lt_of_lt_of_le hra ht1
  have hsum : 0 < ra + rb := by linarith
  have hne : ra + rb ≠ 0 := hsum.ne'
  have hsec : ra + (n - ra ^ 2) / (ra + rb) ≤ t := by
    have e : t - (ra + (n - ra ^ 2) / (ra + rb)) = (t - ra) * (rb - t) / (ra + rb) := by
      rw [← htt]
      field_simp
      ring
    have h2 : 0 ≤ (t - ra) * (rb - t) / (ra + rb) :=
      div_nonneg (mul_nonneg (by linarith) (by linarith)) hsum.le
    linarith
  set ι := 2 / (ra + rb) with hι
  have hi1 : 1 / t ≤ 1 / ra := one_div_le_one_div_of_le hra ht1
  have hi2 : 1 / rb ≤ 1 / t := one_div_le_one_div_of_le htpos ht2
  have hM : |1 / t - ι| ≤ max |1 / ra - ι| |1 / rb - ι| := by
    rcases le_total ι (1 / t) with h | h
    · rw [abs_of_nonneg (by linarith)]
      exact le_trans (by linarith) (le_trans (le_abs_self (1 / ra - ι)) (le_max_left _ _))
    · rw [abs_of_nonpos (by linarith)]
      exact le_trans (by linarith) (le_trans (neg_le_abs (1 / rb - ι)) (le_max_right _ _))
  have hdev : -(dmax * max |1 / ra - ι| |1 / rb - ι|) ≤ δ * (1 / t - ι) := by
    have h1 : |δ * (1 / t - ι)| ≤ dmax * max |1 / ra - ι| |1 / rb - ι| := by
      rw [abs_mul]
      exact mul_le_mul hδ hM (abs_nonneg _) (le_trans (abs_nonneg _) hδ)
    exact neg_le_of_abs_le h1
  have hfin : (n + δ) / t = t + δ * (1 / t) := by
    rw [← htt]
    field_simp
    try ring
  rw [hfin]
  nlinarith

theorem rng_sound (C : Ctx) (c0 : ℚ) (c : AV) (y : Fin 11 → ℝ) (hlo : ∀ k, (C.ylo.v11 k : ℝ) ≤ y k)
    (hhi : ∀ k, y k ≤ C.yhi.v11 k) :
    ((rngLo C c0 c : ℚ) : ℝ) ≤ c0 + ∑ k, (c.v11 k : ℝ) * y k ∧
      (c0 : ℝ) + ∑ k, (c.v11 k : ℝ) * y k ≤ ((rngHi C c0 c : ℚ) : ℝ) := by
  simp only [rngLo, rngHi, sum11_eq, qmin_eq, qmax_eq]
  push_cast
  constructor
  · have := Finset.sum_le_sum fun k (_ : k ∈ Finset.univ) => min_term (c.v11 k : ℝ) _ _ _ (hlo k) (hhi k)
    linarith
  · have := Finset.sum_le_sum fun k (_ : k ∈ Finset.univ) => max_term (c.v11 k : ℝ) _ _ _ (hlo k) (hhi k)
    linarith

theorem piece_exists (r0 r1 t : ℝ) (K : ℕ) (hK : 1 ≤ K) (h0 : r0 ≤ t) (h1 : t ≤ r1) :
    ∃ p, p < K ∧ r0 + (r1 - r0) * p / K ≤ t ∧ t ≤ r0 + (r1 - r0) * ((p : ℝ) + 1) / K := by
  classical
  have hK' : (0 : ℝ) < K := by exact_mod_cast hK
  have hP0 : r0 + (r1 - r0) * ((0 : ℕ) : ℝ) / K ≤ t := by simp; exact h0
  set p := Nat.findGreatest (fun p : ℕ => r0 + (r1 - r0) * (p : ℝ) / K ≤ t) (K - 1) with hp
  have hpP : r0 + (r1 - r0) * (p : ℝ) / K ≤ t := Nat.findGreatest_spec (P := fun p : ℕ => r0 + (r1 - r0) * (p : ℝ) / K ≤ t) (Nat.zero_le _) hP0
  have hpK : p ≤ K - 1 := Nat.findGreatest_le (K - 1)
  refine ⟨p, by omega, hpP, ?_⟩
  by_cases hq : p + 1 ≤ K - 1
  · have hn := Nat.findGreatest_is_greatest (P := fun p : ℕ => r0 + (r1 - r0) * (p : ℝ) / K ≤ t)
      (Nat.lt_succ_self p) hq
    simp only [not_le] at hn
    push_cast at hn
    linarith
  · have e : (p : ℝ) + 1 = K := by
      have : p + 1 = K := by omega
      exact_mod_cast this
    rw [e, mul_div_assoc, div_self hK'.ne', mul_one]
    linarith

/-! ## 6. Corners -/

/-- Real data of a context at y: E(y), c(y). -/
noncomputable def EyR (C : Ctx) (y : Fin 11 → ℝ) : Fin 4 → Fin 4 → ℝ :=
  fun j l => (C.E0.m44 j l : ℝ) + ∑ k, y k * (C.EY.e k j l : ℝ)
noncomputable def cyR (C : Ctx) (y : Fin 11 → ℝ) : Fin 4 → ℝ :=
  fun j => (C.c0.v4 j : ℝ) + ∑ k, y k * (C.cy.c k j : ℝ)

noncomputable def AV.r4 (v : AV) : Fin 4 → ℝ := fun j => (v.v4 j : ℝ)
noncomputable def Mlt.nuR (m : Mlt) : Fin 4 → ℝ := ![(m.n0 : ℝ), m.n1, m.n2, m.n3]
noncomputable def Mlt.thR (m : Mlt) : Fin 4 → ℝ := ![(m.h0 : ℝ), m.h1, m.h2, m.h3]

theorem Mlt.thR_sum (m : Mlt) : ∑ j, m.thR j = (m.h0 : ℝ) + m.h1 + m.h2 + m.h3 := by
  simp [Mlt.thR, Fin.sum_univ_four]

theorem Mlt.T_cast (m : Mlt) : ((m.T : ℚ) : ℝ) = (∑ j, m.thR j) + m.t := by
  rw [Mlt.thR_sum]
  simp only [Mlt.T]
  push_cast
  ring

theorem Mlt.valid (m : Mlt) (h : m.ok = true) : ValidP m.nuR m.thR (m.t : ℝ) := by
  simp only [Mlt.ok, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩, h7⟩, h8⟩, h9⟩ := h
  refine ⟨fun j => ?_, fun j => ?_, by exact_mod_cast h8, ?_⟩
  · fin_cases j <;> simp [Mlt.nuR, h0, h1, h2, h3]
  · fin_cases j <;> simp [Mlt.thR, h4, h5, h6, h7]
  · have : (0:ℝ) < (m.T : ℝ) := by exact_mod_cast h9
    rw [Mlt.T_cast] at this
    exact this

theorem w_cast (x : AV) (m : Mlt) (j : Fin 4) :
    (((mk4 fun a => x.v4 a + ![m.n0, m.n1, m.n2, m.n3] a - 2 * ![m.h0, m.h1, m.h2, m.h3] a).v4 j : ℚ) : ℝ)
      = x.r4 j + m.nuR j - 2 * m.thR j := by
  rw [mk4_v4]
  fin_cases j <;> simp [AV.r4, Mlt.nuR, Mlt.thR]

theorem nuR_vals (m : Mlt) : m.nuR 0 = m.n0 ∧ m.nuR 1 = m.n1 ∧ m.nuR 2 = m.n2 ∧ m.nuR 3 = m.n3 := by
  simp [Mlt.nuR]

theorem gAff_fst (C : Ctx) (x : AV) (m : Mlt) :
    (((gAff C x m).1 : ℚ) : ℝ) = GbP (fun j l => (C.E0.m44 j l : ℝ)) (fun j => (C.c0.v4 j : ℝ)) x.r4 m.nuR m.thR m.t := by
  have hw := w_cast x m
  obtain ⟨n0, n1, n2, n3⟩ := nuR_vals m
  simp only [gAff]
  push_cast
  rw [qf4_cast, Mlt.T_cast]
  simp only [hw]
  unfold GbP
  simp only [Fin.sum_univ_four, n0, n1, n2, n3]
  try ring

theorem gAff_snd (C : Ctx) (x : AV) (m : Mlt) (k : Fin 11) :
    (((gAff C x m).2.v11 k : ℚ) : ℝ) =
      qf (fun j l => (C.EY.e k j l : ℝ)) (fun j => x.r4 j + m.nuR j - 2 * m.thR j)
          (fun j => x.r4 j + m.nuR j - 2 * m.thR j) / (4 * ((∑ j, m.thR j) + m.t))
        + ((x.r4 0 + m.nuR 0 - 2 * m.thR 0) * (C.EY.e k 0 0 : ℝ) + (x.r4 1 + m.nuR 1 - 2 * m.thR 1) * (C.EY.e k 1 1 : ℝ)
          + (x.r4 2 + m.nuR 2 - 2 * m.thR 2) * (C.EY.e k 2 2 : ℝ)
          + (x.r4 3 + m.nuR 3 - 2 * m.thR 3) * (C.EY.e k 3 3 : ℝ)) / 2
        - (m.nuR 0 * (C.cy.c k 0 : ℝ) + m.nuR 1 * (C.cy.c k 1 : ℝ) + m.nuR 2 * (C.cy.c k 2 : ℝ)
          + m.nuR 3 * (C.cy.c k 3 : ℝ)) := by
  have hw := w_cast x m
  obtain ⟨n0, n1, n2, n3⟩ := nuR_vals m
  simp only [gAff, mk11_v11]
  push_cast
  rw [qfE_cast, Mlt.T_cast]
  simp only [hw, n0, n1, n2, n3]
  try ring

/-- G(x; m)(y) of the checker is GbP at E(y), c(y). -/
theorem gAff_eq (C : Ctx) (x : AV) (m : Mlt) (y : Fin 11 → ℝ) :
    GbP (EyR C y) (cyR C y) x.r4 m.nuR m.thR m.t = ((gAff C x m).1 : ℝ) + ∑ k, y k * ((gAff C x m).2.v11 k : ℝ) := by
  unfold EyR cyR
  rw [GbP_aff, gAff_fst]
  congr 1
  exact Finset.sum_congr rfl fun k _ => by rw [gAff_snd]

theorem rowDot_row0 (y : Fin 11 → ℝ) : rowDot row0 y = 0 := by
  simp [rowDot, row0, AV.v11, AV.g]

theorem qf_EyR (C : Ctx) (y : Fin 11 → ℝ) (x z : AV) :
    qf (EyR C y) x.r4 z.r4 = ((qf4 C.E0 x z : ℚ) : ℝ) + ∑ k, y k * ((qfE C.EY k x z : ℚ) : ℝ) := by
  unfold EyR
  rw [qf_affM, qf4_cast]
  simp only [qfE_cast]
  rfl

theorem piece_alg (g0 G n0 N dl0 Dl ra rb dmax M : ℝ)
    (h : g0 - (ra + (n0 - ra ^ 2) / (ra + rb) + dl0 * (2 / (ra + rb)) - dmax * M)
      + (G - N / (ra + rb) - Dl * (2 / (ra + rb))) < 0) :
    g0 + G < ra + ((n0 + N) - ra ^ 2) / (ra + rb) + (dl0 + Dl) * (2 / (ra + rb)) - dmax * M := by
  have e1 : ((n0 + N) - ra ^ 2) / (ra + rb) = (n0 - ra ^ 2) / (ra + rb) + N / (ra + rb) := by ring
  have e2 : (dl0 + Dl) * (2 / (ra + rb)) = dl0 * (2 / (ra + rb)) + Dl * (2 / (ra + rb)) := by ring
  rw [e1, e2]
  linarith

/-- **Corner soundness.** -/
theorem cornerOK_sound (C : Ctx) (x d0 : AV) (cn : Cnr) (h : cornerOK C x d0 cn = true)
    (y : Fin 11 → ℝ) (hrows : ∀ i, rowDot (C.rowAt i) y ≤ (C.rowAt i).H)
    (hlo : ∀ k, (C.ylo.v11 k : ℝ) ≤ y k) (hhi : ∀ k, y k ≤ C.yhi.v11 k) :
    ValidP cn.mp.nuR cn.mp.thR cn.mp.t ∧ ValidP cn.mm.nuR cn.mm.thR cn.mm.t ∧
    0 < qf (EyR C y) d0.r4 d0.r4 ∧
    GbP (EyR C y) (cyR C y) x.r4 cn.mp.nuR cn.mp.thR cn.mp.t
      + GbP (EyR C y) (cyR C y) (fun j => -x.r4 j) cn.mm.nuR cn.mm.thR cn.mm.t
      < qf (EyR C y) d0.r4 x.r4 / Real.sqrt (qf (EyR C y) d0.r4 d0.r4) := by
  simp only [cornerOK, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true, List.mem_range] at h
  obtain ⟨⟨hmp, hmm⟩, ⟨⟨⟨⟨⟨⟨hnlo, hr0⟩, hr01⟩, hr0n⟩, hr1n⟩, hK⟩, hpc⟩⟩ := h
  -- n(y), δ(y)
  set n := qf (EyR C y) d0.r4 d0.r4 with hn_def
  set dl : AV := mk4 fun a => x.v4 a - d0.v4 a with hdl
  have hdlr : dl.r4 = fun j => x.r4 j - d0.r4 j := by
    funext j; simp [hdl, AV.r4]
  set δ := qf (EyR C y) d0.r4 dl.r4 with hδ_def
  have hnE : n = ((qf4 C.E0 d0 d0 : ℚ) : ℝ) + ∑ k, ((qfE C.EY k d0 d0 : ℚ) : ℝ) * y k := by
    rw [hn_def, qf_EyR]
    congr 1
    exact Finset.sum_congr rfl fun k _ => by ring
  have hδE : δ = ((qf4 C.E0 d0 dl : ℚ) : ℝ) + ∑ k, ((qfE C.EY k d0 dl : ℚ) : ℝ) * y k := by
    rw [hδ_def, qf_EyR]
    congr 1
    exact Finset.sum_congr rfl fun k _ => by ring
  obtain ⟨hn1, hn2⟩ := rng_sound C (qf4 C.E0 d0 d0) (mk11 fun k => qfE C.EY k d0 d0) y hlo hhi
  obtain ⟨hd1, hd2⟩ := rng_sound C (qf4 C.E0 d0 dl) (mk11 fun k => qfE C.EY k d0 dl) y hlo hhi
  simp only [mk11_v11] at hn1 hn2 hd1 hd2
  rw [← hnE] at hn1 hn2
  rw [← hδE] at hd1 hd2
  have hnlo' : (0 : ℝ) < (rngLo C (qf4 C.E0 d0 d0) (mk11 fun k => qfE C.EY k d0 d0) : ℚ) := by exact_mod_cast hnlo
  have hnpos : 0 < n := lt_of_lt_of_le hnlo' hn1
  set dmax : ℚ := qmax (qabs (rngLo C (qf4 C.E0 d0 dl) (mk11 fun k => qfE C.EY k d0 dl)))
    (qabs (rngHi C (qf4 C.E0 d0 dl) (mk11 fun k => qfE C.EY k d0 dl))) with hdmax
  have hδmax : |δ| ≤ (dmax : ℝ) := by
    rw [hdmax, qmax_eq, qabs_eq, qabs_eq]
    push_cast
    exact abs_le_max_abs_abs hd1 hd2
  -- the piece
  have hr0' : (0 : ℝ) < cn.r0 := by exact_mod_cast hr0
  have hr01' : (cn.r0 : ℝ) ≤ cn.r1 := by exact_mod_cast hr01
  have hr0n' : ((cn.r0 : ℚ) : ℝ) ^ 2 ≤ n := le_trans (by exact_mod_cast hr0n) hn1
  have hr1n' : n ≤ ((cn.r1 : ℚ) : ℝ) ^ 2 := le_trans hn2 (by exact_mod_cast hr1n)
  have ht1 : (cn.r0 : ℝ) ≤ Real.sqrt n := by
    calc (cn.r0 : ℝ) = Real.sqrt ((cn.r0 : ℝ) ^ 2) := (Real.sqrt_sq hr0'.le).symm
      _ ≤ Real.sqrt n := Real.sqrt_le_sqrt hr0n'
  have ht2 : Real.sqrt n ≤ cn.r1 := by
    calc Real.sqrt n ≤ Real.sqrt ((cn.r1 : ℝ) ^ 2) := Real.sqrt_le_sqrt hr1n'
      _ = cn.r1 := Real.sqrt_sq (le_trans hr0'.le hr01')
  obtain ⟨p, hpK, hp1, hp2⟩ := piece_exists cn.r0 cn.r1 (Real.sqrt n) cn.K hK ht1 ht2
  have hpk := hpc p hpK
  set ra : ℚ := cn.r0 + (cn.r1 - cn.r0) * p / cn.K with hra
  set rb : ℚ := cn.r0 + (cn.r1 - cn.r0) * (p + 1) / cn.K with hrb
  have hra' : ((ra : ℚ) : ℝ) = cn.r0 + (cn.r1 - cn.r0) * p / cn.K := by rw [hra]; push_cast; ring
  have hrb' : ((rb : ℚ) : ℝ) = cn.r0 + (cn.r1 - cn.r0) * ((p : ℝ) + 1) / cn.K := by rw [hrb]; push_cast; ring
  have hKpos : (0 : ℝ) < cn.K := by exact_mod_cast hK
  have hra0 : (0 : ℝ) < ra := by
    rw [hra']
    have : 0 ≤ ((cn.r1 : ℝ) - cn.r0) * p / cn.K := div_nonneg (mul_nonneg (by linarith) (Nat.cast_nonneg _)) hKpos.le
    linarith
  have hrab : (ra : ℝ) ≤ rb := by
    rw [hra', hrb']
    have : ((cn.r1 : ℝ) - cn.r0) * p / cn.K ≤ ((cn.r1 : ℝ) - cn.r0) * ((p : ℝ) + 1) / cn.K :=
      div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left (by linarith) (by linarith)) hKpos.le
    linarith
  have hsq1 : (ra : ℝ) ^ 2 ≤ n := by
    have h1 : (ra : ℝ) ≤ Real.sqrt n := by rw [hra']; exact hp1
    calc (ra : ℝ) ^ 2 ≤ Real.sqrt n ^ 2 := pow_le_pow_left₀ hra0.le h1 2
      _ = n := Real.sq_sqrt hnpos.le
  have hsq2 : n ≤ (rb : ℝ) ^ 2 := by
    have h1 : Real.sqrt n ≤ rb := by rw [hrb']; exact hp2
    calc n = Real.sqrt n ^ 2 := (Real.sq_sqrt hnpos.le).symm
      _ ≤ (rb : ℝ) ^ 2 := pow_le_pow_left₀ (Real.sqrt_nonneg n) h1 2
  -- rows of the piece hold at y
  set R := pieceRow C (qf4 C.E0 d0 d0) (mk11 fun k => qfE C.EY k d0 d0)
    (mk11 fun k => -(mk11 fun k => qfE C.EY k d0 d0).v11 k) ra rb with hR
  have hprows : ∀ i, rowDot (R i) y ≤ (R i).H := by
    intro i
    rw [hR]
    unfold pieceRow
    split_ifs
    · exact hrows i
    · simp only [rowDot, mk11_v11]
      push_cast
      linarith
    · simp only [rowDot, mk11_v11]
      push_cast
      simp only [neg_mul, Finset.sum_neg_distrib]
      linarith
    · rw [rowDot_row0]; simp [row0]
  -- the multiplier side
  have hGp := gAff_eq C x cn.mp y
  have hGm := gAff_eq C (mk4 fun a => -x.v4 a) cn.mm y
  have hxneg : (mk4 fun a => -x.v4 a).r4 = fun j => -x.r4 j := by funext j; simp [AV.r4]
  rw [hxneg] at hGm
  refine ⟨Mlt.valid _ hmp, Mlt.valid _ hmm, hnpos, ?_⟩
  -- the certificate of piece p
  simp only [pieceOK, Bool.and_eq_true] at hpk
  obtain ⟨hent, hcert⟩ := hpk
  rw [← hR] at hcert
  set g0 : ℚ := (gAff C x cn.mp).1 + (gAff C (mk4 fun a => -x.v4 a) cn.mm).1 with hg0
  set gk : Fin 11 → ℚ := fun k => (gAff C x cn.mp).2.v11 k + (gAff C (mk4 fun a => -x.v4 a) cn.mm).2.v11 k with hgk
  have hval : (g0 : ℝ) + ∑ k, (gk k : ℝ) * y k
      < ra + (n - ra ^ 2) / (ra + rb) + δ * (2 / (ra + rb))
        - dmax * max |1 / (ra : ℝ) - 2 / (ra + rb)| |1 / (rb : ℝ) - 2 / (ra + rb)| := by
    split_ifs at hcert with hz
    · -- emptiness certificate: impossible
      exfalso
      have hc1 : certVal1 R (cn.pcs.getD p pc0).ent C.ylo C.yhi < 0 := by simpa using hcert
      unfold certVal1 at hc1
      rw [qmax_eq] at hc1
      have h1 := le_max_left (0:ℚ) (-1 + ((cn.pcs.getD p pc0).ent.map Prod.snd).sum)
      have h2 : certVal R 0 (mk11 fun _ => 0) (cn.pcs.getD p pc0).ent C.ylo C.yhi < 0 := by linarith
      have h0 := certVal_sound R 0 (mk11 fun _ => 0) _ C.ylo C.yhi hent y hlo hhi (fun q _ => hprows q.1)
      simp only [mk11_v11, Rat.cast_zero, zero_mul, Finset.sum_const_zero, add_zero] at h0
      have h3 : ((certVal R 0 (mk11 fun _ => 0) (cn.pcs.getD p pc0).ent C.ylo C.yhi : ℚ) : ℝ) < 0 := by
        exact_mod_cast h2
      linarith
    · set l0 : ℚ := ra + (qf4 C.E0 d0 d0 - ra ^ 2) / (ra + rb) + qf4 C.E0 d0 dl * (2 / (ra + rb))
          - dmax * qmax (qabs (1 / ra - 2 / (ra + rb))) (qabs (1 / rb - 2 / (ra + rb))) with hl0
      set cv : AV := mk11 fun k => gk k - (qfE C.EY k d0 d0 / (ra + rb) + qfE C.EY k d0 dl * (2 / (ra + rb)))
        with hcv
      have hc1 : certVal R (g0 - l0) cv (cn.pcs.getD p pc0).ent C.ylo C.yhi < 0 := by
        simpa [hl0, hcv, hgk] using hcert
      have h0 := certVal_sound R (g0 - l0) cv _ C.ylo C.yhi hent y hlo hhi (fun q _ => hprows q.1)
      have h1 : ((g0 - l0 : ℚ) : ℝ) + ∑ k, ((cv.v11 k : ℚ) : ℝ) * y k < 0 :=
        lt_of_le_of_lt h0 (by exact_mod_cast hc1)
      have hcvk : ∀ k, ((cv.v11 k : ℚ) : ℝ) = (gk k : ℝ) - ((qfE C.EY k d0 d0 : ℝ) / ((ra : ℝ) + rb)
          + (qfE C.EY k d0 dl : ℝ) * (2 / ((ra : ℝ) + rb))) := by
        intro k; rw [hcv, mk11_v11]; push_cast; ring
      simp only [hcvk] at h1
      have hl0' : ((l0 : ℚ) : ℝ) = ra + ((qf4 C.E0 d0 d0 : ℝ) - ra ^ 2) / (ra + rb) + (qf4 C.E0 d0 dl : ℝ) * (2 / (ra + rb))
          - dmax * max |1 / (ra : ℝ) - 2 / (ra + rb)| |1 / (rb : ℝ) - 2 / (ra + rb)| := by
        rw [hl0, qmax_eq, qabs_eq, qabs_eq]; push_cast; ring
      have e1 : ∑ k, ((gk k : ℝ) - ((qfE C.EY k d0 d0 : ℝ) / ((ra : ℝ) + rb)
          + (qfE C.EY k d0 dl : ℝ) * (2 / ((ra : ℝ) + rb)))) * y k
          = ∑ k, (gk k : ℝ) * y k - (∑ k, (qfE C.EY k d0 d0 : ℝ) * y k) / ((ra : ℝ) + rb)
            - (∑ k, (qfE C.EY k d0 dl : ℝ) * y k) * (2 / ((ra : ℝ) + rb)) := by
        rw [Finset.sum_div, Finset.sum_mul, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
        exact Finset.sum_congr rfl fun k _ => by ring
      rw [e1, Rat.cast_sub, hl0'] at h1
      rw [hnE, hδE]
      exact piece_alg _ _ _ _ _ _ _ _ _ _ h1
  have hL := lemmaL n δ ra rb dmax hra0 hrab hsq1 hsq2 hδmax
  have hxd : qf (EyR C y) d0.r4 x.r4 = n + δ := by
    rw [hn_def, hδ_def, hdlr, ← qf_add_right]
    congr 1
    funext j
    ring
  rw [hxd, hGp, hGm]
  have e2 : ((gAff C x cn.mp).1 : ℝ) + ∑ k, y k * (((gAff C x cn.mp).2.v11 k : ℚ) : ℝ)
      + (((gAff C (mk4 fun a => -x.v4 a) cn.mm).1 : ℝ)
        + ∑ k, y k * (((gAff C (mk4 fun a => -x.v4 a) cn.mm).2.v11 k : ℚ) : ℝ))
      = (g0 : ℝ) + ∑ k, (gk k : ℝ) * y k := by
    rw [hg0, hgk]
    push_cast
    rw [show ∑ k, (((gAff C x cn.mp).2.v11 k : ℝ) + ((gAff C (mk4 fun a => -x.v4 a) cn.mm).2.v11 k : ℝ)) * y k
        = ∑ k, y k * (((gAff C x cn.mp).2.v11 k : ℚ) : ℝ)
          + ∑ k, y k * (((gAff C (mk4 fun a => -x.v4 a) cn.mm).2.v11 k : ℚ) : ℝ) by
      rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun k _ => by ring]
    ring
  rw [e2]
  linarith

/-! ## 7. Leaves: joint convexity of GbP, multilinear corner weights -/

theorem GbP_jensen (M : Fin 4 → Fin 4 → ℝ) (hM : ∀ j l, M j l = M l j) (hpsd : ∀ v, 0 ≤ qf M v v)
    (c : Fin 4 → ℝ) (lam : Fin 8 → ℝ) (hl0 : ∀ i, 0 ≤ lam i) (hl1 : ∑ i, lam i = 1)
    (d ν θ : Fin 8 → Fin 4 → ℝ) (t : Fin 8 → ℝ) (hT : ∀ i, 0 < (∑ j, θ i j) + t i) :
    GbP M c (fun j => ∑ i, lam i * d i j) (fun j => ∑ i, lam i * ν i j) (fun j => ∑ i, lam i * θ i j)
        (∑ i, lam i * t i) ≤ ∑ i, lam i * GbP M c (d i) (ν i) (θ i) (t i) := by
  set w : Fin 8 → Fin 4 → ℝ := fun i j => d i j + ν i j - 2 * θ i j with hw
  set T : Fin 8 → ℝ := fun i => (∑ j, θ i j) + t i with hTdef
  set wb : Fin 4 → ℝ := fun j => ∑ i, lam i * w i j with hwb
  set Tb : ℝ := ∑ i, lam i * T i with hTb
  have hwb' : (fun j => (∑ i, lam i * d i j) + (∑ i, lam i * ν i j) - 2 * (∑ i, lam i * θ i j)) = wb := by
    funext j
    simp only [hwb, hw, Fin.sum_univ_eight]
    ring
  have hTb' : (∑ j, ∑ i, lam i * θ i j) + ∑ i, lam i * t i = Tb := by
    simp only [hTb, hTdef, Fin.sum_univ_eight, Fin.sum_univ_four]
    ring
  have hTpos : 0 < Tb := by
    have := wavg_neg lam hl0 hl1 (fun i => -T i) (fun i => by simp only [hTdef]; linarith [hT i])
    simp only [mul_neg, Finset.sum_neg_distrib] at this
    linarith
  -- the linear parts
  have hlin : ∑ i, lam i * GbP M c (d i) (ν i) (θ i) (t i)
      = ∑ i, lam i * (qf M (w i) (w i) / (4 * T i))
        + ((∑ j, wb j * M j j) / 2 - (∑ j, (∑ i, lam i * ν i j) * c j) + Tb) := by
    simp only [GbP, hw, hTdef, hwb, hTb, Fin.sum_univ_eight, Fin.sum_univ_four]
    ring
  have havg : GbP M c (fun j => ∑ i, lam i * d i j) (fun j => ∑ i, lam i * ν i j) (fun j => ∑ i, lam i * θ i j)
      (∑ i, lam i * t i) = qf M wb wb / (4 * Tb)
        + ((∑ j, wb j * M j j) / 2 - (∑ j, (∑ i, lam i * ν i j) * c j) + Tb) := by
    have e : ∀ j, (∑ i, lam i * d i j) + (∑ i, lam i * ν i j) - 2 * (∑ i, lam i * θ i j) = wb j := fun j => by
      rw [← hwb']
    unfold GbP
    rw [hwb', hTb']
    simp only [e]
    ring
  rw [hlin, havg]
  -- the quadratic part
  set v : Fin 4 → ℝ := fun j => wb j / Tb with hv
  have hkey : ∀ i, 2 * qf M v (w i) - T i * qf M v v ≤ qf M (w i) (w i) / T i := by
    intro i
    have hTi : 0 < T i := hT i
    have h := hpsd (fun j => T i * v j - w i j)
    rw [L5.qf_sub_sub, L5.qf_symm M hM (w i) v] at h
    rw [le_div_iff₀ hTi]
    nlinarith
  have hsum := Finset.sum_le_sum fun i (_ : i ∈ Finset.univ) => mul_le_mul_of_nonneg_left (hkey i) (hl0 i)
  have e1 : ∑ i, lam i * (2 * qf M v (w i) - T i * qf M v v) = 2 * qf M v wb - Tb * qf M v v := by
    have h1 : qf M v wb = ∑ i, lam i * qf M v (w i) := qf_lin_right M v lam w
    rw [h1, hTb, Finset.mul_sum, Finset.sum_mul, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  have e2 : 2 * qf M v wb - Tb * qf M v v = qf M wb wb / Tb := by
    have hTne : Tb ≠ 0 := hTpos.ne'
    have h1 : qf M v wb = qf M wb wb / Tb := qf_div_left M wb wb Tb
    have h2 : qf M v v = qf M wb wb / Tb / Tb := by
      have h2a : qf M v v = qf M wb v / Tb := qf_div_left M wb v Tb
      rw [h2a, L5.qf_symm M hM wb v, h1]
    rw [h1, h2]
    have h3 : Tb * (qf M wb wb / Tb / Tb) = qf M wb wb / Tb := by field_simp
    rw [h3]
    ring
  rw [e1, e2] at hsum
  have e3 : ∑ i, lam i * (qf M (w i) (w i) / (4 * T i)) = (∑ i, lam i * (qf M (w i) (w i) / T i)) / 4 := by
    rw [Finset.sum_div]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [e3]
  have e4 : qf M wb wb / (4 * Tb) = qf M wb wb / Tb / 4 := by ring
  rw [e4]
  linarith

theorem validP_avg (lam : Fin 8 → ℝ) (hl0 : ∀ i, 0 ≤ lam i) (hl1 : ∑ i, lam i = 1)
    (ν θ : Fin 8 → Fin 4 → ℝ) (t : Fin 8 → ℝ) (hv : ∀ i, ValidP (ν i) (θ i) (t i)) :
    ValidP (fun j => ∑ i, lam i * ν i j) (fun j => ∑ i, lam i * θ i j) (∑ i, lam i * t i) := by
  refine ⟨fun j => Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) ((hv i).1 j),
    fun j => Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) ((hv i).2.1 j),
    Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) (hv i).2.2.1, ?_⟩
  have e : (∑ j, ∑ i, lam i * θ i j) + ∑ i, lam i * t i = ∑ i, lam i * ((∑ j, θ i j) + t i) := by
    simp only [Fin.sum_univ_eight, Fin.sum_univ_four]
    ring
  rw [e]
  have := wavg_neg lam hl0 hl1 (fun i => -((∑ j, θ i j) + t i)) (fun i => by linarith [(hv i).2.2.2])
  simp only [mul_neg, Finset.sum_neg_distrib] at this
  linarith

theorem TQ4_r4 (T : AV) (u : U4) : (TQ4 T u).r4 = (Matrix.of fun a b => (T.m44 a b : ℝ)).mulVec u.vec := by
  funext a
  simp [AV.r4, TQ4, Matrix.mulVec, dotProduct, Fin.sum_univ_four, U4.vec]

/-- **Leaf soundness.** -/
theorem leafOK_sound (C : Ctx) (k : Fin 4) (c σ : V3) (cs : List Cnr) (h : leafOK C k c σ cs = true)
    (hσ0 : (0:ℝ) < σ.x0) (hσ1 : (0:ℝ) < σ.x1) (hσ2 : (0:ℝ) < σ.x2)
    (y : Fin 11 → ℝ) (hrows : ∀ i, rowDot (C.rowAt i) y ≤ (C.rowAt i).H)
    (hlo : ∀ k, (C.ylo.v11 k : ℝ) ≤ y k) (hhi : ∀ k, y k ≤ C.yhi.v11 k)
    (hsym : ∀ j l, EyR C y j l = EyR C y l j) (hpsd : ∀ v, 0 ≤ qf (EyR C y) v v)
    (xf : Fin 3 → ℝ) (hx0 : |xf 0 - c.x0| ≤ σ.x0) (hx1 : |xf 1 - c.x1| ≤ σ.x1) (hx2 : |xf 2 - c.x2| ≤ σ.x2) :
    DirGoodE (EyR C y) (cyR C y) ((Matrix.of fun a b => (C.T.m44 a b : ℝ)).mulVec (insR k (-1) xf)) := by
  simp only [leafOK, List.all_eq_true, List.mem_finRange, true_implies] at h
  obtain ⟨lam, hl0, hl1, hlx⟩ := box_weights c σ xf hσ0 hσ1 hσ2 hx0 hx1 hx2
  set Tm := Matrix.of fun a b => (C.T.m44 a b : ℝ) with hTm
  set xs : Fin 8 → AV := fun i => TQ4 C.T (insQ k (-1) (corner c σ i)) with hxs
  set d0 := TQ4 C.T (insQ k (-1) c) with hd0
  have hcor : ∀ i, _ := fun i => cornerOK_sound C (xs i) d0 (cs.getD i cnr0) (h i) y hrows hlo hhi
  have hd : Tm.mulVec (insR k (-1) xf) = fun m => ∑ i, lam i * (xs i).r4 m := by
    rw [insR_avg k (-1) lam hl1 (fun i => (corner c σ i).vec) xf hlx, mulVec_avg]
    funext m
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [hxs]
    simp only
    rw [TQ4_r4, insQ_vec]
    push_cast
    rfl
  rw [hd]
  set M := EyR C y with hM
  set cvv := cyR C y with hcvv
  set n := qf M d0.r4 d0.r4 with hn
  have hn0 : 0 < n := (hcor 0).2.2.1
  have hsq : 0 < Real.sqrt n := Real.sqrt_pos.mpr hn0
  set mp : Fin 8 → Mlt := fun i => (cs.getD i cnr0).mp with hmp
  set mm : Fin 8 → Mlt := fun i => (cs.getD i cnr0).mm with hmm
  refine ⟨fun j => ∑ i, lam i * (mp i).nuR j, fun j => ∑ i, lam i * (mp i).thR j,
    fun j => ∑ i, lam i * (mm i).nuR j, fun j => ∑ i, lam i * (mm i).thR j,
    ∑ i, lam i * ((mp i).t : ℝ), ∑ i, lam i * ((mm i).t : ℝ),
    validP_avg lam hl0 hl1 _ _ _ fun i => (hcor i).1, validP_avg lam hl0 hl1 _ _ _ fun i => (hcor i).2.1,
    fun j => d0.r4 j / Real.sqrt n, ?_, ?_⟩
  · -- ‖c'‖_E = 1
    rw [qf_div_left, L5.qf_symm M hsym, qf_div_left]
    rw [div_div, ← sq, Real.sq_sqrt hn0.le, div_self hn0.ne']
  · have hJ1 := GbP_jensen M hsym hpsd cvv lam hl0 hl1 (fun i => (xs i).r4) (fun i => (mp i).nuR)
      (fun i => (mp i).thR) (fun i => ((mp i).t : ℝ)) (fun i => ((hcor i).1).2.2.2)
    have hJ2 := GbP_jensen M hsym hpsd cvv lam hl0 hl1 (fun i => fun j => -(xs i).r4 j) (fun i => (mm i).nuR)
      (fun i => (mm i).thR) (fun i => ((mm i).t : ℝ)) (fun i => ((hcor i).2.1).2.2.2)
    have hneg : (fun j => -∑ i, lam i * (xs i).r4 j) = fun j => ∑ i, lam i * -(xs i).r4 j := by
      funext j
      rw [← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    have hc2 : ∀ i, GbP M cvv (xs i).r4 (mp i).nuR (mp i).thR (mp i).t
        + GbP M cvv (fun j => -(xs i).r4 j) (mm i).nuR (mm i).thR (mm i).t
        - qf M d0.r4 (xs i).r4 / Real.sqrt n < 0 := fun i => by linarith [(hcor i).2.2.2]
    have hsum := wavg_neg lam hl0 hl1 _ hc2
    have hrhs : qf M (fun j => d0.r4 j / Real.sqrt n) (fun m => ∑ i, lam i * (xs i).r4 m)
        = ∑ i, lam i * (qf M d0.r4 (xs i).r4 / Real.sqrt n) := by
      rw [qf_div_left, qf_lin_right, Finset.sum_div]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [hrhs, hneg]
    simp only [mul_sub, mul_add, Finset.sum_sub_distrib, Finset.sum_add_distrib] at hsum
    linarith

/-! ## 8. Trees, facets, the file -/

theorem treeOK_sound (C : Ctx) (k : Fin 4) (y : Fin 11 → ℝ) (hrows : ∀ i, rowDot (C.rowAt i) y ≤ (C.rowAt i).H)
    (hlo : ∀ k, (C.ylo.v11 k : ℝ) ≤ y k) (hhi : ∀ k, y k ≤ C.yhi.v11 k)
    (hsym : ∀ j l, EyR C y j l = EyR C y l j) (hpsd : ∀ v, 0 ≤ qf (EyR C y) v v) :
    ∀ (t : DTree) (c σ : V3), (0:ℝ) < σ.x0 → (0:ℝ) < σ.x1 → (0:ℝ) < σ.x2 → treeOK C k c σ t = true →
    ∀ xf : Fin 3 → ℝ, |xf 0 - c.x0| ≤ σ.x0 → |xf 1 - c.x1| ≤ σ.x1 → |xf 2 - c.x2| ≤ σ.x2 →
    DirGoodE (EyR C y) (cyR C y) ((Matrix.of fun a b => (C.T.m44 a b : ℝ)).mulVec (insR k (-1) xf))
  | .leaf cs, c, σ, h0, h1, h2, h, xf, hx0, hx1, hx2 =>
      leafOK_sound C k c σ cs h h0 h1 h2 y hrows hlo hhi hsym hpsd xf hx0 hx1 hx2
  | .node ax l r, c, σ, h0, h1, h2, h, x, hx0, hx1, hx2 => by
      simp only [treeOK, Bool.and_eq_true] at h
      obtain ⟨hl, hr⟩ := h
      have a0 := abs_le.mp hx0
      have a1 := abs_le.mp hx1
      have a2 := abs_le.mp hx2
      fin_cases ax
      · by_cases hs : x 0 ≤ c.x0
        · exact treeOK_sound C k y hrows hlo hhi hsym hpsd l (cL 0 c σ) (sH 0 σ)
            (by simp only [sH]; push_cast; linarith)
            (by simpa [sH] using h1) (by simpa [sH] using h2) hl x
            (by simp only [cL, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cL, sH] using hx1) (by simpa [cL, sH] using hx2)
        · exact treeOK_sound C k y hrows hlo hhi hsym hpsd r (cR 0 c σ) (sH 0 σ)
            (by simp only [sH]; push_cast; linarith)
            (by simpa [sH] using h1) (by simpa [sH] using h2) hr x
            (by simp only [cR, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cR, sH] using hx1) (by simpa [cR, sH] using hx2)
      · by_cases hs : x 1 ≤ c.x1
        · exact treeOK_sound C k y hrows hlo hhi hsym hpsd l (cL 1 c σ) (sH 1 σ) (by simpa [sH] using h0)
            (by simp only [sH]; push_cast; linarith) (by simpa [sH] using h2) hl x (by simpa [cL, sH] using hx0)
            (by simp only [cL, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cL, sH] using hx2)
        · exact treeOK_sound C k y hrows hlo hhi hsym hpsd r (cR 1 c σ) (sH 1 σ) (by simpa [sH] using h0)
            (by simp only [sH]; push_cast; linarith) (by simpa [sH] using h2) hr x (by simpa [cR, sH] using hx0)
            (by simp only [cR, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cR, sH] using hx2)
      · by_cases hs : x 2 ≤ c.x2
        · exact treeOK_sound C k y hrows hlo hhi hsym hpsd l (cL 2 c σ) (sH 2 σ) (by simpa [sH] using h0)
            (by simpa [sH] using h1) (by simp only [sH]; push_cast; linarith) hl x (by simpa [cL, sH] using hx0)
            (by simpa [cL, sH] using hx1)
            (by simp only [cL, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
        · exact treeOK_sound C k y hrows hlo hhi hsym hpsd r (cR 2 c σ) (sH 2 σ) (by simpa [sH] using h0)
            (by simpa [sH] using h1) (by simp only [sH]; push_cast; linarith) hr x (by simpa [cR, sH] using hx0)
            (by simpa [cR, sH] using hx1)
            (by simp only [cR, sH]; push_cast; rw [abs_le]; constructor <;> linarith)

theorem invOK_surj (T : AV) (h : invOK T = true) :
    Function.Surjective (Matrix.of fun a b => (T.m44 a b : ℝ)).mulVec := by
  simp only [invOK, List.all_eq_true, List.mem_finRange, true_implies, decide_eq_true_eq] at h
  refine L5.surj_of_rightInv _ (Matrix.of fun a b => ((invT T).m44 a b : ℝ)) ?_
  ext a c
  have hac := h a c
  simp only [Matrix.mul_apply, Matrix.of_apply, Fin.sum_univ_four, Matrix.one_apply]
  have : (((T.m44 a 0 * (invT T).m44 0 c + T.m44 a 1 * (invT T).m44 1 c + T.m44 a 2 * (invT T).m44 2 c
      + T.m44 a 3 * (invT T).m44 3 c : ℚ)) : ℝ) = ((if a = c then 1 else 0 : ℚ) : ℝ) := by rw [hac]
  push_cast at this
  rw [this]
  split_ifs <;> simp

theorem rowAt_cases (l : List ((Fin 11 → ℚ) × ℚ)) (m : ℕ) :
    (l.map toRow).toArray.getD m row0 = row0 ∨ ∃ r ∈ l, (l.map toRow).toArray.getD m row0 = toRow r := by
  by_cases hm : m < l.length
  · right
    refine ⟨l[m], List.getElem_mem hm, ?_⟩
    simp [Array.getD, hm]
  · left
    simp [Array.getD, hm]

theorem ctx_rowAt (Q : QData) (F : TreeFile) (i : Fin 5) (y : Fin 11 → ℝ)
    (hrows : ∀ r ∈ F.rowsF Q, ∑ k, (r.1 k : ℝ) * y k ≤ r.2) (m : ℕ) :
    rowDot ((F.ctx Q i).rowAt m) y ≤ ((F.ctx Q i).rowAt m).H := by
  have e : (F.ctx Q i).rowAt m = ((F.rowsF Q).map toRow).toArray.getD m row0 := rfl
  rw [e]
  rcases rowAt_cases (F.rowsF Q) m with h | ⟨r, hr, h⟩
  · rw [h, rowDot_row0]; simp [row0]
  · rw [h]
    simp only [toRow, rowDot, mk11_v11]
    exact hrows r hr

theorem ycert_sound (Q : QData) (F : TreeFile) (i : Fin 5) (h : ycertOK Q F (F.ctx Q i) = true)
    (y : Fin 11 → ℝ) (hrows : ∀ m, rowDot ((F.ctx Q i).rowAt m) y ≤ ((F.ctx Q i).rowAt m).H)
    (hbox : ∀ k, ((Q.slices.getD F.slice slice0).blo k : ℝ) ≤ y k ∧ y k ≤ (Q.slices.getD F.slice slice0).bhi k) :
    ∀ k, (F.ylo k : ℝ) ≤ y k ∧ y k ≤ F.yhi k := by
  intro k
  simp only [ycertOK, List.all_eq_true, List.mem_finRange, true_implies, Bool.and_eq_true, Bool.not_eq_true',
    decide_eq_true_eq] at h
  obtain ⟨⟨⟨hp1, _⟩, hv1⟩, ⟨⟨hp2, _⟩, hv2⟩⟩ := h k
  have hlo : ∀ k', ((mk11 (Q.slices.getD F.slice slice0).blo).v11 k' : ℝ) ≤ y k' := fun k' => by
    rw [mk11_v11]; exact (hbox k').1
  have hhi : ∀ k', y k' ≤ ((mk11 (Q.slices.getD F.slice slice0).bhi).v11 k' : ℝ) := fun k' => by
    rw [mk11_v11]; exact (hbox k').2
  have s1 := certVal_sound (F.ctx Q i).rowAt 0 (unitV k 1) _ _ _ hp1 y hlo hhi (fun q _ => hrows q.1)
  have s2 := certVal_sound (F.ctx Q i).rowAt 0 (unitV k (-1)) _ _ _ hp2 y hlo hhi (fun q _ => hrows q.1)
  have u1 : ∑ k', (((unitV k 1).v11 k' : ℚ) : ℝ) * y k' = y k := by
    simp only [unitV, mk11_v11]
    rw [Finset.sum_eq_single k]
    · simp
    · intro b _ hb; simp [hb]
    · simp
  have u2 : ∑ k', (((unitV k (-1)).v11 k' : ℚ) : ℝ) * y k' = -y k := by
    simp only [unitV, mk11_v11]
    rw [Finset.sum_eq_single k]
    · simp
    · intro b _ hb; simp [hb]
    · simp
  rw [u1] at s1
  rw [u2] at s2
  have v1 : ((certVal (F.ctx Q i).rowAt 0 (unitV k 1) (F.ycert.getD (2 * k.val) pc0).ent
      (mk11 (Q.slices.getD F.slice slice0).blo) (mk11 (Q.slices.getD F.slice slice0).bhi) : ℚ) : ℝ) ≤ F.yhi k := by
    exact_mod_cast hv1
  have v2 : ((certVal (F.ctx Q i).rowAt 0 (unitV k (-1)) (F.ycert.getD (2 * k.val + 1) pc0).ent
      (mk11 (Q.slices.getD F.slice slice0).blo) (mk11 (Q.slices.getD F.slice slice0).bhi) : ℚ) : ℝ) ≤ -F.ylo k := by
    exact_mod_cast hv2
  push_cast at s1 s2
  constructor <;> linarith

theorem EyR_ctx (Q : QData) (F : TreeFile) (i : Fin 5) (y : Fin 11 → ℝ) :
    EyR (F.ctx Q i) y = Egram i (sOf y) := by
  funext j l
  simp only [EyR, TreeFile.ctx, mk44_m44, mkE_e]
  rw [ER_aff]

theorem cyR_ctx (Q : QData) (F : TreeFile) (i : Fin 5) (y : Fin 11 → ℝ) :
    cyR (F.ctx Q i) y = cW (fun a => WR (Q.slices.getD F.slice slice0).rule y (cellPerm i a)) := by
  funext j
  simp only [cyR, TreeFile.ctx, mk4_v4, mkC_c]
  rw [cW_aff]

/-- **Soundness of the DR5TREE file check.** -/
theorem treeFile_dirGood (Q : QData) (j : ℕ) (i : Fin 5) (F : TreeFile) (h : treeFileOK Q j i F = true)
    (y : Fin 11 → ℝ) (hrows : ∀ r ∈ F.rowsF Q, ∑ k, (r.1 k : ℝ) * y k ≤ r.2)
    (hbox : ∀ k, ((Q.slices.getD j slice0).blo k : ℝ) ≤ y k ∧ y k ≤ (Q.slices.getD j slice0).bhi k)
    (hpsd : ∀ v, 0 ≤ qf (Egram i (sOf y)) v v) :
    ∀ d : Fin 4 → ℝ, d ≠ 0 →
      DirGoodE (Egram i (sOf y)) (cW (fun a => WR (Q.slices.getD j slice0).rule y (cellPerm i a))) d := by
  simp only [treeFileOK, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true, List.mem_finRange,
    true_implies] at h
  obtain ⟨⟨⟨⟨hsl, _⟩, hyc⟩, hinv⟩, htr⟩ := h
  subst hsl
  set C := F.ctx Q i with hC
  have hrowsC := ctx_rowAt Q F i y hrows
  have hyb := ycert_sound Q F i hyc y hrowsC hbox
  have hlo : ∀ k, (C.ylo.v11 k : ℝ) ≤ y k := fun k => by simp only [hC, TreeFile.ctx, mk11_v11]; exact (hyb k).1
  have hhi : ∀ k, y k ≤ C.yhi.v11 k := fun k => by simp only [hC, TreeFile.ctx, mk11_v11]; exact (hyb k).2
  have hE := EyR_ctx Q F i y
  have hc := cyR_ctx Q F i y
  rw [← hC] at hE hc
  have hsym : ∀ j l, EyR C y j l = EyR C y l j := fun j l => by rw [hE]; exact Egram_symm i (sOf y) j l
  have hpsd' : ∀ v, 0 ≤ qf (EyR C y) v v := fun v => by rw [hE]; exact hpsd v
  rw [← hE, ← hc]
  apply L5.cover_of_scale (DirGoodE (EyR C y) (cyR C y)) (fun d t ht hd => dirGoodE_smul _ _ d t ht hd)
    _ (invOK_surj C.T hinv)
  intro u hu ⟨k, hk⟩
  have hfree : ∀ q : Fin 3, |freeR k u q - (((0 : ℚ)) : ℝ)| ≤ (((1 : ℚ)) : ℝ) := fun q => by
    simpa using freeR_bound k u hu q
  rcases (abs_eq zero_le_one).mp hk with hp | hm
  · -- u_k = 1: use -u
    have hu' : ∀ j, |(-u) j| ≤ 1 := fun j => by simpa using hu j
    have hfree' : ∀ q : Fin 3, |freeR k (-u) q - (((0 : ℚ)) : ℝ)| ≤ (((1 : ℚ)) : ℝ) := fun q => by
      simpa using freeR_bound k (-u) hu' q
    have := treeOK_sound C k y hrowsC hlo hhi hsym hpsd' (F.facets.getD k dtree0) ⟨0, 0, 0⟩ ⟨1, 1, 1⟩
      (by norm_num) (by norm_num) (by norm_num) (htr k) (freeR k (-u)) (hfree' 0) (hfree' 1) (hfree' 2)
    have e : insR k (-1) (freeR k (-u)) = -u := by
      have := insR_eq k (-u)
      rw [Pi.neg_apply, hp] at this
      exact this
    rw [e, Matrix.mulVec_neg] at this
    apply dirGoodE_neg _ hsym
    exact this
  · have := treeOK_sound C k y hrowsC hlo hhi hsym hpsd' (F.facets.getD k dtree0) ⟨0, 0, 0⟩ ⟨1, 1, 1⟩
      (by norm_num) (by norm_num) (by norm_num) (htr k) (freeR k u) (hfree 0) (hfree 1) (hfree 2)
    have e : insR k (-1) (freeR k u) = u := by
      have := insR_eq k u
      rw [hm] at this
      exact this
    rw [e] at this
    exact this

end DRC

#print axioms DRC.treeFile_dirGood
