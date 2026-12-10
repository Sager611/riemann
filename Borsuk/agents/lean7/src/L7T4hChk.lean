import L7T4hRed

/-! # T4hChk: exact checker for T4h' direction certificates and its soundness (agent lean7)

Same data and tree format as lean6's T4Chk (T4Cell_0369.lean; certificates from t4cert.c with HLO HHI), with crux's
T4h bound: for each leaf, vertex v and corner δ_i, the checker verifies over ℚ that
Gbh_v(δ_i; a; h) + Gbh_v(-δ_i; b; h) < ⟨δ₀, δ_i⟩_v / n_v at h = h₀ and h = h₁ (n_v ≥ ‖δ₀‖_v, computed once per
leaf and vertex). Soundness: Jensen over the leaf box (rules affine in δ, Gbh convex in the rule data), then
T4H.T4hCell_of_cover. -/

open scoped InnerProductSpace

namespace T4HC
open T4Red T4Red.L6 T4Chk T4H T4H.L7

/-! ## 1. Checker (computable, over ℚ) -/

/-- The Lemma D4h bound for the rule of a at direction δ (same formula as T4H.Gbh). -/
def GbhQ (M : M3) (ρ h zt zb : ℚ) (a : Cand) (δ : Dir) : ℚ :=
  let w : Dir := ⟨δ.d0 + (a.k0 - a.f0 * δ.d0) - 2 * a.t2, δ.d1 + (a.k1 - a.f1 * δ.d1) - 2 * a.t3,
    δ.d2 + (a.k2 - a.f2 * δ.d2) - 2 * a.t4, 0⟩
  let mt := a.kt + a.ft * δ.dz
  let mb := a.kb - a.fb * δ.dz
  let tp := a.t1 + a.t2 + a.t3 + a.t4
  (qfQ M w w + 2 * tp * (w.d0 * M.a00 + w.d1 * M.a11 + w.d2 * M.a22) + 4 * tp ^ 2 * ρ
      + (δ.dz - mt + mb - 2 * h * a.t0) ^ 2) / (4 * (a.t0 + a.t1 + a.t2 + a.t3 + a.t4))
    + h * (δ.dz - mt + mb) + a.t0 * ρ + tp * (1 - ρ) + mt * zt - mb * zb

/-- The right-hand side ⟨δ₀, δ⟩_M / n. -/
def rhsQ (M : M3) (n : ℚ) (δ0 δ : Dir) : ℚ := (qfQ M δ0 δ + δ0.dz * δ.dz) / n

/-- Norm bound of the centre direction at the vertex matrix M. -/
def nQ (M : M3) (δ0 : Dir) : ℚ := sqrtUp (qfQ M δ0 δ0 + δ0.dz * δ0.dz)

def cornerOK (M : M3) (ρ h₀ h₁ zt zb n : ℚ) (a b : Cand) (δ0 δ : Dir) : Bool :=
  decide (GbhQ M ρ h₀ zt zb a δ + GbhQ M ρ h₀ zt zb b δ.neg < rhsQ M n δ0 δ) &&
  decide (GbhQ M ρ h₁ zt zb a δ + GbhQ M ρ h₁ zt zb b δ.neg < rhsQ M n δ0 δ)

def leafOKh (T : TMat) (D h₀ h₁ : ℚ) (cyl : Bool) (zt zb : ℚ) (k : Fin 4) (s : ℚ) (c σ : V3) (a b : Cand) :
    Bool :=
  candOK cyl a && candOK cyl b &&
  ((List.finRange 8).all fun i =>
    ruleOK a (TQ T (insQ k s (corner c σ i))) && ruleOK b (TQ T (insQ k s (corner c σ i))).neg) &&
  (List.finRange 7).all fun v =>
    (List.finRange 8).all fun i =>
      cornerOK (M3.ofFn (vert3Q D v)) (rvQ D v) h₀ h₁ zt zb (nQ (M3.ofFn (vert3Q D v)) (TQ T (insQ k s c))) a b
        (TQ T (insQ k s c)) (TQ T (insQ k s (corner c σ i)))

def treeOKh (T : TMat) (D h₀ h₁ : ℚ) (cyl : Bool) (zt zb : ℚ) (k : Fin 4) (s : ℚ) : V3 → V3 → CTree → Bool
  | c, σ, .leaf a b => leafOKh T D h₀ h₁ cyl zt zb k s c σ a b
  | c, σ, .node ax l r => treeOKh T D h₀ h₁ cyl zt zb k s (cL ax c σ) (sH ax σ) l &&
      treeOKh T D h₀ h₁ cyl zt zb k s (cR ax c σ) (sH ax σ) r

def certOKh (T : TMat) (D h₀ h₁ C : ℚ) (ts : Bool → Fin 8 → CTree) : Bool :=
  [true, false].all fun cyl => (List.finRange 8).all fun f =>
    treeOKh T D h₀ h₁ cyl (ztQ cyl C) (zbQ cyl C) (facetK f) (facetS f) ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ (ts cyl f)

/-! ## 2. Real interpretation and Jensen for Gbh -/

/-- Gbh with the rule of a at the real direction δ ∈ ℝ⁴. -/
noncomputable def GbhAt (M : Fin 3 → Fin 3 → ℝ) (ρ h zt zb : ℝ) (a : Cand) (δ : Fin 4 → ℝ) : ℝ :=
  Gbh M ρ h zt zb (dpart δ) (zpart δ) a.th (a.nu (dpart δ)) (a.mt (zpart δ)) (a.mb (zpart δ))

theorem GbhQ_cast (M : M3) (ρ h zt zb : ℚ) (a : Cand) (δ : Dir) :
    ((GbhQ M ρ h zt zb a δ : ℚ) : ℝ) = GbhAt M.R ρ h zt zb a δ.vec := by
  simp only [GbhQ, GbhAt, Gbh, qfQ, qf3, wv, th', Fin.sum_univ_three, Fin.sum_univ_five, M3.R, M3.get, Dir.vec,
    dpart, zpart, Cand.th, Cand.nu, Cand.mt, Cand.mb, Fin.castSucc_zero, Fin.castSucc_one, castSucc2, last3]
  push_cast
  simp
  ring

theorem Gbh_split (M : Fin 3 → Fin 3 → ℝ) (ρ h zt zb : ℝ) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ)
    (ν : Fin 3 → ℝ) (μt μb : ℝ) :
    Gbh M ρ h zt zb d dz θ ν μt μb =
      (qf3 M (wv d ν θ) (wv d ν θ) + (dz - μt + μb - 2 * h * θ 0) ^ 2) / (4 * ∑ k, θ k)
      + ((2 * th' θ * (wv d ν θ 0 * M 0 0 + wv d ν θ 1 * M 1 1 + wv d ν θ 2 * M 2 2) + 4 * th' θ ^ 2 * ρ)
          / (4 * ∑ k, θ k) + θ 0 * ρ + th' θ * (1 - ρ) + μt * zt - μb * zb)
      + h * (dz - μt + μb) := by
  unfold Gbh
  rw [Fin.sum_univ_three]
  ring

/-- **Jensen.** Gbh (θ fixed, θ ≥ 0) at averaged rule data is at most the average of Gbh. -/
theorem Gbh_jensen {ι : Type*} [Fintype ι] (M : Fin 3 → Fin 3 → ℝ) (hM : ∀ j k, M j k = M k j)
    (hpsd : ∀ x, 0 ≤ qf3 M x x) (ρ h zt zb : ℝ) (θ : Fin 5 → ℝ) (hθ : ∀ k, 0 ≤ θ k)
    (lam : ι → ℝ) (hl0 : ∀ i, 0 ≤ lam i) (hl1 : ∑ i, lam i = 1)
    (d : ι → Fin 3 → ℝ) (dz : ι → ℝ) (ν : ι → Fin 3 → ℝ) (μt μb : ι → ℝ) :
    Gbh M ρ h zt zb (fun j => ∑ i, lam i * d i j) (∑ i, lam i * dz i) θ (fun j => ∑ i, lam i * ν i j)
        (∑ i, lam i * μt i) (∑ i, lam i * μb i)
      ≤ ∑ i, lam i * Gbh M ρ h zt zb (d i) (dz i) θ (ν i) (μt i) (μb i) := by
  have hw : wv (fun j => ∑ i, lam i * d i j) (fun j => ∑ i, lam i * ν i j) θ
      = fun j => ∑ i, lam i * wv (d i) (ν i) θ j := by
    funext j
    simp only [wv]
    rw [Finset.sum_congr rfl fun i _ => (show lam i * (d i j + ν i j - 2 * θ j.succ.succ)
      = lam i * d i j + lam i * ν i j - 2 * θ j.succ.succ * lam i by ring)]
    rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, hl1, mul_one]
  have hz : (∑ i, lam i * dz i) - (∑ i, lam i * μt i) + (∑ i, lam i * μb i)
      = ∑ i, lam i * (dz i - μt i + μb i) := by
    rw [← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  have hz2 : (∑ i, lam i * dz i) - (∑ i, lam i * μt i) + (∑ i, lam i * μb i) - 2 * h * θ 0
      = ∑ i, lam i * (dz i - μt i + μb i - 2 * h * θ 0) := by
    rw [hz]
    have : ∑ i, lam i * (dz i - μt i + μb i - 2 * h * θ 0)
        = ∑ i, lam i * (dz i - μt i + μb i) - (∑ i, lam i) * (2 * h * θ 0) := by
      rw [Finset.sum_mul, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [this, hl1, one_mul]
  have hΘ : 0 ≤ ∑ k, θ k := Finset.sum_nonneg fun k _ => hθ k
  rw [Gbh_split, hw, hz2, hz]
  simp only [Gbh_split]
  have hJ := jensen_core M hM hpsd ρ zt zb (∑ k, θ k) (th' θ) (θ 0) hΘ lam hl0 hl1 (fun i => wv (d i) (ν i) θ)
    (fun i => dz i - μt i + μb i - 2 * h * θ 0) μt μb
  have hlin : h * ∑ i, lam i * (dz i - μt i + μb i) = ∑ i, lam i * (h * (dz i - μt i + μb i)) := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have hsplit : ∑ i, lam i * ((qf3 M (wv (d i) (ν i) θ) (wv (d i) (ν i) θ)
        + (dz i - μt i + μb i - 2 * h * θ 0) ^ 2) / (4 * ∑ k, θ k)
      + ((2 * th' θ * (wv (d i) (ν i) θ 0 * M 0 0 + wv (d i) (ν i) θ 1 * M 1 1 + wv (d i) (ν i) θ 2 * M 2 2)
          + 4 * th' θ ^ 2 * ρ) / (4 * ∑ k, θ k) + θ 0 * ρ + th' θ * (1 - ρ) + μt i * zt - μb i * zb)
      + h * (dz i - μt i + μb i))
      = ∑ i, lam i * ((qf3 M (wv (d i) (ν i) θ) (wv (d i) (ν i) θ)
        + (dz i - μt i + μb i - 2 * h * θ 0) ^ 2) / (4 * ∑ k, θ k)
      + ((2 * th' θ * (wv (d i) (ν i) θ 0 * M 0 0 + wv (d i) (ν i) θ 1 * M 1 1 + wv (d i) (ν i) θ 2 * M 2 2)
          + 4 * th' θ ^ 2 * ρ) / (4 * ∑ k, θ k) + θ 0 * ρ + th' θ * (1 - ρ) + μt i * zt - μb i * zb))
        + ∑ i, lam i * (h * (dz i - μt i + μb i)) := by
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [hsplit, hlin]
  linarith

theorem GbhAt_jensen (M : Fin 3 → Fin 3 → ℝ) (hM : ∀ j k, M j k = M k j) (hpsd : ∀ x, 0 ≤ qf3 M x x)
    (ρ h zt zb : ℝ) (a : Cand) (hθ : ∀ k, 0 ≤ a.th k) (lam : Fin 8 → ℝ) (hl0 : ∀ i, 0 ≤ lam i)
    (hl1 : ∑ i, lam i = 1) (δs : Fin 8 → Fin 4 → ℝ) :
    GbhAt M ρ h zt zb a (fun m => ∑ i, lam i * δs i m) ≤ ∑ i, lam i * GbhAt M ρ h zt zb a (δs i) := by
  unfold GbhAt
  have h1 : dpart (fun m => ∑ i, lam i * δs i m) = fun j => ∑ i, lam i * dpart (δs i) j := rfl
  have h2 : zpart (fun m => ∑ i, lam i * δs i m) = ∑ i, lam i * zpart (δs i) := rfl
  rw [h1, h2, nu_avg a lam hl1, mt_avg a lam hl1, mb_avg a lam hl1]
  exact Gbh_jensen M hM hpsd ρ h zt zb a.th hθ lam hl0 hl1 (fun i => dpart (δs i)) (fun i => zpart (δs i))
    (fun i => a.nu (dpart (δs i))) (fun i => a.mt (zpart (δs i))) (fun i => a.mb (zpart (δs i)))

theorem rhsQ_cast (M : M3) (n : ℚ) (δ0 δ : Dir) :
    ((rhsQ M n δ0 δ : ℚ) : ℝ) = qf3 M.R (fun j => dpart δ0.vec j / (n : ℝ)) (dpart δ.vec)
      + zpart δ0.vec / (n : ℝ) * zpart δ.vec := by
  unfold rhsQ
  push_cast
  rw [qfQ_cast, qf3_div_left, zpart_vec, zpart_vec]
  ring

/-! ## 3. Leaf, tree and certificate soundness -/

theorem leaf_soundH (T : TMat) (D h₀ h₁ C : ℚ) (hD0 : 0 ≤ D) (hD1 : D ≤ 1) (cyl : Bool) (k : Fin 4) (s : ℚ)
    (c σ : V3) (a b : Cand) (hσ0 : (0:ℝ) < σ.x0) (hσ1 : (0:ℝ) < σ.x1) (hσ2 : (0:ℝ) < σ.x2)
    (h : leafOKh T D h₀ h₁ cyl (ztQ cyl C) (zbQ cyl C) k s c σ a b = true)
    (x : Fin 3 → ℝ) (hx0 : |x 0 - c.x0| ≤ σ.x0) (hx1 : |x 1 - c.x1| ≤ σ.x1) (hx2 : |x 2 - c.x2| ≤ σ.x2) :
    DirGood4h (D : ℝ) (h₀ : ℝ) (h₁ : ℝ) (C : ℝ) cyl (dpart ((TmatR T).mulVec (insR k s x)))
      (zpart ((TmatR T).mulVec (insR k s x))) := by
  simp only [leafOKh, Bool.and_eq_true, List.all_eq_true, List.mem_finRange, true_implies] at h
  obtain ⟨⟨⟨ha, hb⟩, hrule⟩, hcor⟩ := h
  obtain ⟨lam, hl0, hl1, hlx⟩ := box_weights c σ x hσ0 hσ1 hσ2 hx0 hx1 hx2
  have hthA := th_nonneg cyl a ha
  have hthB := th_nonneg cyl b hb
  have hD0' : (0:ℝ) ≤ D := by exact_mod_cast hD0
  have hD1' : (D:ℝ) ≤ 1 := by exact_mod_cast hD1
  have hδ : (TmatR T).mulVec (insR k s x) = fun m => ∑ i, lam i * (TQ T (insQ k s (corner c σ i))).vec m := by
    rw [insR_avg k (s : ℝ) lam hl1 (fun i => (corner c σ i).vec) x hlx, mulVec_avg]
    funext m
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [TQ_vec, insQ_vec]
  rw [hδ]
  set δb : Fin 4 → ℝ := fun m => ∑ i, lam i * (TQ T (insQ k s (corner c σ i))).vec m with hδb
  set δn : Fin 4 → ℝ := fun m => ∑ i, lam i * (TQ T (insQ k s (corner c σ i))).neg.vec m with hδn
  have hneg : (fun m => -δb m) = δn := by
    funext m
    show -(∑ i, lam i * (TQ T (insQ k s (corner c σ i))).vec m)
      = ∑ i, lam i * (TQ T (insQ k s (corner c σ i))).neg.vec m
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun i _ => by rw [neg_vec]; ring
  have hd' : (fun j => -dpart δb j) = dpart δn := by rw [← hneg]; rfl
  have hz' : -zpart δb = zpart δn := by rw [← hneg]; rfl
  have hra : ∀ i, (∀ j, 0 ≤ a.nu (dpart (TQ T (insQ k s (corner c σ i))).vec) j) ∧
      0 ≤ a.mt (zpart (TQ T (insQ k s (corner c σ i))).vec) ∧
      0 ≤ a.mb (zpart (TQ T (insQ k s (corner c σ i))).vec) := fun i => by
    exact rule_real a _ (hrule i).1
  have hrb : ∀ i, (∀ j, 0 ≤ b.nu (dpart (TQ T (insQ k s (corner c σ i))).neg.vec) j) ∧
      0 ≤ b.mt (zpart (TQ T (insQ k s (corner c σ i))).neg.vec) ∧
      0 ≤ b.mb (zpart (TQ T (insQ k s (corner c σ i))).neg.vec) := fun i => by
    exact rule_real b _ (hrule i).2
  have edb : dpart δb = fun j => ∑ i, lam i * dpart (TQ T (insQ k s (corner c σ i))).vec j := rfl
  have ezb : zpart δb = ∑ i, lam i * zpart (TQ T (insQ k s (corner c σ i))).vec := rfl
  have edn : dpart δn = fun j => ∑ i, lam i * dpart (TQ T (insQ k s (corner c σ i))).neg.vec j := rfl
  have ezn : zpart δn = ∑ i, lam i * zpart (TQ T (insQ k s (corner c σ i))).neg.vec := rfl
  have hνA : ∀ j, 0 ≤ a.nu (dpart δb) j := fun j => by
    rw [edb, nu_avg a lam hl1]
    exact Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) ((hra i).1 j)
  have hmtA : 0 ≤ a.mt (zpart δb) := by
    rw [ezb, mt_avg a lam hl1]
    exact Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) (hra i).2.1
  have hmbA : 0 ≤ a.mb (zpart δb) := by
    rw [ezb, mb_avg a lam hl1]
    exact Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) (hra i).2.2
  have hνB : ∀ j, 0 ≤ b.nu (dpart δn) j := fun j => by
    rw [edn, nu_avg b lam hl1]
    exact Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) ((hrb i).1 j)
  have hmtB : 0 ≤ b.mt (zpart δn) := by
    rw [ezn, mt_avg b lam hl1]
    exact Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) (hrb i).2.1
  have hmbB : 0 ≤ b.mb (zpart δn) := by
    rw [ezn, mb_avg b lam hl1]
    exact Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) (hrb i).2.2
  unfold DirGood4h
  rw [hd', hz']
  set δ0 : Dir := TQ T (insQ k s c) with hδ0
  refine ⟨a.th, a.nu (dpart δb), a.mt (zpart δb), a.mb (zpart δb), b.th, b.nu (dpart δn), b.mt (zpart δn),
    b.mb (zpart δn), valid_of cyl a ha _ _ hνA hmtA hmbA, valid_of cyl b hb _ _ hνB hmtB hmbB,
    fun v j => dpart δ0.vec j / ((nQ (M3.ofFn (vert3Q D v)) δ0 : ℚ) : ℝ),
    fun v => zpart δ0.vec / ((nQ (M3.ofFn (vert3Q D v)) δ0 : ℚ) : ℝ),
    fun v => ⟨?_, ?_⟩⟩
  · have hn : (0:ℝ) < ((nQ (M3.ofFn (vert3Q D v)) δ0 : ℚ) : ℝ) := by
      exact_mod_cast sqrtUp_pos _
    apply cv_norm _ _ _ _ hn
    have h1 := le_sqrtUp_sq (qfQ (M3.ofFn (vert3Q D v)) δ0 δ0 + δ0.dz * δ0.dz)
    have h2 : (((qfQ (M3.ofFn (vert3Q D v)) δ0 δ0 + δ0.dz * δ0.dz : ℚ)) : ℝ)
        ≤ ((nQ (M3.ofFn (vert3Q D v)) δ0 : ℚ) : ℝ) ^ 2 := by exact_mod_cast h1
    rw [Rat.cast_add, Rat.cast_mul, qfQ_cast, ofFn_R] at h2
    rw [zpart_vec]
    exact h2
  · set n : ℝ := ((nQ (M3.ofFn (vert3Q D v)) δ0 : ℚ) : ℝ) with hn
    set E := vert3 (D : ℝ) v with hE
    have hlin : qf3 E (fun j => dpart δ0.vec j / n) (dpart δb) + zpart δ0.vec / n * zpart δb
        = ∑ i, lam i * (qf3 E (fun j => dpart δ0.vec j / n) (dpart (TQ T (insQ k s (corner c σ i))).vec)
          + zpart δ0.vec / n * zpart (TQ T (insQ k s (corner c σ i))).vec) := by
      rw [edb, qf3_wsum_right, ezb, Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    have hcv := hcor v
    have endpoint : ∀ hh : ℚ, (∀ i, ((GbhQ (M3.ofFn (vert3Q D v)) (rvQ D v) hh (ztQ cyl C) (zbQ cyl C) a
          (TQ T (insQ k s (corner c σ i))) + GbhQ (M3.ofFn (vert3Q D v)) (rvQ D v) hh (ztQ cyl C) (zbQ cyl C) b
          (TQ T (insQ k s (corner c σ i))).neg : ℚ) : ℝ)
          < ((rhsQ (M3.ofFn (vert3Q D v)) (nQ (M3.ofFn (vert3Q D v)) δ0) δ0
            (TQ T (insQ k s (corner c σ i))) : ℚ) : ℝ)) →
        Gbh E (rvert (D : ℝ) v) (hh : ℝ) (zT cyl (C : ℝ)) (zB cyl (C : ℝ)) (dpart δb) (zpart δb) a.th
            (a.nu (dpart δb)) (a.mt (zpart δb)) (a.mb (zpart δb))
          + Gbh E (rvert (D : ℝ) v) (hh : ℝ) (zT cyl (C : ℝ)) (zB cyl (C : ℝ)) (dpart δn) (zpart δn) b.th
            (b.nu (dpart δn)) (b.mt (zpart δn)) (b.mb (zpart δn))
          < qf3 E (fun j => dpart δ0.vec j / n) (dpart δb) + zpart δ0.vec / n * zpart δb := by
      intro hh hcorner
      have hJa : GbhAt E (rvert D v) hh (zT cyl C) (zB cyl C) a δb
          ≤ ∑ i, lam i * GbhAt E (rvert D v) hh (zT cyl C) (zB cyl C) a (TQ T (insQ k s (corner c σ i))).vec :=
        GbhAt_jensen E (vert3_symm D v) (vert3_psd D hD0' hD1' v) _ _ _ _ a hthA lam hl0 hl1 _
      have hJb : GbhAt E (rvert D v) hh (zT cyl C) (zB cyl C) b δn
          ≤ ∑ i, lam i * GbhAt E (rvert D v) hh (zT cyl C) (zB cyl C) b
            (TQ T (insQ k s (corner c σ i))).neg.vec :=
        GbhAt_jensen E (vert3_symm D v) (vert3_psd D hD0' hD1' v) _ _ _ _ b hthB lam hl0 hl1 _
      have hc2 : ∀ i, GbhAt E (rvert D v) hh (zT cyl C) (zB cyl C) a (TQ T (insQ k s (corner c σ i))).vec
          + GbhAt E (rvert D v) hh (zT cyl C) (zB cyl C) b (TQ T (insQ k s (corner c σ i))).neg.vec
          - (qf3 E (fun j => dpart δ0.vec j / n) (dpart (TQ T (insQ k s (corner c σ i))).vec)
            + zpart δ0.vec / n * zpart (TQ T (insQ k s (corner c σ i))).vec) < 0 := by
        intro i
        have hR := hcorner i
        rw [Rat.cast_add, GbhQ_cast, GbhQ_cast, rhsQ_cast, ofFn_R, rvQ_cast, ztQ_cast, zbQ_cast] at hR
        linarith
      have hsum := wavg_neg lam hl0 hl1 _ hc2
      simp only [mul_sub, mul_add, Finset.sum_sub_distrib, Finset.sum_add_distrib] at hsum hlin
      show GbhAt E (rvert D v) hh (zT cyl C) (zB cyl C) a δb + GbhAt E (rvert D v) hh (zT cyl C) (zB cyl C) b δn
        < qf3 E (fun j => dpart δ0.vec j / n) (dpart δb) + zpart δ0.vec / n * zpart δb
      linarith
    refine ⟨endpoint h₀ fun i => ?_, endpoint h₁ fun i => ?_⟩
    · have := hcv i
      simp only [cornerOK, Bool.and_eq_true, decide_eq_true_eq] at this
      exact_mod_cast this.1
    · have := hcv i
      simp only [cornerOK, Bool.and_eq_true, decide_eq_true_eq] at this
      exact_mod_cast this.2

theorem tree_soundH (T : TMat) (D h₀ h₁ C : ℚ) (hD0 : 0 ≤ D) (hD1 : D ≤ 1) (cyl : Bool) (k : Fin 4) (s : ℚ) :
    ∀ (t : CTree) (c σ : V3), (0:ℝ) < σ.x0 → (0:ℝ) < σ.x1 → (0:ℝ) < σ.x2 →
    treeOKh T D h₀ h₁ cyl (ztQ cyl C) (zbQ cyl C) k s c σ t = true →
    ∀ x : Fin 3 → ℝ, |x 0 - c.x0| ≤ σ.x0 → |x 1 - c.x1| ≤ σ.x1 → |x 2 - c.x2| ≤ σ.x2 →
    DirGood4h (D : ℝ) (h₀ : ℝ) (h₁ : ℝ) (C : ℝ) cyl (dpart ((TmatR T).mulVec (insR k s x)))
      (zpart ((TmatR T).mulVec (insR k s x)))
  | .leaf a b, c, σ, h0, h1, h2, h, x, hx0, hx1, hx2 =>
      leaf_soundH T D h₀ h₁ C hD0 hD1 cyl k s c σ a b h0 h1 h2 h x hx0 hx1 hx2
  | .node ax l r, c, σ, h0, h1, h2, h, x, hx0, hx1, hx2 => by
      simp only [treeOKh, Bool.and_eq_true] at h
      obtain ⟨hl, hr⟩ := h
      have a0 := abs_le.mp hx0
      have a1 := abs_le.mp hx1
      have a2 := abs_le.mp hx2
      fin_cases ax
      · by_cases hs : x 0 ≤ c.x0
        · exact tree_soundH T D h₀ h₁ C hD0 hD1 cyl k s l (cL 0 c σ) (sH 0 σ)
            (by simp only [sH]; push_cast; linarith)
            (by simpa [sH] using h1) (by simpa [sH] using h2) hl x
            (by simp only [cL, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cL, sH] using hx1) (by simpa [cL, sH] using hx2)
        · exact tree_soundH T D h₀ h₁ C hD0 hD1 cyl k s r (cR 0 c σ) (sH 0 σ)
            (by simp only [sH]; push_cast; linarith)
            (by simpa [sH] using h1) (by simpa [sH] using h2) hr x
            (by simp only [cR, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cR, sH] using hx1) (by simpa [cR, sH] using hx2)
      · by_cases hs : x 1 ≤ c.x1
        · exact tree_soundH T D h₀ h₁ C hD0 hD1 cyl k s l (cL 1 c σ) (sH 1 σ) (by simpa [sH] using h0)
            (by simp only [sH]; push_cast; linarith) (by simpa [sH] using h2) hl x (by simpa [cL, sH] using hx0)
            (by simp only [cL, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cL, sH] using hx2)
        · exact tree_soundH T D h₀ h₁ C hD0 hD1 cyl k s r (cR 1 c σ) (sH 1 σ) (by simpa [sH] using h0)
            (by simp only [sH]; push_cast; linarith) (by simpa [sH] using h2) hr x (by simpa [cR, sH] using hx0)
            (by simp only [cR, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cR, sH] using hx2)
      · by_cases hs : x 2 ≤ c.x2
        · exact tree_soundH T D h₀ h₁ C hD0 hD1 cyl k s l (cL 2 c σ) (sH 2 σ) (by simpa [sH] using h0)
            (by simpa [sH] using h1) (by simp only [sH]; push_cast; linarith) hl x (by simpa [cL, sH] using hx0)
            (by simpa [cL, sH] using hx1)
            (by simp only [cL, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
        · exact tree_soundH T D h₀ h₁ C hD0 hD1 cyl k s r (cR 2 c σ) (sH 2 σ) (by simpa [sH] using h0)
            (by simpa [sH] using h1) (by simp only [sH]; push_cast; linarith) hr x (by simpa [cR, sH] using hx0)
            (by simpa [cR, sH] using hx1)
            (by simp only [cR, sH]; push_cast; rw [abs_le]; constructor <;> linarith)

/-- **Checker soundness (T4h').** -/
theorem cert_soundH (T : TMat) (D h₀ h₁ C : ℚ) (hD0 : 0 ≤ D) (hD1 : D ≤ 1) (ts : Bool → Fin 8 → CTree)
    (h : certOKh T D h₀ h₁ C ts = true) :
    ∀ (cyl : Bool) (u : Fin 4 → ℝ), (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
      DirGood4h (D : ℝ) (h₀ : ℝ) (h₁ : ℝ) (C : ℝ) cyl (fun j => (TmatR T).mulVec u j.castSucc)
        ((TmatR T).mulVec u (Fin.last 3)) := by
  intro cyl u hu ⟨k, hk⟩
  simp only [certOKh, List.all_eq_true, List.mem_cons, List.mem_finRange, true_implies] at h
  have hc := h cyl (by cases cyl <;> simp)
  have hb : ∀ i : Fin 3, |freeR k u i - (((0 : ℚ)) : ℝ)| ≤ (((1 : ℚ)) : ℝ) := fun i => by
    simpa using freeR_bound k u hu i
  rcases (abs_eq zero_le_one).mp hk with hp | hm
  · have hf := hc ⟨2 * k.val + 1, by omega⟩
    have hfk : facetK ⟨2 * k.val + 1, by omega⟩ = k := by ext; simp [facetK]; omega
    have hfs : facetS ⟨2 * k.val + 1, by omega⟩ = 1 := by simp [facetS]
    rw [hfk, hfs] at hf
    have := tree_soundH T D h₀ h₁ C hD0 hD1 cyl k 1 _ ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ (by norm_num) (by norm_num)
      (by norm_num) hf (freeR k u) (hb 0) (hb 1) (hb 2)
    have e : insR k (((1 : ℚ)) : ℝ) (freeR k u) = u := by rw [Rat.cast_one, ← hp]; exact insR_eq k u
    rw [e] at this
    exact this
  · have hf := hc ⟨2 * k.val, by omega⟩
    have hfk : facetK ⟨2 * k.val, by omega⟩ = k := by ext; simp [facetK]
    have hfs : facetS ⟨2 * k.val, by omega⟩ = -1 := by simp [facetS]
    rw [hfk, hfs] at hf
    have := tree_soundH T D h₀ h₁ C hD0 hD1 cyl k (-1) _ ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ (by norm_num) (by norm_num)
      (by norm_num) hf (freeR k u) (hb 0) (hb 1) (hb 2)
    have e : insR k (((-1 : ℚ)) : ℝ) (freeR k u) = u := by
      rw [Rat.cast_neg, Rat.cast_one, ← hm]; exact insR_eq k u
    rw [e] at this
    exact this

/-- crux's direction matrix T3 as computed by the gcc build of t4cert.c on the remote box (differs from lean6's
T3c in one last bit of the (0,2) entry; any invertible T is valid). -/
def T3h : TMat := ⟨(1 : ℚ), (-5200308914369309 / 9007199254740992 : ℚ), (-1838586848807695 / 4503599627370496 : ℚ),
  (5200308914369309 / 4503599627370496 : ℚ), (-114911678050481 / 281474976710656 : ℚ),
  (2757880273211543 / 2251799813685248 : ℚ)⟩

theorem Tsurj_h : Function.Surjective (TmatR T3h).mulVec := by
  refine surj_of_rightInv _ (Matrix.of ![![(1 : ℝ), (1 / 2 : ℝ), (1 / 2 : ℝ), 0],
    ![0, (4503599627370496 / 5200308914369309 : ℝ),
      (318471501814562852825586466816 / 1103217643811173267416444902599 : ℝ), 0],
    ![0, 0, (2251799813685248 / 2757880273211543 : ℝ), 0], ![0, 0, 0, 1]]) ?_
  ext i j
  fin_cases i <;> fin_cases j <;> simp [TmatR, T3h, Matrix.mul_apply, Fin.sum_univ_four] <;> norm_num

/-- **T4hCell from a passing certificate.** -/
theorem T4hCell_of_cert (D h₀ h₁ C : ℚ) (hD0 : 0 < D) (hD1 : D < 1) (ts : Bool → Fin 8 → CTree)
    (h : certOKh T3h D h₀ h₁ C ts = true) : T4hCell (D : ℝ) (h₀ : ℝ) (h₁ : ℝ) (C : ℝ) :=
  T4hCell_of_cover (D : ℝ) h₀ h₁ C (by exact_mod_cast hD0) (by exact_mod_cast hD1) (TmatR T3h) Tsurj_h
    (cert_soundH T3h D h₀ h₁ C hD0.le hD1.le ts h)

end T4HC

#print axioms T4HC.T4hCell_of_cert

