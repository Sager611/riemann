import KQBridge
import KP7Core
import L7Powa

/-! # KP7Bridge (agent kern): the KQ mirror of lean4's P7Chk power-cell checker computes the same values -/

namespace Kern.P7
open Kern

/-! ## Decoding -/

def V3.toQ (c : V3) : P7Chk.V3 ℚ := ⟨c.x0.toRat, c.x1.toRat, c.x2.toRat⟩
def V4.toQ (x : V4) : P7Chk.V4 ℚ := ⟨x.x0.toRat, x.x1.toRat, x.x2.toRat, x.x3.toRat⟩
def M4.toQ (M : M4) : P7Chk.M4 ℚ := ⟨M.r0.toQ, M.r1.toQ, M.r2.toQ, M.r3.toQ⟩
def Facet.toQ (F : Facet) : P7Chk.Facet ℚ := ⟨F.k, F.s, F.c0.toQ, F.c1.toQ, F.c2.toQ⟩
def MultP.toQ (m : MultP) : P7Chk.MultP ℚ := ⟨m.nu1.toQ, m.th1.toQ, m.t1.toRat, m.nu2.toQ, m.th2.toQ, m.t2.toRat⟩
def CTreeP.toQ : CTreeP → P7Chk.CTreeP
  | .leaf m => .leaf m.toQ
  | .node ax l r => .node ax l.toQ r.toQ

@[simp] theorem V3.toQ_x0 (c : V3) : c.toQ.x0 = c.x0.toRat := rfl
@[simp] theorem V3.toQ_x1 (c : V3) : c.toQ.x1 = c.x1.toRat := rfl
@[simp] theorem V3.toQ_x2 (c : V3) : c.toQ.x2 = c.x2.toRat := rfl
@[simp] theorem V4.toQ_x0 (x : V4) : x.toQ.x0 = x.x0.toRat := rfl
@[simp] theorem V4.toQ_x1 (x : V4) : x.toQ.x1 = x.x1.toRat := rfl
@[simp] theorem V4.toQ_x2 (x : V4) : x.toQ.x2 = x.x2.toRat := rfl
@[simp] theorem V4.toQ_x3 (x : V4) : x.toQ.x3 = x.x3.toRat := rfl
@[simp] theorem M4.toQ_r0 (M : M4) : M.toQ.r0 = M.r0.toQ := rfl
@[simp] theorem M4.toQ_r1 (M : M4) : M.toQ.r1 = M.r1.toQ := rfl
@[simp] theorem M4.toQ_r2 (M : M4) : M.toQ.r2 = M.r2.toQ := rfl
@[simp] theorem M4.toQ_r3 (M : M4) : M.toQ.r3 = M.r3.toQ := rfl
@[simp] theorem Facet.toQ_k (F : Facet) : F.toQ.k = F.k := rfl
@[simp] theorem Facet.toQ_s (F : Facet) : F.toQ.s = F.s := rfl
@[simp] theorem Facet.toQ_c0 (F : Facet) : F.toQ.c0 = F.c0.toQ := rfl
@[simp] theorem Facet.toQ_c1 (F : Facet) : F.toQ.c1 = F.c1.toQ := rfl
@[simp] theorem Facet.toQ_c2 (F : Facet) : F.toQ.c2 = F.c2.toQ := rfl
@[simp] theorem MultP.toQ_nu1 (m : MultP) : m.toQ.nu1 = m.nu1.toQ := rfl
@[simp] theorem MultP.toQ_th1 (m : MultP) : m.toQ.th1 = m.th1.toQ := rfl
@[simp] theorem MultP.toQ_t1 (m : MultP) : m.toQ.t1 = m.t1.toRat := rfl
@[simp] theorem MultP.toQ_nu2 (m : MultP) : m.toQ.nu2 = m.nu2.toQ := rfl
@[simp] theorem MultP.toQ_th2 (m : MultP) : m.toQ.th2 = m.th2.toQ := rfl
@[simp] theorem MultP.toQ_t2 (m : MultP) : m.toQ.t2 = m.t2.toRat := rfl

@[simp] theorem two_toRat : two.toRat = 2 := by simp [two]
@[simp] theorem four_toRat : four.toRat = 4 := by simp [four]
@[simp] theorem s67_toRat : s67.toRat = 6 / 7 := by simp [s67, KQ.toRat]
@[simp] theorem m17_toRat : m17.toRat = -1 / 7 := by norm_num [m17, KQ.toRat]
@[simp] theorem mkq_toRat (p n e q : ℕ) : (mkq p n e q).toRat = ((p : ℚ) - n) / (2 ^ e * (q + 1)) := by
  simp [mkq, KQ.toRat]

theorem KQ.abs_toRat (x : KQ) : (KQ.abs x).toRat = |x.toRat| := by
  unfold KQ.abs
  cases h : Nat.ble x.n x.p
  · have hlt : x.p < x.n := by
      have := Nat.not_le_of_not_ble_eq_true (by rw [h]; decide)
      omega
    have : x.toRat < 0 := by
      rw [KQ.toRat]
      apply div_neg_of_neg_of_pos _ x.den_pos
      have : (x.p : ℚ) < x.n := by exact_mod_cast hlt
      linarith
    simp only [KQ.toRat_neg, abs_of_neg this]
  · have hle : x.n ≤ x.p := by simpa [Nat.ble_eq] using h
    have : 0 ≤ x.toRat := by
      rw [KQ.toRat]
      apply div_nonneg _ x.den_pos.le
      have : (x.n : ℚ) ≤ x.p := by exact_mod_cast hle
      linarith
    simp only [abs_of_nonneg this]

/-! ## Vector operations -/

theorem V4.ofFn_toQ (f : Fin 4 → KQ) : (V4.ofFn f).toQ = P7Chk.V4.ofFn (fun i => (f i).toRat) := rfl
theorem M4.ofFn_toQ (f : Fin 4 → Fin 4 → KQ) :
    (M4.ofFn f).toQ = P7Chk.M4.ofFn (fun i j => (f i j).toRat) := rfl

theorem V4.dot_toRat (x y : V4) : (x.dot y).toRat = P7Chk.V4.dot x.toQ y.toQ := by
  simp only [V4.dot, P7Chk.V4.dot, KQ.toRat_add, KQ.toRat_mul, V4.toQ_x0, V4.toQ_x1, V4.toQ_x2, V4.toQ_x3]
  all_goals rfl
theorem V4.sum_toRat (x : V4) : x.sum.toRat = P7Chk.V4.sum x.toQ := by
  simp only [V4.sum, P7Chk.V4.sum, KQ.toRat_add, V4.toQ_x0, V4.toQ_x1, V4.toQ_x2, V4.toQ_x3]
  all_goals rfl
theorem V4.add_toQ (x y : V4) : (x.add y).toQ = P7Chk.V4.add x.toQ y.toQ := by
  simp only [V4.add, P7Chk.V4.add, V4.toQ, KQ.toRat_add]
  all_goals rfl
theorem V4.sub_toQ (x y : V4) : (x.sub y).toQ = P7Chk.V4.sub x.toQ y.toQ := by
  simp only [V4.sub, P7Chk.V4.sub, V4.toQ, KQ.toRat_sub]
  all_goals rfl
theorem V4.smul_toQ (a : KQ) (x : V4) : (x.smul a).toQ = P7Chk.V4.smul a.toRat x.toQ := by
  simp only [V4.smul, P7Chk.V4.smul, V4.toQ, KQ.toRat_mul]
  all_goals rfl
theorem V4.hmul_toQ (x y : V4) : (x.hmul y).toQ = P7Chk.V4.hmul x.toQ y.toQ := by
  simp only [V4.hmul, P7Chk.V4.hmul, V4.toQ, KQ.toRat_mul]
  all_goals rfl
theorem V4.abs_toQ (x : V4) : x.abs.toQ = P7Chk.V4.abs x.toQ := by
  simp only [V4.abs, P7Chk.V4.abs, V4.toQ, KQ.abs_toRat]
  all_goals rfl
theorem V4.neg_toQ (x : V4) : x.neg.toQ = P7Chk.V4.neg x.toQ := by
  simp only [V4.neg, P7Chk.V4.neg, V4.toQ, KQ.toRat_neg]
  all_goals rfl
theorem M4.mulV_toQ (M : M4) (x : V4) : (M.mulV x).toQ = P7Chk.M4.mulV M.toQ x.toQ := by
  simp only [M4.mulV, P7Chk.M4.mulV, V4.toQ, V4.dot_toRat, M4.toQ_r0, M4.toQ_r1, M4.toQ_r2, M4.toQ_r3]
theorem M4.diag_toQ (M : M4) : M.diag.toQ = P7Chk.M4.diag M.toQ := rfl

theorem mask1_toRat (r v : KQ) : (mask1 r v).toRat = if r.toRat ≤ v.toRat then 0 else 1 := by
  unfold mask1
  rw [KQ.le_eq]
  by_cases h : r.toRat ≤ v.toRat <;> simp [h]

theorem maskV_toQ (rad ν : V4) : (maskV rad ν).toQ = P7Chk.maskV rad.toQ ν.toQ := by
  simp only [maskV, P7Chk.maskV, V4.toQ, mask1_toRat]
  all_goals rfl

theorem Qmul_toQ (E : M4) (P1 P2 : V4) (Θ1 Θ2 : KQ) (x : V4) :
    (Qmul E P1 P2 Θ1 Θ2 x).toQ = P7Chk.Qmul E.toQ P1.toQ P2.toQ Θ1.toRat Θ2.toRat x.toQ := by
  simp only [Qmul, P7Chk.Qmul, V4.add_toQ, V4.smul_toQ, V4.hmul_toQ, M4.mulV_toQ, KQ.toRat_div, KQ.toRat_one,
    KQ.toRat_mul, four_toRat]
  all_goals rfl

theorem lcRad_toQ (F : Facet) (σ : V3) : (lcRad F σ).toQ = P7Chk.lcRad F.toQ σ.toQ := by
  simp only [lcRad, P7Chk.lcRad, V4.add_toQ, V4.smul_toQ, V4.abs_toQ, Facet.toQ_c0, Facet.toQ_c1, Facet.toQ_c2,
    V3.toQ_x0, V3.toQ_x1, V3.toQ_x2]

theorem T1_toRat (m : MultP) : m.T1.toRat = P7Chk.MultP.T1 m.toQ := by
  simp only [MultP.T1, P7Chk.MultP.T1, KQ.toRat_add, V4.sum_toRat, MultP.toQ_th1, MultP.toQ_t1]
  all_goals rfl
theorem T2_toRat (m : MultP) : m.T2.toRat = P7Chk.MultP.T2 m.toQ := by
  simp only [MultP.T2, P7Chk.MultP.T2, KQ.toRat_add, V4.sum_toRat, MultP.toQ_th2, MultP.toQ_t2]
  all_goals rfl

theorem lpW1_toQ (d0 : V4) (m : MultP) : (lpW1 d0 m).toQ = P7Chk.lpW1 d0.toQ m.toQ := by
  simp only [lpW1, P7Chk.lpW1, V4.sub_toQ, V4.add_toQ, V4.smul_toQ, two_toRat, MultP.toQ_nu1, MultP.toQ_th1]
  all_goals rfl
theorem lpW2_toQ (d0 : V4) (m : MultP) : (lpW2 d0 m).toQ = P7Chk.lpW2 d0.toQ m.toQ := by
  simp only [lpW2, P7Chk.lpW2, V4.sub_toQ, V4.add_toQ, V4.smul_toQ, V4.neg_toQ, two_toRat, MultP.toQ_nu2,
    MultP.toQ_th2]
  all_goals rfl

theorem lpA_toRat (E : M4) (cv d0 : V4) (m : MultP) (n : KQ) :
    (lpA E cv d0 m n).toRat = P7Chk.lpA E.toQ cv.toQ d0.toQ m.toQ n.toRat := by
  simp only [lpA, P7Chk.lpA, KQ.toRat_add, KQ.toRat_sub, KQ.toRat_mul, KQ.toRat_div, V4.dot_toRat, M4.mulV_toQ,
    M4.diag_toQ, lpW1_toQ, lpW2_toQ, T1_toRat, T2_toRat, two_toRat, four_toRat, MultP.toQ_nu1, MultP.toQ_nu2]
  all_goals rfl

theorem lpG_toQ (E : M4) (cv : V4) (F : Facet) (σ : V3) (d0 : V4) (m : MultP) (n : KQ) :
    (lpG E cv F σ d0 m n).toQ = P7Chk.lpG E.toQ cv.toQ F.toQ σ.toQ d0.toQ m.toQ n.toRat := by
  simp only [lpG, P7Chk.lpG, V4.add_toQ, V4.sub_toQ, V4.hmul_toQ, V4.smul_toQ, maskV_toQ, lcRad_toQ, M4.mulV_toQ,
    M4.diag_toQ, lpW1_toQ, lpW2_toQ, KQ.toRat_div, KQ.toRat_one, KQ.toRat_mul, two_toRat, T1_toRat, T2_toRat,
    MultP.toQ_nu1, MultP.toQ_nu2]
  all_goals rfl

theorem lpQ_toQ (E : M4) (F : Facet) (σ : V3) (m : MultP) (x : V4) :
    (lpQ E F σ m x).toQ = P7Chk.lpQ E.toQ F.toQ σ.toQ m.toQ x.toQ := by
  simp only [lpQ, P7Chk.lpQ, Qmul_toQ, maskV_toQ, lcRad_toQ, T1_toRat, T2_toRat, MultP.toQ_nu1, MultP.toQ_nu2]

theorem leafCoreP_toRat (E : M4) (cv : V4) (F : Facet) (d0 : V4) (σ : V3) (m : MultP) (n : KQ) :
    (leafCoreP E cv F d0 σ m n).toRat = P7Chk.leafCoreP E.toQ cv.toQ F.toQ d0.toQ σ.toQ m.toQ n.toRat := by
  simp only [leafCoreP, P7Chk.leafCoreP, KQ.toRat_add, KQ.toRat_mul, KQ.abs_toRat, V4.dot_toRat, lpA_toRat,
    lpG_toQ, lpQ_toQ, Facet.toQ_c0, Facet.toQ_c1, Facet.toQ_c2, V3.toQ_x0, V3.toQ_x1, V3.toQ_x2]
  all_goals rfl

/-! ## Directions, boxes, facets, vertices -/

theorem V4.nonneg_eq (x : V4) : x.nonneg = decide (P7Chk.V4.nonneg x.toQ) := by
  rw [Bool.eq_iff_iff, Kern.dec_true]
  simp [V4.nonneg, P7Chk.V4.nonneg, KQ.le_eq, and_assoc]

theorem Tmul_toQ (x : V4) : (Tmul x).toQ = P7Chk.Tmul x.toQ := by
  simp only [Tmul, P7Chk.Tmul, V4.toQ, KQ.toRat_add, KQ.toRat_mul, m17_toRat, V4.sum_toRat]
  all_goals rfl

theorem sgn_toRat (s : Bool) : (sgn s).toRat = P7Chk.sgn s := by
  cases s <;> simp [sgn, P7Chk.sgn]

theorem ins_toQ (k : Fin 4) (x : KQ) (c : V3) : (V4.ins k x c).toQ = P7Chk.V4.ins k x.toRat c.toQ := by
  fin_cases k <;> rfl

theorem cL_toQ (ax : Fin 3) (c σ : V3) : (cL ax c σ).toQ = P7Chk.cL ax c.toQ σ.toQ := by
  fin_cases ax <;> simp [cL, P7Chk.cL, V3.toQ] <;> rfl
theorem cR_toQ (ax : Fin 3) (c σ : V3) : (cR ax c σ).toQ = P7Chk.cR ax c.toQ σ.toQ := by
  fin_cases ax <;> simp [cR, P7Chk.cR, V3.toQ] <;> rfl
theorem sH_toQ (ax : Fin 3) (σ : V3) : (sH ax σ).toQ = P7Chk.sH ax σ.toQ := by
  fin_cases ax <;> simp [sH, P7Chk.sH, V3.toQ] <;> rfl

theorem Tcol_toQ (j : Fin 4) : (Tcol j).toQ = (P7Chk.Tcol j : P7Chk.V4 ℚ) := by
  simp only [Tcol, P7Chk.Tcol, V4.ofFn_toQ]
  congr 1
  funext i
  split_ifs <;> simp

theorem sa_eq (k : Fin 4) (i : Fin 3) : sa k i = k.succAbove i := by
  fin_cases k <;> fin_cases i <;> rfl

theorem mkFacet_toQ (k : Fin 4) (s : Bool) : (mkFacet k s).toQ = (P7Chk.mkFacet k s : P7Chk.Facet ℚ) := by
  simp only [mkFacet, P7Chk.mkFacet, Facet.toQ, Tcol_toQ, sa_eq]

theorem pa_eq : pa = P7Red.pa := by
  funext i
  fin_cases i <;> rfl
theorem pb_eq : pb = P7Red.pb := by
  funext i
  fin_cases i <;> rfl

theorem qvQ_toRat (D : KQ) (v : Fin 11) (a b : Fin 5) : (qvQ D v a b).toRat = P7Chk.qvQ D.toRat v a b := by
  unfold qvQ P7Chk.qvQ
  rw [pa_eq, pb_eq]
  split_ifs <;> simp

theorem gramQ_toRat (q : Fin 5 → Fin 5 → KQ) (j k : Fin 4) :
    (gramQ q j k).toRat = P7Chk.gramQ (fun a b => (q a b).toRat) j k := by
  unfold gramQ P7Chk.gramQ
  split_ifs <;> simp

theorem vertQ_toRat (D : KQ) (v : Fin 11) (j k : Fin 4) : (vertQ D v j k).toRat = P7Chk.vertQ D.toRat v j k := by
  simp only [vertQ, P7Chk.vertQ, gramQ_toRat, qvQ_toRat]

theorem defectQ_toRat (q : Fin 5 → Fin 5 → KQ) (a : Fin 5) :
    (defectQ q a).toRat = P7Chk.defectQ (fun x y => (q x y).toRat) a := by
  simp only [defectQ, P7Chk.defectQ, Fin.sum_univ_five, KQ.toRat_add]
  congr 1 <;> [congr 1; skip] <;> (try congr 1) <;> (try congr 1) <;> split_ifs <;> simp

theorem cvecQ_toRat (β D : KQ) (v : Fin 11) (j : Fin 4) : (cvecQ β D v j).toRat = P7Chk.cvecQ β.toRat D.toRat v j := by
  simp only [cvecQ, P7Chk.cvecQ, KQ.toRat_div, KQ.toRat_mul, KQ.toRat_sub, two_toRat, defectQ_toRat, qvQ_toRat]

/-! ## Square root, leaves, trees, certificate -/

theorem isqrt_eq (n : ℕ) : isqrt n = Nat.sqrt n := by
  unfold isqrt
  simp only
  generalize newton n 200 (Nat.shiftLeft 1 (Nat.add (Nat.div (Nat.log2 n) 2) 1)) = r
  cases h : (Nat.ble (Nat.mul r r) n && Nat.blt n (Nat.mul (Nat.add r 1) (Nat.add r 1)))
  · rfl
  · simp only [Bool.and_eq_true, Nat.ble_eq, Nat.blt_eq] at h
    exact Nat.eq_sqrt.mpr ⟨h.1, h.2⟩

theorem ceil_nat_div (A D : ℕ) (hD : 0 < D) : (⌈((A : ℚ) / D)⌉).toNat = (A + (D - 1)) / D := by
  have h1 := Nat.div_mul_le_self (A + (D - 1)) D
  have h2 := Nat.lt_mul_div_succ (A + (D - 1)) hD
  have hD' : (0 : ℚ) < D := by exact_mod_cast hD
  set z := (A + (D - 1)) / D with hz
  have i1 : z * D + 1 ≤ A + D := by omega
  have i2 : A + D ≤ D * z + D := by rw [Nat.mul_succ] at h2; omega
  have j1 : (z : ℚ) * D + 1 ≤ A + D := by exact_mod_cast i1
  have j2 : (A : ℚ) + D ≤ D * z + D := by exact_mod_cast i2
  have hc : ⌈((A : ℚ) / D)⌉ = ((z : ℕ) : ℤ) := by
    rw [Int.ceil_eq_iff, Int.cast_natCast]
    constructor
    · rw [lt_div_iff₀ hD']
      nlinarith
    · rw [div_le_iff₀ hD']
      nlinarith
  rw [hc]
  simp

theorem sqrtUp_toRat (N : KQ) : (sqrtUp N).toRat = P7Chk.sqrtUp N.toRat := by
  have hD : 0 < Nat.shiftLeft N.q N.e := by rw [nat_shiftLeft]; exact Nat.mul_pos N.hq (Nat.two_pow_pos _)
  have key : Nat.div (Nat.add (Nat.mul (Nat.sub N.p N.n) (Nat.pow 4 30)) (Nat.sub (Nat.shiftLeft N.q N.e) 1))
      (Nat.shiftLeft N.q N.e) = (⌈N.toRat * P7Chk.p60⌉).toNat := by
    by_cases hpn : N.n ≤ N.p
    · have e : N.toRat * P7Chk.p60 = (((N.p - N.n) * 4 ^ 30 : ℕ) : ℚ) / ((Nat.shiftLeft N.q N.e : ℕ) : ℚ) := by
        rw [nat_shiftLeft, KQ.toRat, P7Chk.p60]
        push_cast [hpn]
        ring
      rw [e, ceil_nat_div _ _ hD]
      rfl
    · have hle : N.toRat * P7Chk.p60 ≤ 0 := by
        have : (N.p : ℚ) - N.n ≤ 0 := by
          have : (N.p : ℚ) < N.n := by exact_mod_cast (Nat.lt_of_not_le hpn)
          linarith
        have := N.den_pos
        rw [KQ.toRat, P7Chk.p60]
        have : ((N.p : ℚ) - N.n) / (2 ^ N.e * N.q) ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) this.le
        nlinarith
      have h0 : (⌈N.toRat * P7Chk.p60⌉).toNat = 0 := by
        apply Int.toNat_of_nonpos
        exact Int.ceil_le.mpr (by simpa using hle)
      rw [h0]
      change ((N.p - N.n) * 4 ^ 30 + (Nat.shiftLeft N.q N.e - 1)) / Nat.shiftLeft N.q N.e = 0
      rw [Nat.sub_eq_zero_of_le (Nat.le_of_not_le hpn), Nat.zero_mul, Nat.zero_add]
      exact Nat.div_eq_of_lt (Nat.sub_lt hD Nat.one_pos)
  simp only [sqrtUp, P7Chk.sqrtUp, KQ.toRat, isqrt_eq, key, P7Chk.p30]
  push_cast
  ring

theorem leafValP_toRat (E : M4) (cv : V4) (F : Facet) (d0 : V4) (σ : V3) (m : MultP) :
    (leafValP E cv F d0 σ m).toRat = P7Chk.leafValP E.toQ cv.toQ F.toQ d0.toQ σ.toQ m.toQ := by
  simp only [leafValP, P7Chk.leafValP, leafCoreP_toRat, sqrtUp_toRat, V4.dot_toRat, M4.mulV_toQ]

def pairQ (Ec : M4 × V4) : P7Chk.M4 ℚ × P7Chk.V4 ℚ := (Ec.1.toQ, Ec.2.toQ)

theorem leafValP_le_eq (E : M4) (cv : V4) (F : Facet) (d0 : V4) (σ : V3) (m : MultP) (η : KQ) :
    KQ.le (leafValP E cv F d0 σ m) (KQ.neg η)
      = decide (P7Chk.leafValP E.toQ cv.toQ F.toQ d0.toQ σ.toQ m.toQ ≤ -η.toRat) := by
  rw [KQ.le_eq, KQ.toRat_neg, leafValP_toRat]

theorem leafOKP_eq (Vs : List (M4 × V4)) (η : KQ) (F : Facet) (c σ : V3) (m : MultP) :
    leafOKP Vs η F c σ m = P7Chk.leafOKP (Vs.map pairQ).toArray η.toRat F.toQ c.toQ σ.toQ m.toQ := by
  unfold leafOKP P7Chk.leafOKP
  simp only [List.all_toArray, List.all_map, Function.comp_def, pairQ, leafValP_le_eq, leafValP_toRat, KQ.toRat_neg,
    Tmul_toQ, ins_toQ, sgn_toRat,
    Facet.toQ_k, Facet.toQ_s, V4.nonneg_eq, KQ.le_eq, KQ.lt_eq, KQ.toRat_zero, T1_toRat, T2_toRat, MultP.toQ_nu1,
    MultP.toQ_th1, MultP.toQ_nu2, MultP.toQ_th2, MultP.toQ_t1, MultP.toQ_t2]
  all_goals rfl

theorem treeOKP_eq (Vs : List (M4 × V4)) (η : KQ) (F : Facet) :
    ∀ (t : CTreeP) (c σ : V3), treeOKP Vs η F c σ t
      = P7Chk.treeOKP (Vs.map pairQ).toArray η.toRat F.toQ c.toQ σ.toQ t.toQ
  | .leaf m, c, σ => by simp only [treeOKP, P7Chk.treeOKP, CTreeP.toQ, leafOKP_eq]
  | .node ax l r, c, σ => by
      simp only [treeOKP, P7Chk.treeOKP, CTreeP.toQ, treeOKP_eq Vs η F l, treeOKP_eq Vs η F r, cL_toQ, cR_toQ,
        sH_toQ]

theorem vertList_toQ (β D : KQ) : ((vertListP β D).map pairQ).toArray = P7Chk.vertArrP β.toRat D.toRat := by
  unfold P7Chk.vertArrP vertListP
  apply Array.ext'
  simp only [Array.toList_ofFn, List.map_map, List.ofFn_eq_map, List.toList_toArray]
  apply List.map_congr_left
  intro v _
  simp only [Function.comp, pairQ, M4.ofFn_toQ, V4.ofFn_toQ, vertQ_toRat, cvecQ_toRat]

theorem root0_toQ : root0.toQ = ⟨0, 0, 0⟩ := by simp [root0, V3.toQ]
theorem root1_toQ : root1.toQ = ⟨1, 1, 1⟩ := by simp [root1, V3.toQ]

theorem facetK_eq (f : Fin 8) : facetK f = P7Chk.facetK f := rfl
theorem facetS_eq (f : Fin 8) : facetS f = P7Chk.facetS f := rfl

theorem certOKP_of_K (βK DK ηK : KQ) (tsK : Fin 8 → CTreeP)
    (h : ∀ f, treeOKP (vertListP βK DK) ηK (mkFacet (facetK f) (facetS f)) root0 root1 (tsK f) = true) :
    P7Chk.certOKP βK.toRat DK.toRat ηK.toRat (fun f => (tsK f).toQ) = true := by
  unfold P7Chk.certOKP
  simp only [List.all_eq_true]
  intro f _
  have := h f
  rw [treeOKP_eq, vertList_toQ, mkFacet_toQ, root0_toQ, root1_toQ] at this
  exact this

end Kern.P7
