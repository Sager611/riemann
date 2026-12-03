import KQBridge
import KT4Core
import L7T4a

/-! # KT4Bridge (agent kern): the KQ mirror of lean6's T4Chk computes the same values

Every function of KT4Core equals the corresponding T4Chk function after decoding (KQ.toRat, toQ).
Main result: treeOK_eq, so a kernel evaluation of Kern.T4.treeOK proves T4Chk.treeOK on the decoded tree. -/

namespace Kern.T4
open Kern

/-! ## Decoding -/

def V3.toQ (c : V3) : T4Chk.V3 := ⟨c.x0.toRat, c.x1.toRat, c.x2.toRat⟩
def U4.toQ (u : U4) : T4Chk.U4 := ⟨u.x0.toRat, u.x1.toRat, u.x2.toRat, u.x3.toRat⟩
def Dir.toQ (δ : Dir) : T4Chk.Dir := ⟨δ.d0.toRat, δ.d1.toRat, δ.d2.toRat, δ.dz.toRat⟩
def M3.toQ (M : M3) : T4Chk.M3 := ⟨M.a00.toRat, M.a01.toRat, M.a02.toRat, M.a11.toRat, M.a12.toRat, M.a22.toRat⟩
def Cand.toQ (a : Cand) : T4Chk.Cand :=
  ⟨a.t0.toRat, a.t1.toRat, a.t2.toRat, a.t3.toRat, a.t4.toRat, a.f0.toRat, a.k0.toRat, a.f1.toRat, a.k1.toRat,
    a.f2.toRat, a.k2.toRat, a.ft.toRat, a.kt.toRat, a.fb.toRat, a.kb.toRat⟩
def TMat.toQ (T : TMat) : T4Chk.TMat := ⟨T.t00.toRat, T.t01.toRat, T.t02.toRat, T.t11.toRat, T.t12.toRat, T.t22.toRat⟩
def CTree.toQ : CTree → T4Chk.CTree
  | .leaf a b => .leaf a.toQ b.toQ
  | .node ax l r => .node ax l.toQ r.toQ

@[simp] theorem V3.toQ_x0 (c : V3) : c.toQ.x0 = c.x0.toRat := rfl
@[simp] theorem V3.toQ_x1 (c : V3) : c.toQ.x1 = c.x1.toRat := rfl
@[simp] theorem V3.toQ_x2 (c : V3) : c.toQ.x2 = c.x2.toRat := rfl
@[simp] theorem U4.toQ_x0 (u : U4) : u.toQ.x0 = u.x0.toRat := rfl
@[simp] theorem U4.toQ_x1 (u : U4) : u.toQ.x1 = u.x1.toRat := rfl
@[simp] theorem U4.toQ_x2 (u : U4) : u.toQ.x2 = u.x2.toRat := rfl
@[simp] theorem U4.toQ_x3 (u : U4) : u.toQ.x3 = u.x3.toRat := rfl
@[simp] theorem Dir.toQ_d0 (δ : Dir) : δ.toQ.d0 = δ.d0.toRat := rfl
@[simp] theorem Dir.toQ_d1 (δ : Dir) : δ.toQ.d1 = δ.d1.toRat := rfl
@[simp] theorem Dir.toQ_d2 (δ : Dir) : δ.toQ.d2 = δ.d2.toRat := rfl
@[simp] theorem Dir.toQ_dz (δ : Dir) : δ.toQ.dz = δ.dz.toRat := rfl
@[simp] theorem M3.toQ_a00 (M : M3) : M.toQ.a00 = M.a00.toRat := rfl
@[simp] theorem M3.toQ_a01 (M : M3) : M.toQ.a01 = M.a01.toRat := rfl
@[simp] theorem M3.toQ_a02 (M : M3) : M.toQ.a02 = M.a02.toRat := rfl
@[simp] theorem M3.toQ_a11 (M : M3) : M.toQ.a11 = M.a11.toRat := rfl
@[simp] theorem M3.toQ_a12 (M : M3) : M.toQ.a12 = M.a12.toRat := rfl
@[simp] theorem M3.toQ_a22 (M : M3) : M.toQ.a22 = M.a22.toRat := rfl
@[simp] theorem Cand.toQ_t0 (a : Cand) : a.toQ.t0 = a.t0.toRat := rfl
@[simp] theorem Cand.toQ_t1 (a : Cand) : a.toQ.t1 = a.t1.toRat := rfl
@[simp] theorem Cand.toQ_t2 (a : Cand) : a.toQ.t2 = a.t2.toRat := rfl
@[simp] theorem Cand.toQ_t3 (a : Cand) : a.toQ.t3 = a.t3.toRat := rfl
@[simp] theorem Cand.toQ_t4 (a : Cand) : a.toQ.t4 = a.t4.toRat := rfl
@[simp] theorem Cand.toQ_f0 (a : Cand) : a.toQ.f0 = a.f0.toRat := rfl
@[simp] theorem Cand.toQ_k0 (a : Cand) : a.toQ.k0 = a.k0.toRat := rfl
@[simp] theorem Cand.toQ_f1 (a : Cand) : a.toQ.f1 = a.f1.toRat := rfl
@[simp] theorem Cand.toQ_k1 (a : Cand) : a.toQ.k1 = a.k1.toRat := rfl
@[simp] theorem Cand.toQ_f2 (a : Cand) : a.toQ.f2 = a.f2.toRat := rfl
@[simp] theorem Cand.toQ_k2 (a : Cand) : a.toQ.k2 = a.k2.toRat := rfl
@[simp] theorem Cand.toQ_ft (a : Cand) : a.toQ.ft = a.ft.toRat := rfl
@[simp] theorem Cand.toQ_kt (a : Cand) : a.toQ.kt = a.kt.toRat := rfl
@[simp] theorem Cand.toQ_fb (a : Cand) : a.toQ.fb = a.fb.toRat := rfl
@[simp] theorem Cand.toQ_kb (a : Cand) : a.toQ.kb = a.kb.toRat := rfl
@[simp] theorem TMat.toQ_t00 (T : TMat) : T.toQ.t00 = T.t00.toRat := rfl
@[simp] theorem TMat.toQ_t01 (T : TMat) : T.toQ.t01 = T.t01.toRat := rfl
@[simp] theorem TMat.toQ_t02 (T : TMat) : T.toQ.t02 = T.t02.toRat := rfl
@[simp] theorem TMat.toQ_t11 (T : TMat) : T.toQ.t11 = T.t11.toRat := rfl
@[simp] theorem TMat.toQ_t12 (T : TMat) : T.toQ.t12 = T.t12.toRat := rfl
@[simp] theorem TMat.toQ_t22 (T : TMat) : T.toQ.t22 = T.t22.toRat := rfl

@[simp] theorem two_toRat : two.toRat = 2 := by simp [two]
@[simp] theorem four_toRat : four.toRat = 4 := by simp [four]

/-! ## Arithmetic pieces -/

theorem Dir.neg_toQ (δ : Dir) : (Dir.neg δ).toQ = T4Chk.Dir.neg δ.toQ := by
  simp [Dir.neg, Dir.toQ, T4Chk.Dir.neg]

theorem qfQ_toRat (M : M3) (x y : Dir) : (qfQ M x y).toRat = T4Chk.qfQ M.toQ x.toQ y.toQ := by
  simp [qfQ, T4Chk.qfQ]

theorem GbQ_toRat (M : M3) (r zt zb : KQ) (a : Cand) (δ : Dir) :
    (GbQ M r zt zb a δ).toRat = T4Chk.GbQ M.toQ r.toRat zt.toRat zb.toRat a.toQ δ.toQ := by
  simp only [GbQ, T4Chk.GbQ, KQ.toRat_add, KQ.toRat_sub, KQ.toRat_mul, KQ.toRat_div, qfQ_toRat, two_toRat,
    four_toRat, KQ.toRat_one, KQ.toRat_zero]
  simp [Dir.toQ, T4Chk.qfQ]
  ring

theorem candOK_eq (cyl : Bool) (a : Cand) : candOK cyl a = T4Chk.candOK cyl a.toQ := by
  simp only [candOK, T4Chk.candOK, KQ.le_eq, KQ.lt_eq, KQ.eq_eq, KQ.toRat_add, KQ.toRat_mul, KQ.toRat_zero,
    KQ.toRat_one, two_toRat, Cand.toQ_t0, Cand.toQ_t1, Cand.toQ_t2, Cand.toQ_t3, Cand.toQ_t4, Cand.toQ_f0,
    Cand.toQ_k0, Cand.toQ_f1, Cand.toQ_k1, Cand.toQ_f2, Cand.toQ_k2, Cand.toQ_ft, Cand.toQ_kt, Cand.toQ_fb,
    Cand.toQ_kb]
  rfl

theorem ruleOK_eq (a : Cand) (δ : Dir) : ruleOK a δ = T4Chk.ruleOK a.toQ δ.toQ := by
  simp only [ruleOK, T4Chk.ruleOK, KQ.le_eq, KQ.toRat_add, KQ.toRat_sub, KQ.toRat_mul, KQ.toRat_zero,
    Cand.toQ_f0, Cand.toQ_k0, Cand.toQ_f1, Cand.toQ_k1, Cand.toQ_f2, Cand.toQ_k2, Cand.toQ_ft, Cand.toQ_kt,
    Cand.toQ_fb, Cand.toQ_kb, Dir.toQ_d0, Dir.toQ_d1, Dir.toQ_d2, Dir.toQ_dz]
  rfl

theorem pa6_eq : pa6 = T4Red.pa6 := by
  funext i
  fin_cases i <;> rfl

theorem pb6_eq : pb6 = T4Red.pb6 := by
  funext i
  fin_cases i <;> rfl

theorem qv4Q_toRat (D : KQ) (v : Fin 7) (a b : Fin 4) : (qv4Q D v a b).toRat = T4Chk.qv4Q D.toRat v a b := by
  unfold qv4Q T4Chk.qv4Q
  rw [pa6_eq, pb6_eq]
  split_ifs <;> simp

theorem gram3Q_toRat (q : Fin 4 → Fin 4 → KQ) (j k : Fin 3) :
    (gram3Q q j k).toRat = T4Chk.gram3Q (fun a b => (q a b).toRat) j k := by
  unfold gram3Q T4Chk.gram3Q
  split_ifs <;> simp

theorem vert3Q_toRat (D : KQ) (v : Fin 7) (j k : Fin 3) : (vert3Q D v j k).toRat = T4Chk.vert3Q D.toRat v j k := by
  simp only [vert3Q, T4Chk.vert3Q, gram3Q_toRat, qv4Q_toRat]

theorem M3_ofFn_vert3Q_toQ (D : KQ) (v : Fin 7) :
    (M3.ofFn (vert3Q D v)).toQ = T4Chk.M3.ofFn (T4Chk.vert3Q D.toRat v) := by
  simp [M3.ofFn, T4Chk.M3.ofFn, M3.toQ, vert3Q_toRat]

theorem rvQ_toRat (D : KQ) (v : Fin 7) : (rvQ D v).toRat = T4Chk.rvQ D.toRat v := by
  unfold rvQ T4Chk.rvQ
  split_ifs <;> simp <;> norm_num

theorem ztQ_toRat (cyl : Bool) (C : KQ) : (ztQ cyl C).toRat = T4Chk.ztQ cyl C.toRat := by
  cases cyl <;> simp [ztQ, T4Chk.ztQ] <;> norm_num

theorem zbQ_toRat (cyl : Bool) (C : KQ) : (zbQ cyl C).toRat = T4Chk.zbQ cyl C.toRat := by
  cases cyl <;> simp [zbQ, T4Chk.zbQ]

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

theorem sqrtUp_toRat (N : KQ) : (sqrtUp N).toRat = T4Chk.sqrtUp N.toRat := by
  have hD : 0 < Nat.shiftLeft N.q N.e := by rw [nat_shiftLeft]; exact Nat.mul_pos N.hq (Nat.two_pow_pos _)
  have key : Nat.div (Nat.add (Nat.mul (Nat.sub N.p N.n) (Nat.pow 4 64)) (Nat.sub (Nat.shiftLeft N.q N.e) 1))
      (Nat.shiftLeft N.q N.e) = (⌈N.toRat * 4 ^ 64⌉).toNat := by
    by_cases hpn : N.n ≤ N.p
    · have e : N.toRat * 4 ^ 64 = (((N.p - N.n) * 4 ^ 64 : ℕ) : ℚ) / ((Nat.shiftLeft N.q N.e : ℕ) : ℚ) := by
        rw [nat_shiftLeft, KQ.toRat]
        push_cast [hpn]
        ring
      rw [e, ceil_nat_div _ _ hD]
      rfl
    · have hle : N.toRat * 4 ^ 64 ≤ 0 := by
        have : (N.p : ℚ) - N.n ≤ 0 := by
          have : (N.p : ℚ) < N.n := by exact_mod_cast (Nat.lt_of_not_le hpn)
          linarith
        have := N.den_pos
        rw [KQ.toRat]
        have : ((N.p : ℚ) - N.n) / (2 ^ N.e * N.q) ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) this.le
        nlinarith
      have h0 : (⌈N.toRat * 4 ^ 64⌉).toNat = 0 := by
        apply Int.toNat_of_nonpos
        exact Int.ceil_le.mpr (by simpa using hle)
      rw [h0]
      change ((N.p - N.n) * 4 ^ 64 + (Nat.shiftLeft N.q N.e - 1)) / Nat.shiftLeft N.q N.e = 0
      rw [Nat.sub_eq_zero_of_le (Nat.le_of_not_le hpn), Nat.zero_mul, Nat.zero_add]
      exact Nat.div_eq_of_lt (Nat.sub_lt hD Nat.one_pos)
  simp only [sqrtUp, T4Chk.sqrtUp, KQ.toRat, isqrt_eq, key]
  push_cast
  ring

/-! ## Boxes and directions -/

theorem cs0_toRat (i : Fin 8) : (cs0 i).toRat = T4Chk.cs0 i := by
  fin_cases i <;> simp [cs0, T4Chk.cs0]
theorem cs1_toRat (i : Fin 8) : (cs1 i).toRat = T4Chk.cs1 i := by
  fin_cases i <;> simp [cs1, T4Chk.cs1]
theorem cs2_toRat (i : Fin 8) : (cs2 i).toRat = T4Chk.cs2 i := by
  fin_cases i <;> simp [cs2, T4Chk.cs2]

theorem corner_toQ (c σ : V3) (i : Fin 8) : (corner c σ i).toQ = T4Chk.corner c.toQ σ.toQ i := by
  simp [corner, T4Chk.corner, V3.toQ, cs0_toRat, cs1_toRat, cs2_toRat]

theorem insQ_toQ (k : Fin 4) (s : KQ) (c : V3) : (insQ k s c).toQ = T4Chk.insQ k s.toRat c.toQ := by
  fin_cases k <;> rfl

theorem cL_toQ (ax : Fin 3) (c σ : V3) : (cL ax c σ).toQ = T4Chk.cL ax c.toQ σ.toQ := by
  fin_cases ax <;> simp [cL, T4Chk.cL, V3.toQ]
theorem cR_toQ (ax : Fin 3) (c σ : V3) : (cR ax c σ).toQ = T4Chk.cR ax c.toQ σ.toQ := by
  fin_cases ax <;> simp [cR, T4Chk.cR, V3.toQ]
theorem sH_toQ (ax : Fin 3) (σ : V3) : (sH ax σ).toQ = T4Chk.sH ax σ.toQ := by
  fin_cases ax <;> simp [sH, T4Chk.sH, V3.toQ]

theorem facetS_toRat (f : Fin 8) : (facetS f).toRat = T4Chk.facetS f := by
  unfold facetS T4Chk.facetS
  split_ifs <;> simp

theorem facetK_eq (f : Fin 8) : facetK f = T4Chk.facetK f := rfl

theorem TQ_toQ (T : TMat) (u : U4) : (TQ T u).toQ = T4Chk.TQ T.toQ u.toQ := by
  simp [TQ, T4Chk.TQ, Dir.toQ]

/-! ## Leaves and trees -/

theorem leafVal_toRat (M : M3) (r zt zb : KQ) (a b : Cand) (δ0 δ : Dir) :
    (leafVal M r zt zb a b δ0 δ).toRat
      = T4Chk.leafVal M.toQ r.toRat zt.toRat zb.toRat a.toQ b.toQ δ0.toQ δ.toQ := by
  simp only [leafVal, T4Chk.leafVal, KQ.toRat_add, KQ.toRat_sub, KQ.toRat_mul, KQ.toRat_div, GbQ_toRat,
    qfQ_toRat, sqrtUp_toRat, Dir.neg_toQ, Dir.toQ_dz]

theorem leafOK_eq (T : TMat) (D : KQ) (cyl : Bool) (zt zb : KQ) (k : Fin 4) (s : KQ) (c σ : V3) (a b : Cand) :
    leafOK T D cyl zt zb k s c σ a b
      = T4Chk.leafOK T.toQ D.toRat cyl zt.toRat zb.toRat k s.toRat c.toQ σ.toQ a.toQ b.toQ := by
  simp only [leafOK, T4Chk.leafOK, candOK_eq, ruleOK_eq, KQ.lt_eq, leafVal_toRat, TQ_toQ, insQ_toQ, corner_toQ,
    Dir.neg_toQ, M3_ofFn_vert3Q_toQ, rvQ_toRat, KQ.toRat_zero]

theorem treeOK_eq (T : TMat) (D : KQ) (cyl : Bool) (zt zb : KQ) (k : Fin 4) (s : KQ) :
    ∀ (t : CTree) (c σ : V3), treeOK T D cyl zt zb k s c σ t
      = T4Chk.treeOK T.toQ D.toRat cyl zt.toRat zb.toRat k s.toRat c.toQ σ.toQ t.toQ
  | .leaf a b, c, σ => by simp only [treeOK, T4Chk.treeOK, CTree.toQ, leafOK_eq]
  | .node ax l r, c, σ => by
      simp only [treeOK, T4Chk.treeOK, CTree.toQ, treeOK_eq T D cyl zt zb k s l, treeOK_eq T D cyl zt zb k s r,
        cL_toQ, cR_toQ, sH_toQ]

theorem root0_toQ : root0.toQ = ⟨0, 0, 0⟩ := by simp [root0, V3.toQ]
theorem root1_toQ : root1.toQ = ⟨1, 1, 1⟩ := by simp [root1, V3.toQ]

/-- **certOK from the kernel-checked mirror**: if every K-tree passes, T4Chk.certOK holds on the decoded data. -/
theorem certOK_of_K (TK : TMat) (DK CK : KQ) (tsK : Bool → Fin 8 → CTree)
    (h : ∀ cyl f, treeOK TK DK cyl (ztQ cyl CK) (zbQ cyl CK) (facetK f) (facetS f) root0 root1 (tsK cyl f) = true) :
    T4Chk.certOK TK.toQ DK.toRat CK.toRat (fun cyl f => (tsK cyl f).toQ) = true := by
  unfold T4Chk.certOK
  simp only [List.all_eq_true]
  intro cyl _ f _
  have := h cyl f
  rw [treeOK_eq, ztQ_toRat, zbQ_toRat, facetS_toRat, root0_toQ, root1_toQ] at this
  exact this

end Kern.T4
