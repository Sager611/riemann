-- WIP (agent kern, paused 2026-12-03 by review 0012): does not compile yet (errors in certVal_toRat,
-- certVal1_toRat); see ../KERNEL_PILOT.md section 6.
import KQBridge
import KDRCore
import L7DRChk

/-! # KDRBridge (agent kern): the KQ mirror of lean7's DR5TREE checker computes the same values

Every KDRCore function equals the corresponding DRC (L7DRChk) / L7B function after decoding (toRat, toAV, toQ).
Main result: treeFileOK_of_K. -/

namespace Kern.DR
open Kern

/-! ## Arrays (DRC.AV) -/

theorem AV_g_ofFn {n : ℕ} (f : Fin n → ℚ) (i : ℕ) (h : i < n) : (DRC.AV.ofFn f).g i = f ⟨i, h⟩ := by
  simp [DRC.AV.g, DRC.AV.ofFn, Array.getD_eq_getD_getElem?, h]

@[simp] theorem mk4_v4 (f : Fin 4 → ℚ) (j : Fin 4) : (DRC.mk4 f).v4 j = f j := by
  simp only [DRC.mk4, DRC.AV.v4]
  rw [AV_g_ofFn f j.val j.isLt]

@[simp] theorem mk11_v11 (f : Fin 11 → ℚ) (k : Fin 11) : (DRC.mk11 f).v11 k = f k := by
  simp only [DRC.mk11, DRC.AV.v11]
  rw [AV_g_ofFn f k.val k.isLt]

@[simp] theorem mk44_m44 (f : Fin 4 → Fin 4 → ℚ) (j l : Fin 4) : (DRC.mk44 f).m44 j l = f j l := by
  simp only [DRC.mk44, DRC.AV.m44]
  rw [AV_g_ofFn _ _ (by omega)]
  congr 1 <;> ext <;> simp <;> omega

@[simp] theorem mkE_e (f : Fin 11 → Fin 4 → Fin 4 → ℚ) (k : Fin 11) (j l : Fin 4) : (DRC.mkE f).e k j l = f k j l := by
  simp only [DRC.mkE, DRC.AV.e]
  rw [AV_g_ofFn _ _ (by omega)]
  congr 1 <;> ext <;> simp <;> omega

@[simp] theorem mkC_c (f : Fin 11 → Fin 4 → ℚ) (k : Fin 11) (j : Fin 4) : (DRC.mkC f).c k j = f k j := by
  simp only [DRC.mkC, DRC.AV.c]
  rw [AV_g_ofFn _ _ (by omega)]
  congr 1 <;> ext <;> simp <;> omega

/-! ## Decoding -/

def V4.toAV (v : V4) : DRC.AV := DRC.mk4 fun j => (v.get j).toRat
def V11.toAV (v : V11) : DRC.AV := DRC.mk11 fun k => (v.get k).toRat
def M44.toAV (M : M44) : DRC.AV := DRC.mk44 fun j l => (M.get j l).toRat
def E11.toAV (E : E11) : DRC.AV := DRC.mkE fun k j l => ((E.get k).get j l).toRat
def C11.toAV (C : C11) : DRC.AV := DRC.mkC fun k j => ((C.get k).get j).toRat

@[simp] theorem V4.toAV_v4 (v : V4) (j : Fin 4) : v.toAV.v4 j = (v.get j).toRat := by simp [V4.toAV]
@[simp] theorem V11.toAV_v11 (v : V11) (k : Fin 11) : v.toAV.v11 k = (v.get k).toRat := by simp [V11.toAV]
@[simp] theorem M44.toAV_m44 (M : M44) (j l : Fin 4) : M.toAV.m44 j l = (M.get j l).toRat := by simp [M44.toAV]
@[simp] theorem E11.toAV_e (E : E11) (k : Fin 11) (j l : Fin 4) : E.toAV.e k j l = ((E.get k).get j l).toRat := by
  simp [E11.toAV]
@[simp] theorem C11.toAV_c (C : C11) (k : Fin 11) (j : Fin 4) : C.toAV.c k j = ((C.get k).get j).toRat := by
  simp [C11.toAV]

@[simp] theorem V4.get0 (v : V4) : v.get 0 = v.x0 := rfl
@[simp] theorem V4.get1 (v : V4) : v.get 1 = v.x1 := rfl
@[simp] theorem V4.get2 (v : V4) : v.get 2 = v.x2 := rfl
@[simp] theorem V4.get3 (v : V4) : v.get 3 = v.x3 := rfl

theorem V4.toAV_ofFn (f : Fin 4 → KQ) : (V4.ofFn f).toAV = DRC.mk4 fun j => (f j).toRat := by
  simp only [V4.toAV]
  congr 1
  funext j
  fin_cases j <;> rfl
theorem V11.toAV_ofFn (f : Fin 11 → KQ) : (V11.ofFn f).toAV = DRC.mk11 fun k => (f k).toRat := by
  simp only [V11.toAV]
  congr 1
  funext k
  fin_cases k <;> rfl
theorem M44.toAV_ofFn (f : Fin 4 → Fin 4 → KQ) : (M44.ofFn f).toAV = DRC.mk44 fun j l => (f j l).toRat := by
  simp only [M44.toAV]
  congr 1
  funext j l
  fin_cases j <;> fin_cases l <;> rfl
theorem E11.toAV_ofFn (f : Fin 11 → Fin 4 → Fin 4 → KQ) :
    (E11.ofFn f).toAV = DRC.mkE fun k j l => (f k j l).toRat := by
  simp only [E11.toAV]
  congr 1
  funext k j l
  fin_cases k <;> fin_cases j <;> fin_cases l <;> rfl
theorem C11.toAV_ofFn (f : Fin 11 → Fin 4 → KQ) : (C11.ofFn f).toAV = DRC.mkC fun k j => (f k j).toRat := by
  simp only [C11.toAV]
  congr 1
  funext k j
  fin_cases k <;> fin_cases j <;> rfl

@[simp] theorem two_toRat : two.toRat = 2 := by simp [two]
@[simp] theorem four_toRat : four.toRat = 4 := by simp [four]

/-! ## Scalars -/

theorem qmax_toRat (a b : KQ) : (qmax a b).toRat = DRC.qmax a.toRat b.toRat := by
  unfold qmax DRC.qmax
  rw [KQ.le_eq]
  by_cases h : a.toRat ≤ b.toRat <;> simp [h]
theorem qmin_toRat (a b : KQ) : (qmin a b).toRat = DRC.qmin a.toRat b.toRat := by
  unfold qmin DRC.qmin
  rw [KQ.le_eq]
  by_cases h : a.toRat ≤ b.toRat <;> simp [h]
theorem qabs_toRat (a : KQ) : (qabs a).toRat = DRC.qabs a.toRat := by
  unfold qabs DRC.qabs
  rw [KQ.lt_eq]
  by_cases h : a.toRat < 0 <;> simp [h]

theorem sum11_toRat (f : Fin 11 → KQ) : (sum11 f).toRat = DRC.sum11 (fun k => (f k).toRat) := by
  simp only [sum11, DRC.sum11, KQ.toRat_add, KQ.toRat_zero, List.finRange_succ, List.map_cons, List.sum_cons,
    List.finRange_zero, List.map_nil, List.sum_nil]
  simp [Fin.succ]
  all_goals ring_nf

theorem sumL_toRat (l : List KQ) : (sumL l).toRat = (l.map KQ.toRat).sum := by
  induction l with
  | nil => simp [sumL]
  | cons a t ih => simp [sumL, ih]

theorem qf4_toRat (M : M44) (x y : V4) : (qf4 M x y).toRat = DRC.qf4 M.toAV x.toAV y.toAV := by
  simp only [qf4, DRC.qf4, KQ.toRat_add, KQ.toRat_mul, M44.toAV_m44, V4.toAV_v4]
  rfl

theorem qfE_toRat (E : E11) (k : Fin 11) (x y : V4) : (qfE E k x y).toRat = DRC.qfE E.toAV k x.toAV y.toAV := by
  simp only [qfE, qf4, DRC.qfE, KQ.toRat_add, KQ.toRat_mul, E11.toAV_e, V4.toAV_v4, M44.get]
  rfl

/-! ## Configuration data -/

theorem pA_eq : pA = DRC.pA := by funext i; fin_cases i <;> rfl
theorem pB_eq : pB = DRC.pB := by funext i; fin_cases i <;> rfl
theorem pIdx_eq : pIdx = DRC.pIdx := by funext a b; fin_cases a <;> fin_cases b <;> rfl
theorem cellPerm_eq : cellPerm = DRC.cellPerm := by funext i t; fin_cases i <;> fin_cases t <;> rfl

theorem Egram_toRat (i : Fin 5) (s : Fin 10 → KQ) (j l : Fin 4) :
    (Egram i s j l).toRat = DRC.Egram i (fun k => (s k).toRat) j l := by
  unfold Egram DRC.Egram
  rw [cellPerm_eq, pIdx_eq]
  split_ifs <;> simp

theorem unitS_toRat (k : Fin 11) (k' : Fin 10) : (unitS k k').toRat = DRC.unitS k k' := by
  unfold unitS DRC.unitS
  split_ifs <;> simp

theorem Ez_toRat (i : Fin 5) (j l : Fin 4) : (Ez i j l).toRat = DRC.Ez i j l := by
  simp only [Ez, DRC.Ez, Egram_toRat, KQ.toRat_zero]

theorem Ey_toRat (i : Fin 5) (k : Fin 11) (j l : Fin 4) : (Ey i k j l).toRat = DRC.Ey i k j l := by
  simp only [Ey, DRC.Ey, KQ.toRat_sub, Egram_toRat, KQ.toRat_zero, unitS_toRat]

theorem Dm_toRat (a : Fin 5) (k : Fin 11) : (Dm a k).toRat = DRC.Dm a k := by
  unfold Dm DRC.Dm
  rw [pA_eq, pB_eq]
  split_ifs <;> simp

def V5.toFn (v : V5) : Fin 5 → ℚ := fun a => (v.get a).toRat

theorem W0_toRat (rule : V5) (a : Fin 5) : (W0 rule a).toRat = DRC.W0 rule.toFn a := by
  unfold W0 DRC.W0
  split_ifs <;> simp [V5.toFn, V5.get]

theorem Wm_toRat (rule : V5) (a : Fin 5) (k : Fin 11) : (Wm rule a k).toRat = DRC.Wm rule.toFn a k := by
  unfold Wm DRC.Wm
  split_ifs <;> simp [V5.toFn, V5.get, Dm_toRat]

theorem c0v_toRat (rule : V5) (i : Fin 5) (j : Fin 4) : (c0v rule i j).toRat = DRC.c0v rule.toFn i j := by
  simp only [c0v, DRC.c0v, KQ.toRat_div, KQ.toRat_sub, W0_toRat, two_toRat, cellPerm_eq]

theorem cyv_toRat (rule : V5) (i : Fin 5) (k : Fin 11) (j : Fin 4) :
    (cyv rule i k j).toRat = DRC.cyv rule.toFn i k j := by
  simp only [cyv, DRC.cyv, KQ.toRat_div, KQ.toRat_sub, Wm_toRat, two_toRat, cellPerm_eq]

/-! ## Certificate data -/

def Mlt.toQ (m : Mlt) : DRC.Mlt :=
  ⟨m.n0.toRat, m.n1.toRat, m.n2.toRat, m.n3.toRat, m.h0.toRat, m.h1.toRat, m.h2.toRat, m.h3.toRat, m.t.toRat⟩
def entQ (ent : List (ℕ × KQ)) : List (ℕ × ℚ) := ent.map fun p => (p.1, p.2.toRat)
def PCert.toQ (pc : PCert) : DRC.PCert := ⟨pc.z, entQ pc.ent⟩
def Cnr.toQ (cn : Cnr) : DRC.Cnr := ⟨cn.mp.toQ, cn.mm.toQ, cn.r0.toRat, cn.r1.toRat, cn.K, cn.pcs.map PCert.toQ⟩
def DTree.toQ : DTree → DRC.DTree
  | .leaf cs => .leaf (cs.map Cnr.toQ)
  | .node ax l r => .node ax l.toQ r.toQ
def Row.toQ (r : Row) : DRC.Row := ⟨r.R.toAV, r.H.toRat⟩

theorem Mlt.T_toRat (m : Mlt) : m.T.toRat = DRC.Mlt.T m.toQ := by
  simp only [Mlt.T, DRC.Mlt.T, Mlt.toQ, KQ.toRat_add]

theorem Mlt.ok_eq (m : Mlt) : m.ok = DRC.Mlt.ok m.toQ := by
  simp only [Mlt.ok, DRC.Mlt.ok, KQ.le_eq, KQ.lt_eq, KQ.toRat_zero, Mlt.T_toRat]
  rfl

theorem entPos_eq (ent : List (ℕ × KQ)) : entPos ent = DRC.entPos (entQ ent) := by
  simp only [entPos, DRC.entPos, entQ, List.all_map, Function.comp_def, KQ.lt_eq, KQ.toRat_zero]
  rfl

theorem eVec_toAV (rowAt : ℕ → Row) (rowAtQ : ℕ → DRC.Row) (hrow : ∀ n, rowAtQ n = (rowAt n).toQ) (c : V11)
    (ent : List (ℕ × KQ)) : (eVec rowAt c ent).toAV = DRC.eVec rowAtQ c.toAV (entQ ent) := by
  simp only [eVec, DRC.eVec, V11.toAV_ofFn, KQ.toRat_sub, sumL_toRat, List.map_map, entQ, V11.toAV_v11, hrow,
    Row.toQ]
  congr 1
  funext k
  congr 1
  congr 1
  apply List.map_congr_left
  intro p _
  simp [Function.comp, V11.toAV_v11]

theorem certVal_toRat (rowAt : ℕ → Row) (rowAtQ : ℕ → DRC.Row) (hrow : ∀ n, rowAtQ n = (rowAt n).toQ)
    (c0 : KQ) (c : V11) (ent : List (ℕ × KQ)) (lo hi : V11) :
    (certVal rowAt c0 c ent lo hi).toRat = DRC.certVal rowAtQ c0.toRat c.toAV (entQ ent) lo.toAV hi.toAV := by
  simp only [certVal, DRC.certVal, KQ.toRat_add, sumL_toRat, sum11_toRat, qmax_toRat, KQ.toRat_mul,
    ← eVec_toAV rowAt rowAtQ hrow c ent, V11.toAV_v11, List.map_map, entQ, hrow, Row.toQ]
  congr 2
  apply List.map_congr_left
  intro p _
  simp [Function.comp]

theorem zero11_toAV : zero11.toAV = DRC.mk11 fun _ => 0 := by
  simp only [zero11, V11.toAV_ofFn, KQ.toRat_zero]

theorem certVal1_toRat (rowAt : ℕ → Row) (rowAtQ : ℕ → DRC.Row) (hrow : ∀ n, rowAtQ n = (rowAt n).toQ)
    (ent : List (ℕ × KQ)) (lo hi : V11) :
    (certVal1 rowAt ent lo hi).toRat = DRC.certVal1 rowAtQ (entQ ent) lo.toAV hi.toAV := by
  simp only [certVal1, DRC.certVal1, KQ.toRat_add, certVal_toRat rowAt rowAtQ hrow, KQ.toRat_zero, zero11_toAV,
    qmax_toRat, KQ.toRat_negNat, sumL_toRat, List.map_map, entQ]
  congr 3
  simp [Function.comp_def]

end Kern.DR
