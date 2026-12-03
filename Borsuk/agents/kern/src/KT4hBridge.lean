import KT4Bridge
import L7T4hChk

/-! # KT4hBridge (agent kern): the KQ mirror of lean7's T4HC (T4h' checker) computes the same values -/

namespace Kern.T4
open Kern

theorem GbhQ_toRat (M : M3) (ρ h zt zb : KQ) (a : Cand) (δ : Dir) :
    (GbhQ M ρ h zt zb a δ).toRat = T4HC.GbhQ M.toQ ρ.toRat h.toRat zt.toRat zb.toRat a.toQ δ.toQ := by
  simp only [GbhQ, T4HC.GbhQ, KQ.toRat_add, KQ.toRat_sub, KQ.toRat_mul, KQ.toRat_div, qfQ_toRat, two_toRat,
    four_toRat, KQ.toRat_one, KQ.toRat_zero]
  simp [Dir.toQ, T4Chk.qfQ]
  ring

theorem rhsQ_toRat (M : M3) (n : KQ) (δ0 δ : Dir) :
    (rhsQ M n δ0 δ).toRat = T4HC.rhsQ M.toQ n.toRat δ0.toQ δ.toQ := by
  simp only [rhsQ, T4HC.rhsQ, KQ.toRat_add, KQ.toRat_mul, KQ.toRat_div, qfQ_toRat, Dir.toQ_dz]

theorem nQ_toRat (M : M3) (δ0 : Dir) : (nQ M δ0).toRat = T4HC.nQ M.toQ δ0.toQ := by
  simp only [nQ, T4HC.nQ, sqrtUp_toRat, KQ.toRat_add, KQ.toRat_mul, qfQ_toRat, Dir.toQ_dz]

theorem cornerOK_eq (M : M3) (ρ h₀ h₁ zt zb n : KQ) (a b : Cand) (δ0 δ : Dir) :
    cornerOK M ρ h₀ h₁ zt zb n a b δ0 δ
      = T4HC.cornerOK M.toQ ρ.toRat h₀.toRat h₁.toRat zt.toRat zb.toRat n.toRat a.toQ b.toQ δ0.toQ δ.toQ := by
  simp only [cornerOK, T4HC.cornerOK, KQ.lt_eq, KQ.toRat_add, GbhQ_toRat, rhsQ_toRat, Dir.neg_toQ]
  all_goals rfl

theorem leafOKh_eq (T : TMat) (D h₀ h₁ : KQ) (cyl : Bool) (zt zb : KQ) (k : Fin 4) (s : KQ) (c σ : V3)
    (a b : Cand) :
    leafOKh T D h₀ h₁ cyl zt zb k s c σ a b
      = T4HC.leafOKh T.toQ D.toRat h₀.toRat h₁.toRat cyl zt.toRat zb.toRat k s.toRat c.toQ σ.toQ a.toQ b.toQ := by
  simp only [leafOKh, T4HC.leafOKh, candOK_eq, ruleOK_eq, cornerOK_eq, nQ_toRat, TQ_toQ, insQ_toQ, corner_toQ,
    Dir.neg_toQ, M3_ofFn_vert3Q_toQ, rvQ_toRat]

theorem treeOKh_eq (T : TMat) (D h₀ h₁ : KQ) (cyl : Bool) (zt zb : KQ) (k : Fin 4) (s : KQ) :
    ∀ (t : CTree) (c σ : V3), treeOKh T D h₀ h₁ cyl zt zb k s c σ t
      = T4HC.treeOKh T.toQ D.toRat h₀.toRat h₁.toRat cyl zt.toRat zb.toRat k s.toRat c.toQ σ.toQ t.toQ
  | .leaf a b, c, σ => by simp only [treeOKh, T4HC.treeOKh, CTree.toQ, leafOKh_eq]
  | .node ax l r, c, σ => by
      simp only [treeOKh, T4HC.treeOKh, CTree.toQ, treeOKh_eq T D h₀ h₁ cyl zt zb k s l,
        treeOKh_eq T D h₀ h₁ cyl zt zb k s r, cL_toQ, cR_toQ, sH_toQ]

/-- **certOKh from the kernel-checked mirror.** -/
theorem certOKh_of_K (TK : TMat) (DK h0K h1K CK : KQ) (tsK : Bool → Fin 8 → CTree)
    (h : ∀ cyl f, treeOKh TK DK h0K h1K cyl (ztQ cyl CK) (zbQ cyl CK) (facetK f) (facetS f) root0 root1 (tsK cyl f)
      = true) :
    T4HC.certOKh TK.toQ DK.toRat h0K.toRat h1K.toRat CK.toRat (fun cyl f => (tsK cyl f).toQ) = true := by
  unfold T4HC.certOKh
  simp only [List.all_eq_true]
  intro cyl _ f _
  have := h cyl f
  rw [treeOKh_eq, ztQ_toRat, zbQ_toRat, facetS_toRat, root0_toQ, root1_toQ] at this
  exact this

end Kern.T4
