import Model

noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

lemma gaps_decomp (u : W) (h : sum u = 0) (t : ℝ) :
    u = gaps u.ofLp t 0 • X 0 + gaps u.ofLp t 1 • X 1 + gaps u.ofLp t 2 • X 2 := by
  rw [sum,Fin.sum_univ_four] at h
  ext i
  fin_cases i <;> norm_num [X,xx,gaps] <;> linarith

lemma gaps_norm (u : W) (h : sum u = 0) (t : ℝ) :
    energy (gaps u.ofLp t) = ‖u‖^2 + t^2 := by
  rw [show_energy h,EuclideanSpace.real_norm_sq_eq]

lemma model_eq {x : W} {t : ℝ} (h : sum x = 0) :
    energy (gaps (sorted x.ofLp) t) = ‖x‖^2 + t^2 := by
  rw [show_energy (sorted_sum h),EuclideanSpace.real_norm_sq_eq]
  exact congrArg (· + t^2) (Equiv.sum_comp (order x.ofLp) (fun i => (x i)^2))

namespace Context
variable {p : J → W} {e : W} {S : ℝ} {c : Cell} {b : J → J → Coeff}
    (m : Context p e S c b)

include m
lemma constraint {k : J} (hk : k.val < 3) :
    ∃ f, c.forms[k.val]? = some f ∧ f.t = 0 ∧ (f.d:ℝ)/scale ≤ S-1 := by
  have h := (Bool.and_eq_true_iff.mp
    (List.all_eq_true.mp (Bool.and_eq_true_iff.mp m.horiz).2 k (membership k hk))).1
  cases h' : c.forms[k.val]? with
  | none => rw [h'] at h; contradiction
  | some f =>
    rw [h'] at h
    obtain ⟨a,d⟩ := of_decide_eq_true h
    have hh : (f.d:ℝ)/scale ≤ r (minS c)-1 := by unfold r;exact_mod_cast d
    exact ⟨_,rfl,a,hh.trans (sub_le_sub m.low le_rfl)⟩

lemma sorted_constraint (s : Spec p c) (x : W) (hx : rule p x)
    (hs : Antitone (m.horizontal_coords s x).ofLp) (k : J) (hk : k.val < 3)
    {f : H} (hf : c.forms[k.val]? = some f) :
    pred f (gaps (m.horizontal_coords s x).ofLp ⟪e,x⟫) := by
  let u := m.horizontal_coords s x
  let g := gaps u.ofLp ⟪e,x⟫
  let F := m.toRing4.rotation s
  have hu : sum u = 0 := H0_sum _
  have ge (i : J) (hi : i.val < 3) : 0 ≤ g i := by
    fin_cases i
    · exact sub_nonneg.mpr (hs (show (0:J) ≤ 1 by decide))
    · exact sub_nonneg.mpr (hs (show (1:J) ≤ 2 by decide))
    · exact sub_nonneg.mpr (hs (show (2:J) ≤ 3 by decide))
    simp at hi
  have he : x = F (g 0 • X 0 + g 1 • X 1 + g 2 • X 2) + ⟪e,x⟫ • e := by
    rw [show g 0 • X 0 + g 1 • X 1 + g 2 • X 2 = u from (gaps_decomp _ hu _).symm]
    exact m.projection s x
  have hp := congrArg (fun y => ⟪y,cols p (tail k)⟫) he
  simp only [map_add,map_smul,inner_add_left,real_inner_smul_left,m.toRing4.col_orth] at hp
  obtain ⟨f',hf',ft,fd⟩ := m.constraint hk
  rw [hf] at hf'
  obtain rfl := Option.some.inj hf'
  have he' : f.eval g / scale = (coeff c k 0:ℝ)/scale*g 0 +
      (coeff c k 1:ℝ)/scale*g 1 + (coeff c k 2:ℝ)/scale*g 2 + f.d/(scale:ℝ) := by
    simp [expr,coeff,hf,ft];ring
  have aux (i : J) (hi : i.val < 3) :
      (coeff c k i:ℝ)/scale*g i ≤ -2 * ⟪F (X i),cols p (tail k)⟫*g i :=
    mul_le_mul_of_nonneg_right (m.bound s hk hi) (ge i hi)
  have hh : Five.energy g = ‖x‖^2 := (gaps_norm u hu _).trans (m.energy s x).symm
  change Five.energy g + f.eval g / scale ≤ 0
  linarith only [hh,he',fd,hp,m.suffix x hx k,aux 0 (by decide),aux 1 (by decide),aux 2 (by decide)]

lemma ordered_constraint (s : Spec p c) (x : W) (hx : rule p x)
    (k : J) (hk : k.val < 3) {f : H} (hf : c.forms[k.val]? = some f) :
    pred f (gaps (sorted (m.horizontal_coords s x).ofLp) ⟪e,x⟫) := by
  let σ := order (m.horizontal_coords s x).ofLp
  let m' := m.reorderCtx σ
  let s' := Ring4.reorder s σ
  have eq : sorted (m.horizontal_coords s x).ofLp = (m'.horizontal_coords s' x).ofLp := by
    have he : (m'.toRing4.rotation s').symm x = turn σ ((m.toRing4.rotation s).symm x) := by
      apply (m'.toRing4.rotation s').injective
      rw [LinearIsometryEquiv.apply_symm_apply]
      exact ((m.toRing4.turn_rotation s σ _).trans
        ((m.toRing4.rotation s).apply_symm_apply x)).symm
    unfold horizontal_coords
    rw [he,← turn_H0]
    rfl
  have hm := mono (m.horizontal_coords s x).ofLp
  rw [eq] at hm ⊢
  exact m'.sorted_constraint s' x (fun i => hx (σ i)) hm k hk hf

end Context
end Five
