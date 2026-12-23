import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Order.Zorn
import Mathlib.Tactic.Abel
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Module
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Topology.MetricSpace.ProperSpace
import Mathlib.Topology.Order.Compact
import Mathlib.Topology.ShrinkingLemma

open Set Metric
open scoped InnerProductSpace

namespace Borsuk.RadialShadow

def PairLE {X : Type*} [MetricSpace X] (A : Set X) (t : ℝ) : Prop :=
  ∀ ⦃x⦄, x ∈ A → ∀ ⦃y⦄, y ∈ A → dist x y ≤ t

def PairLT {X : Type*} [MetricSpace X] (A : Set X) (t : ℝ) : Prop :=
  ∀ ⦃x⦄, x ∈ A → ∀ ⦃y⦄, y ∈ A → dist x y < t

section Completion

variable {E : Type*} [NormedAddCommGroup E]

def unitPolar (A : Set E) : Set E :=
  {x | ∀ y ∈ A, dist x y ≤ 1}

theorem isClosed_unitPolar (A : Set E) : IsClosed (unitPolar A) := by
  have he : unitPolar A = ⋂ y : A, closedBall (y : E) 1 := by
    ext x
    simp [unitPolar]
  rw [he]
  exact isClosed_iInter fun _ => isClosed_closedBall

/-- Maximal compatible enlargement within the original ball. -/
theorem relativeCompletion [ProperSpace E] {K : Set E} {R : ℝ}
    (hR : (1/2 : ℝ) ≤ R) (hK : K ⊆ closedBall (0 : E) R) (h1 : PairLE K 1) :
    ∃ H, K ⊆ H ∧ PairLE H 1 ∧ IsCompact H ∧
      H = closedBall (0 : E) R ∩ unitPolar H ∧ closedBall (0 : E) (1-R) ⊆ H := by
  let S : Set (Set E) := {A | K ⊆ A ∧ A ⊆ closedBall (0 : E) R ∧ PairLE A 1}
  have chain (c : Set (Set E)) (hc : c ⊆ S) (hC : IsChain (· ⊆ ·) c)
      (hn : c.Nonempty) : ∃ B ∈ S, ∀ A ∈ c, A ⊆ B := by
    obtain ⟨A,hA⟩ := hn
    refine ⟨⋃₀ c,⟨(hc hA).1.trans ?_,?_,?_⟩,fun B hB => ?_⟩
    · exact fun _ hx => mem_sUnion.mpr ⟨A,hA,hx⟩
    · rintro x ⟨B,hB,hx⟩
      exact (hc hB).2.1 hx
    · rintro x ⟨B,hB,hx⟩ y ⟨C,hC',hy⟩
      rcases hC.total hB hC' with h | h
      · exact (hc hC').2.2 (h hx) hy
      · exact (hc hB).2.2 hx (h hy)
    · exact fun _ hx => mem_sUnion.mpr ⟨B,hB,hx⟩
  obtain ⟨H,hKH,hMax⟩ := zorn_subset_nonempty S chain K ⟨Subset.rfl,hK,h1⟩
  obtain ⟨_,hB,hH⟩ := hMax.prop
  have he : H = closedBall (0 : E) R ∩ unitPolar H := by
    refine subset_antisymm (fun x hx => ⟨hB hx, fun y hy => hH hx hy⟩) ?_
    intro x hx
    have hi : insert x H ∈ S := by
      refine ⟨hKH.trans (subset_insert x H), ?_, ?_⟩
      · intro z hz
        rcases mem_insert_iff.mp hz with rfl | hz
        · exact hx.1
        · exact hB hz
      · intro a ha b hb
        have ha' := mem_insert_iff.mp ha
        have hb' := mem_insert_iff.mp hb
        rcases ha' with rfl | ha' <;> rcases hb' with rfl | hb'
        · simp
        · exact hx.2 b hb'
        · simpa [dist_comm] using hx.2 a ha'
        · exact hH ha' hb'
    have heq : H = insert x H := hMax.eq_of_subset hi (subset_insert x H)
    rw [heq]
    exact mem_insert x H
  refine ⟨H,hKH,hH,?_,he,?_⟩
  · rw [he]
    exact (isCompact_closedBall _ _).inter_right (isClosed_unitPolar _)
  · intro x hx
    have hs : x ∈ closedBall (0 : E) R := mem_closedBall.mpr (by linarith [mem_closedBall.mp hx])
    rw [he]
    refine ⟨hs,fun y hy => ?_⟩
    calc
      dist x y ≤ dist x 0 + dist y 0 := dist_triangle_right _ _ _
      _ ≤ 1 := by linarith [mem_closedBall.mp hx,mem_closedBall.mp (hB hy)]

end Completion

section Shadow

variable {X : Type*} [MetricSpace X]

def menu (A : Set X) (t : ℝ) : Set X := {x | ∀ y ∈ A, dist x y < t}

theorem menu_open {A : Set X} (hA : IsCompact A) (t : ℝ) : IsOpen (menu A t) := by
  rcases A.eq_empty_or_nonempty with rfl | hn
  · simp [menu]
  rw [Metric.isOpen_iff]
  intro x hx
  obtain ⟨y,hy,hmax⟩ := hA.exists_isMaxOn hn (continuous_const.dist continuous_id).continuousOn
    (f := fun y => dist x y)
  refine ⟨t - dist x y, sub_pos.mpr (hx y hy), ?_⟩
  intro z hz v hv
  have ht := dist_triangle z x v
  have hm : dist x v ≤ dist x y := hmax hv
  have hz' : dist z x < t - dist x y := mem_ball.mp hz
  linarith

theorem actualActivation {E : Type*} [NormedAddCommGroup E] {H : Set E} {R : ℝ}
    (hH : IsCompact H) (he : H = closedBall (0 : E) R ∩ unitPolar H)
    {x : E} (hx : x ∈ frontier H) (hR : dist x 0 < R) :
    ∃ y ∈ H, dist x y = 1 := by
  have hxh : x ∈ H := by
    have hxc : x ∈ closure H := hx.1
    rwa [hH.isClosed.closure_eq] at hxc
  have hp : x ∈ unitPolar H := (show x ∈ closedBall (0 : E) R ∩ unitPolar H from he ▸ hxh).2
  by_contra! hn
  have hm : x ∈ menu H 1 := fun y hy => lt_of_le_of_ne (hp y hy) (hn y hy)
  have hs : ball (0 : E) R ∩ menu H 1 ⊆ H := by
    intro z hz
    have heq : z ∈ closedBall (0 : E) R ∩ unitPolar H :=
      ⟨ball_subset_closedBall hz.1,fun y hy => (hz.2 y hy).le⟩
    rwa [← he] at heq
  exact hx.2 (mem_interior.mpr ⟨_,hs,isOpen_ball.inter (menu_open hH 1),⟨hR,hm⟩⟩)

variable {J : Type*} [Finite J]

/-- Exact low-chart extension with a freely chosen compact high cover. -/
theorem extendShadow {L : Set X} {A : J → Set X} {t : ℝ}
    (hL : IsCompact L) (hA : ∀ j, IsCompact (A j))
    (hLL : PairLT L t) (hAA : ∀ j, PairLT (A j) t)
    (hm : ∀ x ∈ L, ∃ j, x ∈ menu (A j) t) :
    ∃ D : J → Set X, (∀ j, IsCompact (D j) ∧ A j ⊆ D j ∧ PairLT (D j) t) ∧
      (⋃ j, D j) = L ∪ ⋃ j, A j := by
  obtain ⟨V,hV,hVc,hVm⟩ := exists_subset_iUnion_closed_subset hL.isClosed
    (fun j => menu_open (hA j) t) (fun _ _ => Set.toFinite _)
    (fun x hx => mem_iUnion.mpr (hm x hx))
  refine ⟨fun j => A j ∪ (L ∩ V j), ?_, ?_⟩
  · intro j
    refine ⟨(hA j).union (hL.inter_right (hVc j)),subset_union_left,?_⟩
    intro x hx y hy
    rcases hx with hx | hx <;> rcases hy with hy | hy
    · exact hAA j hx hy
    · simpa [dist_comm] using hVm j hy.2 x hx
    · exact hVm j hx.2 y hy
    · exact hLL hx.1 hy.1
  · ext x
    constructor
    · rintro hx
      obtain ⟨j,hj⟩ := mem_iUnion.mp hx
      exact hj.elim (fun h => Or.inr (mem_iUnion.mpr ⟨j,h⟩)) (fun h => Or.inl h.1)
    · rintro (hx | hx)
      · obtain ⟨j,hj⟩ := mem_iUnion.mp (hV hx)
        exact mem_iUnion.mpr ⟨j,Or.inr ⟨hx,hj⟩⟩
      · obtain ⟨j,hj⟩ := mem_iUnion.mp hx
        exact mem_iUnion.mpr ⟨j,Or.inl hj⟩

omit [Finite J] in
theorem menuNecessary {L : Set X} {A D : J → Set X} {t : ℝ}
    (hL : L ⊆ ⋃ j,D j) (hAD : ∀ j, A j ⊆ D j) (hD : ∀ j, PairLT (D j) t) :
    ∀ x ∈ L, ∃ j, x ∈ menu (A j) t := by
  intro x hx
  obtain ⟨j,hj⟩ := mem_iUnion.mp (hL hx)
  exact ⟨j,fun y hy => hD j hj (hAD j hy)⟩

theorem compactPairBound {A : Set X} {t : ℝ} (hA : IsCompact A) (h : PairLT A t) :
    ∃ d < t, PairLE A d := by
  rcases A.eq_empty_or_nonempty with rfl | hn
  · exact ⟨t-1,by linarith,by simp [PairLE]⟩
  obtain ⟨p,hp,hmax⟩ := (hA.prod hA).exists_isMaxOn (hn.prod hn)
    (continuous_fst.dist continuous_snd).continuousOn
  refine ⟨dist p.1 p.2,h hp.1 hp.2,?_⟩
  intro x hx y hy
  exact hmax (show (x,y) ∈ A ×ˢ A from ⟨hx,hy⟩)

theorem commonPairBound [Nonempty J] {A : J → Set X} {t : ℝ}
    (hc : ∀ j, IsCompact (A j)) (ha : ∀ j, PairLT (A j) t) :
    ∃ d < t, ∀ j, PairLE (A j) d := by
  classical
  let _ : Fintype J := Fintype.ofFinite J
  choose b hb hbb using fun j => compactPairBound (hc j) (ha j)
  let m := (Finset.univ : Finset J).sup' Finset.univ_nonempty b
  have hm : m < t := (Finset.sup'_lt_iff Finset.univ_nonempty).mpr (fun j _ => hb j)
  refine ⟨m,hm,?_⟩
  intro j x hx y hy
  exact (hbb j hx hy).trans (Finset.le_sup' b (Finset.mem_univ j))

/-- A class transported by a closed tolerance costs twice that tolerance. -/
theorem closedOffsetPairBound {A B : Set X} {t d : ℝ} (hA : PairLE A t)
    (hB : ∀ x ∈ B, ∃ y ∈ A, dist x y ≤ d) : PairLE B (t+2*d) := by
  intro x hx y hy
  obtain ⟨a,ha,hxa⟩ := hB x hx
  obtain ⟨b,hb,hyb⟩ := hB y hy
  have hba : dist b y ≤ d := by rwa [dist_comm b y]
  have hab := hA ha hb
  linarith [dist_triangle x a y,dist_triangle a b y]

end Shadow

section Geometry

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

omit [InnerProductSpace ℝ E] in
theorem lowLow {x y : E} (hx : ‖x‖ ≤ 4/9) (hy : ‖y‖ ≤ 4/9) :
    dist x y ≤ 8/9 := by
  rw [dist_eq_norm]
  linarith [norm_sub_le x y]

private theorem oneShadow {x y : E} (hn : x ≠ 0) (hx : ‖x‖ ≤ 4/9)
    (hy : ‖y‖ ^ 2 ≤ 1/3) (hd : (919/1000 : ℝ) ≤ dist x y) :
    ‖y + ((7/20 : ℝ) • (‖x‖⁻¹ • x))‖ ^ 2 ≤ 253/1200 := by
  let u : E := ‖x‖⁻¹ • x
  have hxp := norm_pos_iff.mpr hn
  have hu : ‖u‖ = 1 := by simp [u, norm_smul, inv_mul_cancel₀ hxp.ne']
  have hxu : ‖x‖ • u = x := by simp [u,smul_smul,mul_inv_cancel₀ hxp.ne']
  have hi : ⟪x,y⟫_ℝ = ‖x‖ * ⟪u,y⟫_ℝ := by
    conv_lhs => rw [← hxu,real_inner_smul_left]
  have hsq := sq_le_sq' (by linarith [dist_nonneg (x := x) (y := y)]) hd
  rw [dist_eq_norm,norm_sub_sq_real,hi] at hsq
  have hprod := mul_nonneg hxp.le (sub_nonneg.mpr hx)
  have hxSq : ‖x‖^2 ≤ (4/9:ℝ)^2 := by nlinarith
  have hproj : ⟪u,y⟫_ℝ ≤ -(7/20 : ℝ) := by
    by_contra! hneg
    have hm := mul_le_mul_of_nonneg_left hneg.le hxp.le
    linarith only [hsq,hy,hxSq,hm,hx]
  change ‖y + ((7/20 : ℝ) • u)‖^2 ≤ 253/1200
  rw [norm_add_sq_real,real_inner_smul_right,norm_smul,hu,real_inner_comm u y]
  norm_num [Real.norm_eq_abs]
  linarith only [hy,hproj]

/-- Witnesses of a single low point lie in a certified independent cap. -/
theorem neighbourDiameter {x y z : E} (hx : ‖x‖ ≤ 4/9)
    (hy : ‖y‖^2 ≤ 1/3) (hz : ‖z‖^2 ≤ 1/3)
    (hxy : (919/1000 : ℝ) ≤ dist x y) (hxz : (919/1000 : ℝ) ≤ dist x z) :
    dist y z < 919/1000 := by
  have hn : x ≠ 0 := by
    intro h
    rw [h,dist_comm,dist_zero_right] at hxy
    nlinarith [mul_nonneg (sub_nonneg.mpr hxy) (norm_nonneg y)]
  let p : E := (7/20 : ℝ) • (‖x‖⁻¹ • x)
  have hbv (v : E) (hh : ‖v+p‖^2 ≤ 253/1200) : ‖v+p‖ < 919/2000 := by
    by_contra! h
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (norm_nonneg (v+p))]
  have hy' := hbv y (oneShadow hn hx hy hxy)
  have hz' := hbv z (oneShadow hn hx hz hxz)
  have he : y-z = (y+p)-(z+p) := by abel
  rw [dist_eq_norm,he]
  linarith [norm_sub_le (y+p) (z+p)]

end Geometry

section Pullback

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

def radial (C : Set E) : Set E :=
  {x | ∃ z ∈ C, ∃ a ∈ Icc (0 : ℝ) 1, x = a • z}

theorem radialBound {C : Set E} {R t : ℝ} (hR : ∀ z ∈ C, ‖z‖ ≤ R) (hC : PairLE C t) :
    PairLE (radial C) (max R t) := by
  rintro _ ⟨v,hv,s,hs,rfl⟩ _ ⟨w,hw,u,hu,rfl⟩
  rw [dist_eq_norm]
  have hs' : 0 ≤ s ∧ s ≤ 1 := hs
  have hu' : 0 ≤ u ∧ u ≤ 1 := hu
  have he : s • v-u • w = (s*u) • (v-w)+(s*(1-u)) • v+((1-s)*u) • (-w) := by module
  have h1 := mul_nonneg hs'.1 hu'.1
  have h2 := mul_nonneg hs'.1 (sub_nonneg.mpr hu'.2)
  have h3 := mul_nonneg (sub_nonneg.mpr hs'.2) hu'.1
  let b := max R t
  have hd : ‖v-w‖ ≤ b := by
    rw [← dist_eq_norm]
    exact (hC hv hw).trans (le_max_right R t)
  have hvb : ‖v‖ ≤ b := (hR _ hv).trans (le_max_left R t)
  have hwb : ‖w‖ ≤ b := (hR _ hw).trans (le_max_left R t)
  have hb : 0 ≤ b := (norm_nonneg _).trans hvb
  rw [he]
  calc
    _ ≤ ‖(s*u) • (v-w) + (s*(1-u)) • v‖ + ‖((1-s)*u) • (-w)‖ := norm_add_le _ _
    _ ≤ ‖(s*u) • (v-w)‖ + ‖(s*(1-u)) • v‖ + ‖((1-s)*u) • (-w)‖ := by
      gcongr
      exact norm_add_le _ _
    _ ≤ b := by
      simp only [norm_smul, Real.norm_eq_abs, abs_of_nonneg h1, abs_of_nonneg h2,
        abs_of_nonneg h3, norm_neg]
      calc
        (s*u)*‖v-w‖ + (s*(1-u))*‖v‖ + ((1-s)*u)*‖w‖
            ≤ (s*u)*b + (s*(1-u))*b + ((1-s)*u)*b := by gcongr
        _ = b - (1-s)*(1-u)*b := by ring
        _ ≤ b := sub_le_self _ (mul_nonneg (mul_nonneg (by linarith [hs'.2])
          (by linarith [hu'.2])) hb)

end Pullback

#print axioms relativeCompletion
#print axioms actualActivation
#print axioms extendShadow
#print axioms menuNecessary
#print axioms compactPairBound
#print axioms commonPairBound
#print axioms closedOffsetPairBound
#print axioms neighbourDiameter
#print axioms radialBound

end Borsuk.RadialShadow
