import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Topology.MetricSpace.Closeds
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

set_option autoImplicit false

open Set TopologicalSpace
open scoped InnerProductSpace

namespace G5

def Colour {X : Type*} [MetricSpace X] (k : ℕ) (A : Set X) (T : ℝ) : Prop :=
  ∃ c : X → Fin k, ∀ x ∈ A, ∀ y ∈ A, c x = c y → dist x y ≤ T

section Metric

variable {X : Type*} [MetricSpace X]

def Guard (A : Set X) (t δ : ℝ) : Set X :=
  {x | x ∈ A ∧ ∃ y ∈ A, ∃ z ∈ A, t ≤ dist x y ∧ t ≤ dist x z ∧ δ ≤ dist y z}

def Branch (A : Set X) : Set X :=
  {x | x ∈ A ∧ ∃ y ∈ A, ∃ z ∈ A, dist x y = 1 ∧ dist x z = 1 ∧ y ≠ z}

theorem colour_near {k : ℕ} [NeZero k] {A B : Set X} {T e : ℝ}
    (near : ∀ x ∈ A, ∃ b ∈ B, dist x b < e) (colour : Colour k B T) :
    Colour k A (T + 2 * e) := by
  classical
  choose g hg hdist using near
  obtain ⟨c, hc⟩ := colour
  refine ⟨fun x => if h : x ∈ A then c (g x h) else 0, ?_⟩
  intro x hx y hy he
  simp only [dite_eq_left hx, dite_eq_left hy] at he
  have h := dist_triangle4 x (g x hx) (g y hy) y
  rw [dist_comm (g y hy) y] at h
  linarith [hdist x hx, hdist y hy, hc _ (hg _ hx) _ (hg _ hy) he]

private theorem dist_mem_near {a b a' b' : X} {e : ℝ}
    (ha : dist a a' < e) (hb : dist b b' < e) :
    dist a b < dist a' b' + 2 * e := by
  have h := dist_triangle4 a a' b' b
  rw [dist_comm b' b] at h
  linarith

/-- Fixed positive witness separation gives an open buffered neighbourhood of a limit. -/
theorem guard_near_branch {K : Set X} (hK : IsCompact K)
    (hdiam : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) {δ ε : ℝ}
    (hδ : 0 < δ) (hε : 0 < ε) :
    ∃ e > 0, ∃ t < (1 : ℝ), ∀ L : Set X,
      (∀ x ∈ L, ∃ a ∈ K, dist x a < e) →
      ∀ x ∈ Guard L t δ, ∃ a ∈ Branch K, dist x a < ε := by
  let F : Set (X × X × X) :=
    {p | δ / 2 ≤ dist p.2.1 p.2.2 ∧ ∀ a ∈ Branch K, ε / 2 ≤ dist p.1 a}
  have hF : IsClosed F := by
    have hdist : Continuous (fun p : X × X × X => dist p.2.1 p.2.2) := by fun_prop
    have h1 : IsClosed {p : X × X × X | δ / 2 ≤ dist p.2.1 p.2.2} :=
      isClosed_le continuous_const hdist
    have h2 : IsClosed {p : X × X × X | ∀ a ∈ Branch K, ε / 2 ≤ dist p.1 a} := by
      have heq : {p : X × X × X | ∀ a ∈ Branch K, ε / 2 ≤ dist p.1 a} =
          ⋂ a : Branch K, {p | ε / 2 ≤ dist p.1 a.val} := by
        ext p
        exact ⟨fun hp => mem_iInter.mpr fun a => hp a.val a.property,
          fun hp a ha => mem_iInter.mp hp ⟨a, ha⟩⟩
      rw [heq]
      exact isClosed_iInter fun _ => isClosed_le continuous_const
        (continuous_fst.dist continuous_const)
    exact h1.inter h2
  let f (p : X × X × X) : ℝ := min (dist p.1 p.2.1) (dist p.1 p.2.2)
  have hf : Continuous f := by unfold f; fun_prop
  have hmax :
      ∃ s < (1 : ℝ), ∀ p ∈ (K ×ˢ (K ×ˢ K)) ∩ F, f p ≤ s := by
    have hc := (hK.prod (hK.prod hK)).inter_right hF
    by_cases hne : ((K ×ˢ (K ×ˢ K)) ∩ F).Nonempty
    · obtain ⟨p, hp, hpmax⟩ := hc.exists_isMaxOn hne hf.continuousOn
      refine ⟨f p, ?_, fun q hq => hpmax hq⟩
      by_contra! hh
      have hx := hdiam _ hp.1.1 _ hp.1.2.1
      have hy := hdiam _ hp.1.1 _ hp.1.2.2
      have hh' : 1 ≤ dist p.1 p.2.1 ∧ 1 ≤ dist p.1 p.2.2 := le_min_iff.mp hh
      have hn : p.2.1 ≠ p.2.2 := by
        intro he
        have ht : δ / 2 ≤ dist p.2.1 p.2.2 := hp.2.1
        rw [he, dist_self] at ht
        linarith
      have hb : p.1 ∈ Branch K :=
        ⟨hp.1.1, p.2.1, hp.1.2.1, p.2.2, hp.1.2.2,
          le_antisymm hx hh'.1, le_antisymm hy hh'.2, hn⟩
      have hd : ε / 2 ≤ dist p.1 p.1 := hp.2.2 _ hb
      rw [dist_self] at hd
      linarith
    · exact ⟨0, by norm_num, fun p hp => (hne ⟨p, hp⟩).elim⟩
  obtain ⟨s, hs, hbound⟩ := hmax
  let e := min (ε / 2) (min (δ / 4) ((1 - s) / 4))
  have he : 0 < e := lt_min (by linarith) (lt_min (by linarith) (by linarith))
  have he₁ : e ≤ ε / 2 := min_le_left _ _
  have he₂ : e ≤ δ / 4 := (min_le_right _ _).trans (min_le_left _ _)
  have he₃ : e ≤ (1 - s) / 4 := (min_le_right _ _).trans (min_le_right _ _)
  refine ⟨e, he, (1 + s) / 2, by linarith, ?_⟩
  intro L near x hx
  obtain ⟨hxL, y, hyL, z, hzL, hxy, hxz, hyz⟩ := hx
  obtain ⟨a, ha, hxa⟩ := near x hxL
  obtain ⟨b, hb, hyb⟩ := near y hyL
  obtain ⟨c, hc, hzc⟩ := near z hzL
  by_contra! hbad
  have hab := dist_mem_near hxa hyb
  have hac := dist_mem_near hxa hzc
  have hbc := dist_mem_near hyb hzc
  have hFactual : (a, b, c) ∈ F := by
    refine ⟨by linarith, fun u hu => ?_⟩
    linarith [hbad u hu, dist_triangle x a u]
  have hle := hbound (a, b, c) ⟨⟨ha, hb, hc⟩, hFactual⟩
  change min (dist a b) (dist a c) ≤ s at hle
  rcases min_le_iff.mp hle with h | h <;> linarith

variable [CompactSpace X]

/-- The reverse guard transfer needs no whole-set branch extension. -/
theorem guarded_of_uniform_branches {C : Set (NonemptyCompacts X)}
    (hdiam : ∀ K ∈ closure C, ∀ x ∈ (K : Set X), ∀ y ∈ (K : Set X), dist x y ≤ 1)
    {S T : ℝ} (hST : S < T)
    (hC : ∀ K ∈ closure C, Colour 5 (Branch (K : Set X)) S) :
    ∀ δ > 0, ∃ t < (1 : ℝ), ∀ L ∈ C, Colour 5 (Guard (L : Set X) t δ) T := by
  classical
  intro δ hδ
  let ε := (T - S) / 2
  have hε : 0 < ε := by dsimp [ε]; linarith
  have hnear (K : closure C) :=
    guard_near_branch K.val.isCompact (hdiam _ K.property) hδ hε
  choose e he t ht hguard using hnear
  let U (K : closure C) := Metric.ball K.val (e K)
  have hU : closure C ⊆ ⋃ K, U K := by
    intro K hK
    exact mem_iUnion.mpr ⟨⟨K, hK⟩, Metric.mem_ball_self (he _)⟩
  obtain ⟨s, hs⟩ := isClosed_closure.isCompact.elim_finite_subcover U
    (fun _ => Metric.isOpen_ball) hU
  have htop : ∃ v < (1 : ℝ), ∀ K ∈ s, t K ≤ v := by
    clear hs
    induction s using Finset.induction_on with
    | empty => exact ⟨0, by norm_num, by simp⟩
    | @insert K s _ ih =>
      obtain ⟨v, hv, hbound⟩ := ih
      refine ⟨max v (t K), max_lt hv (ht K), ?_⟩
      intro J hJ
      rcases Finset.mem_insert.mp hJ with rfl | hJ
      · exact le_max_right _ _
      · exact (hbound _ hJ).trans (le_max_left _ _)
  obtain ⟨v, hv, htbound⟩ := htop
  refine ⟨v, hv, ?_⟩
  intro L hL
  obtain ⟨K, hK⟩ := mem_iUnion.mp (hs (subset_closure hL))
  obtain ⟨hKs, hLK⟩ := mem_iUnion.mp hK
  have hLK' : dist L K.val < e K := hLK
  have hone (x : X) (hx : x ∈ (L : Set X)) : ∃ a ∈ (K.val : Set X), dist x a < e K := by
    rw [NonemptyCompacts.dist_eq] at hLK'
    exact Metric.exists_dist_lt_of_hausdorffDist_lt hx hLK'
      (Metric.hausdorffEDist_ne_top_of_nonempty_of_bounded L.nonempty K.val.nonempty
        L.isCompact.isBounded K.val.isCompact.isBounded)
  have hbuf : S + 2 * ε = T := by dsimp [ε]; ring
  rw [← hbuf]
  refine colour_near (B := Branch (K.val : Set X)) (e := ε) ?_ (hC _ K.property)
  intro x hx
  obtain ⟨hxL, y, hy, z, hz, hxy, hxz, hyz⟩ := hx
  exact hguard K L hone x ⟨hxL, y, hy, z, hz, (htbound _ hKs).trans hxy,
    (htbound _ hKs).trans hxz, hyz⟩

end Metric

#print axioms G5.guard_near_branch
#print axioms G5.guarded_of_uniform_branches

section Palette

variable {X : Type*} [MetricSpace X]

theorem palette_union {k l : ℕ} {A B : Set X} {T : ℝ}
    (hA : Colour k (A ∩ B) T) (hB : Colour l (A \ B) T) :
    Colour (k + l) A T := by
  classical
  obtain ⟨f, hf⟩ := hA
  obtain ⟨g, hg⟩ := hB
  refine ⟨fun x => if x ∈ B then Fin.castAdd l (f x) else Fin.natAdd k (g x), ?_⟩
  intro x hx y hy he
  by_cases hxb : x ∈ B <;> by_cases hyb : y ∈ B
  · simp only [ite_eq_left hxb, ite_eq_left hyb] at he
    have hval : (f x).val = (f y).val := congrArg (fun a : Fin (k + l) => a.val) he
    exact hf x ⟨hx, hxb⟩ y ⟨hy, hyb⟩ (Fin.ext hval)
  · simp only [ite_eq_left hxb, ite_eq_right hyb] at he
    have hval : (f x).val = k + (g y).val := congrArg Fin.val he
    have hf' := (f x).isLt
    omega
  · simp only [ite_eq_right hxb, ite_eq_left hyb] at he
    have hval : k + (g x).val = (f y).val := congrArg Fin.val he
    have hf' := (f y).isLt
    omega
  · simp only [ite_eq_right hxb, ite_eq_right hyb] at he
    have hval : k + (g x).val = k + (g y).val := congrArg Fin.val he
    exact hg x ⟨hx, hxb⟩ y ⟨hy, hyb⟩ (Fin.ext (by omega))

end Palette

section Slab

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

def height (u x : E) : ℝ := ⟪x, u⟫_ℝ

def flat (u x : E) : E := x - height u x • u

def slab (u : E) (a h : ℝ) : Set E := {x | |height u x - a| ≤ h}

private theorem flat_sub (u x y : E) :
    flat u x - flat u y = (x - y) - (height u x - height u y) • u := by
  unfold flat
  rw [sub_smul]
  abel

theorem slab_pythagoras (u : E) (hu : ‖u‖ = 1) (x y : E) :
    dist x y ^ 2 = dist (flat u x) (flat u y) ^ 2 + (height u x - height u y) ^ 2 := by
  rw [dist_eq_norm, dist_eq_norm, flat_sub,
    norm_sub_sq_real (x - y) ((height u x - height u y) • u), norm_smul,
    Real.norm_eq_abs, hu, mul_one, real_inner_smul_right, sq_abs]
  have hd : ⟪x - y, u⟫_ℝ = height u x - height u y := inner_sub_left _ _ _
  rw [hd]
  ring

theorem colour_slab {k : ℕ} {A : Set E} {u : E} (hu : ‖u‖ = 1) {a h s T : ℝ}
    (hs : 0 ≤ s) (hT : 0 ≤ T) (hmargin : s ^ 2 + (2 * h) ^ 2 ≤ T ^ 2)
    (hc : Colour k (flat u '' (A ∩ slab u a h)) s) :
    Colour k (A ∩ slab u a h) T := by
  obtain ⟨c, hc⟩ := hc
  refine ⟨c ∘ flat u, ?_⟩
  intro x hx y hy he
  have hflat := hc _ (mem_image_of_mem _ hx) _ (mem_image_of_mem _ hy) he
  have hfsq := (sq_le_sq₀ dist_nonneg hs).2 hflat
  have hx' : -h ≤ height u x - a ∧ height u x - a ≤ h := abs_le.mp hx.2
  have hy' : -h ≤ height u y - a ∧ height u y - a ≤ h := abs_le.mp hy.2
  have hd : |height u x - height u y| ≤ 2 * h := abs_le.mpr ⟨by linarith, by linarith⟩
  have hdsq := (sq_le_sq₀ (abs_nonneg _) ((abs_nonneg _).trans hd)).2 hd
  rw [sq_abs] at hdsq
  apply (sq_le_sq₀ dist_nonneg hT).1
  rw [slab_pythagoras u hu]
  linarith

/-- With one spare colour, two mutually incompatible sites must escape every slab. -/
theorem slab_escape {A : Set E} {u : E} (hu : ‖u‖ = 1) {a h s T : ℝ}
    (hs : 0 ≤ s) (hT : 0 ≤ T) (hmargin : s ^ 2 + (2 * h) ^ 2 ≤ T ^ 2)
    (hc : Colour 4 (flat u '' (A ∩ slab u a h)) s)
    (hbad : ¬ Colour 5 A T) :
    ∃ x ∈ A, ∃ y ∈ A, h < |height u x - a| ∧ h < |height u y - a| ∧ T < dist x y := by
  by_contra he
  have hrest : Colour 1 (A \ slab u a h) T := by
    refine ⟨fun _ => 0, fun x hx y hy _ => ?_⟩
    by_contra! hd
    exact he ⟨x, hx.1, y, hy.1, lt_of_not_ge hx.2, lt_of_not_ge hy.2, hd⟩
  exact hbad (palette_union (colour_slab hu hs hT hmargin hc) hrest)

theorem bisector_defect {u y z : E} (hu : ‖u‖ = 1) {d : ℝ} (hb : z - y = d • u) (x : E) :
    dist x y ^ 2 - dist x z ^ 2 =
      2 * d * (height u x - (height u y + height u z) / 2) := by
  have hh : height u z - height u y = d := by
    unfold height
    rw [← inner_sub_left, hb, real_inner_smul_left, real_inner_self_eq_norm_sq, hu]
    ring
  have hf : flat u z = flat u y := by
    apply sub_eq_zero.mp
    rw [flat_sub, hb, hh, sub_self]
  rw [slab_pythagoras u hu x y, slab_pythagoras u hu x z, hf]
  calc
    _ = (height u z - height u y) * (2 * height u x - height u y - height u z) := by ring
    _ = _ := by rw [hh]; ring

/-- Published 3D covering bound supplied by the projected four-colouring. -/
theorem witness_pair_escape {A : Set E} {u y z : E} (hu : ‖u‖ = 1) {d T : ℝ}
    (hd : 0 < d) (hb : z - y = d • u) (hT : 49 / 50 ≤ T)
    (hc : Colour 4 (flat u '' (A ∩ slab u ((height u y + height u z) / 2) (2 / 25)))
      (483 / 500)) (hbad : ¬ Colour 5 A T) :
    ∃ v ∈ A, ∃ w ∈ A, T < dist v w ∧
      4 * d / 25 < |dist v y ^ 2 - dist v z ^ 2| ∧
      4 * d / 25 < |dist w y ^ 2 - dist w z ^ 2| := by
  have hT' : 0 ≤ T := by linarith
  have hTsq := (sq_le_sq₀ (by norm_num : (0 : ℝ) ≤ 49 / 50) hT').2 hT
  have hm : (483 / 500 : ℝ) ^ 2 + (2 * (2 / 25)) ^ 2 ≤ T ^ 2 := by
    nlinarith
  obtain ⟨v, hv, w, hw, hv', hw', hvw⟩ := slab_escape hu (by norm_num) hT' hm hc hbad
  have hscale (x : E) (hx : 2 / 25 < |height u x - (height u y + height u z) / 2|) :
      4 * d / 25 < |dist x y ^ 2 - dist x z ^ 2| := by
    rw [bisector_defect hu hb, abs_mul, abs_of_pos (by positivity : 0 < 2 * d)]
    linarith [mul_lt_mul_of_pos_left hx (by positivity : 0 < 2 * d)]
  exact ⟨v, hv, w, hw, hvw, hscale v hv', hscale w hw'⟩

end Slab
end G5

#print axioms G5.slab_escape
#print axioms G5.witness_pair_escape
