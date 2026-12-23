import Mathlib.Topology.MetricSpace.Closeds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

set_option autoImplicit false

open Set TopologicalSpace

namespace Open5Guard

variable {X : Type*} [MetricSpace X]

def Colour (K : Set X) (T : ℝ) : Prop :=
  ∃ c : X → Fin 5, ∀ x ∈ K, ∀ y ∈ K, c x = c y → dist x y ≤ T

def Guard (K : Set X) (t δ : ℝ) : Set X :=
  {x | x ∈ K ∧ ∃ y ∈ K, ∃ z ∈ K, t ≤ dist x y ∧ t ≤ dist x z ∧ δ ≤ dist y z}

def Branch (K : Set X) : Set X :=
  {x | x ∈ K ∧ ∃ y ∈ K, ∃ z ∈ K, dist x y = 1 ∧ dist x z = 1 ∧ y ≠ z}

def Close (K L : Set X) (e : ℝ) : Prop := ∀ x ∈ K, ∃ y ∈ L, dist x y < e

private theorem finite_lower {I : Type*} (s : Finset I) (d : I → ℝ) (hd : ∀ i, 0 < d i) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ i ∈ s, 2 * δ ≤ d i := by
  classical
  induction s using Finset.induction_on with
  | empty => exact ⟨1, by norm_num, by simp⟩
  | @insert i s _ ih =>
    obtain ⟨δ, hδ, hδs⟩ := ih
    refine ⟨min δ (d i / 2), lt_min hδ (by linarith [hd i]), ?_⟩
    intro j hj
    rcases Finset.mem_insert.mp hj with rfl | hj
    · linarith [min_le_right δ (d j / 2)]
    · linarith [min_le_left δ (d i / 2), hδs j hj]

/-- Transport one common colouring of all guarded sites to the closed exact branch core.
Only one nearby input is used, for all centres and all their witnesses. -/
theorem colour_core {C : Set (Set X)} {K : Set X} {T S : ℝ} (hTS : T < S)
    (hc : IsCompact (closure (Branch K)))
    (hnear : ∀ e > 0, ∃ L ∈ C, Close K L e)
    (hg : ∀ δ > 0, ∃ t < (1 : ℝ), ∀ L ∈ C, Colour (Guard L t δ) T) :
    Colour (closure (Branch K)) S := by
  classical
  let η := (S - T) / 8
  have hη : 0 < η := by dsimp [η]; linarith
  let U := fun b : Branch K => Metric.ball b.val η
  have hU : closure (Branch K) ⊆ ⋃ b, U b := by
    intro x hx
    obtain ⟨b, hb, hxb⟩ := Metric.mem_closure_iff.mp hx η hη
    exact mem_iUnion.mpr ⟨⟨b, hb⟩, hxb⟩
  obtain ⟨s, hs⟩ := hc.elim_finite_subcover U (fun _ => Metric.isOpen_ball) hU
  have hw (b : Branch K) : ∃ y z : X, y ∈ K ∧ z ∈ K ∧
      dist b.val y = 1 ∧ dist b.val z = 1 ∧ y ≠ z := by
    obtain ⟨_, y, hy, z, hz, hy1, hz1, hne⟩ := b.property
    exact ⟨y, z, hy, hz, hy1, hz1, hne⟩
  choose y z hy hz hy1 hz1 hne using hw
  obtain ⟨δ, hδ, hsep⟩ := finite_lower s (fun b => dist (y b) (z b))
    (fun b => dist_pos.mpr (hne b))
  obtain ⟨t, ht, htcol⟩ := hg δ hδ
  let e := min η (min ((1 - t) / 4) (δ / 4))
  have he : 0 < e := lt_min hη (lt_min (by linarith) (by linarith))
  have heη : e ≤ η := min_le_left _ _
  have het : e ≤ (1 - t) / 4 := (min_le_right _ _).trans (min_le_left _ _)
  have heδ : e ≤ δ / 4 := (min_le_right _ _).trans (min_le_right _ _)
  obtain ⟨L, hL, hLK⟩ := hnear e he
  choose a ha hclose using hLK
  have hbK (b : Branch K) : b.val ∈ K := b.property.1
  have hm (b : Branch K) (hb : b ∈ s) : a b.val (hbK b) ∈ Guard L t δ := by
    refine ⟨ha _ _, a (y b) (hy b), ha _ _, a (z b) (hz b), ha _ _, ?_, ?_, ?_⟩
    · have h := dist_triangle4 b.val (a b.val (hbK b)) (a (y b) (hy b)) (y b)
      rw [hy1 b, dist_comm (a (y b) (hy b)) (y b)] at h
      linarith [hclose _ (hbK b), hclose _ (hy b)]
    · have h := dist_triangle4 b.val (a b.val (hbK b)) (a (z b) (hz b)) (z b)
      rw [hz1 b, dist_comm (a (z b) (hz b)) (z b)] at h
      linarith [hclose _ (hbK b), hclose _ (hz b)]
    · have h := dist_triangle4 (y b) (a (y b) (hy b)) (a (z b) (hz b)) (z b)
      rw [dist_comm (a (z b) (hz b)) (z b)] at h
      linarith [hsep b hb, hclose _ (hy b), hclose _ (hz b)]
  obtain ⟨c, hc⟩ := htcol L hL
  have hnet (x : closure (Branch K)) :
      ∃ b ∈ s, dist x.val (a b.val (hbK b)) < η + e := by
    obtain ⟨b, hb⟩ := mem_iUnion.mp (hs x.property)
    obtain ⟨hbs, hxb⟩ := mem_iUnion.mp hb
    exact ⟨b, hbs, lt_of_le_of_lt (dist_triangle _ b.val _) (add_lt_add hxb (hclose _ _))⟩
  choose b hb hxb using hnet
  let f (x : X) := if h : x ∈ closure (Branch K)
      then c (a (b ⟨x, h⟩).val (hbK (b ⟨x, h⟩))) else 0
  refine ⟨f, ?_⟩
  intro v hv w hw' hEq
  simp only [f, dite_eq_left hv, dite_eq_left hw'] at hEq
  have hmid := hc _ (hm _ (hb ⟨v, hv⟩)) _ (hm _ (hb ⟨w, hw'⟩)) hEq
  have h := dist_triangle4 v (a (b ⟨v, hv⟩).val (hbK _))
    (a (b ⟨w, hw'⟩).val (hbK _)) w
  rw [dist_comm (a (b ⟨w, hw'⟩).val (hbK _)) w] at h
  have hηeq : 8 * η = S - T := by dsimp [η]; ring
  linarith [hxb ⟨v, hv⟩, hxb ⟨w, hw'⟩]

private theorem transfer {K L : Set X} {T e : ℝ} (h : Close K L e) (hc : Colour L T) :
    Colour K (T + 2 * e) := by
  classical
  choose a ha he using h
  obtain ⟨c, hc⟩ := hc
  refine ⟨fun x => if hx : x ∈ K then c (a x hx) else 0, ?_⟩
  intro x hx y hy hEq
  simp only [dite_eq_left hx, dite_eq_left hy] at hEq
  have hh := dist_triangle4 x (a x hx) (a y hy) y
  rw [dist_comm (a y hy) y] at hh
  linarith [hc _ (ha x hx) _ (ha y hy) hEq, he x hx, he y hy]

private theorem finite_upper {I : Type*} (s : Finset I) (d : I → ℝ) (hd : ∀ i, d i < 1) :
    ∃ S : ℝ, S < 1 ∧ ∀ i ∈ s, d i ≤ S := by
  classical
  induction s using Finset.induction_on with
  | empty => exact ⟨0, by norm_num, by simp⟩
  | @insert i s _ ih =>
    obtain ⟨S, hS, h⟩ := ih
    refine ⟨max (d i) S, max_lt (hd i) hS, ?_⟩
    intro j hj
    rcases Finset.mem_insert.mp hj with rfl | hj
    · exact le_max_left _ _
    · exact (h _ hj).trans (le_max_right _ _)

private theorem close_of_dist {K L : NonemptyCompacts X} {e : ℝ} (h : dist K L < e) :
    Close (K : Set X) L e := by
  intro x hx
  rw [NonemptyCompacts.dist_eq] at h
  exact Metric.exists_dist_lt_of_hausdorffDist_lt hx h
    (Metric.hausdorffEDist_ne_top_of_nonempty_of_bounded K.nonempty L.nonempty
      K.isCompact.isBounded L.isCompact.isBounded)

variable [CompactSpace X]

private theorem uniform_of_limits {C : Set (NonemptyCompacts X)}
    (h : ∀ K ∈ closure C, ∃ T < (1 : ℝ), Colour (K : Set X) T) :
    ∃ T < (1 : ℝ), ∀ K ∈ closure C, Colour (K : Set X) T := by
  classical
  have hh (K : closure C) : ∃ T < (1 : ℝ), Colour (K.val : Set X) T := h _ K.property
  choose T hT hc using hh
  let e (K : closure C) := (1 - T K) / 4
  let U (K : closure C) := Metric.ball K.val (e K)
  have hU : closure C ⊆ ⋃ K, U K := by
    intro K hK
    exact mem_iUnion.mpr ⟨⟨K, hK⟩, Metric.mem_ball_self (by dsimp [e]; linarith [hT ⟨K, hK⟩])⟩
  obtain ⟨s, hs⟩ := isClosed_closure.isCompact.elim_finite_subcover U
    (fun _ => Metric.isOpen_ball) hU
  obtain ⟨S, hS, hbound⟩ := finite_upper s (fun K => T K + 2 * e K)
    (fun K => by dsimp [e]; linarith [hT K])
  refine ⟨S, hS, ?_⟩
  intro K hK
  obtain ⟨L, hL⟩ := mem_iUnion.mp (hs hK)
  obtain ⟨hLs, hKL⟩ := mem_iUnion.mp hL
  obtain ⟨c, hc⟩ := transfer (close_of_dist hKL) (hc L)
  exact ⟨c, fun x hx y hy he => (hc x hx y hy he).trans (hbound L hLs)⟩

/-- The branch-extension theorem is an explicit hypothesis, applied to every actual limit.
Guarded witnesses are not selected independently in different nearby inputs. -/
theorem guarded_iff_uniform {C : Set (NonemptyCompacts X)}
    (extend : ∀ K ∈ closure C, (∃ S < (1 : ℝ), Colour (closure (Branch (K : Set X))) S) →
      ∃ T < (1 : ℝ), Colour (K : Set X) T) :
    (∃ T < (1 : ℝ), ∀ δ > 0, ∃ t < (1 : ℝ), ∀ K ∈ C, Colour (Guard (K : Set X) t δ) T)
      ↔ ∃ T < (1 : ℝ), ∀ K ∈ closure C, Colour (K : Set X) T := by
  constructor
  · rintro ⟨T, hT, hg⟩
    apply uniform_of_limits
    intro K hK
    apply extend K hK
    refine ⟨(T + 1) / 2, by linarith, colour_core (C := (fun L : NonemptyCompacts X => (L : Set X)) '' C)
      (K := (K : Set X)) (T := T) (S := (T + 1) / 2) (by linarith) isClosed_closure.isCompact ?_ ?_⟩
    · intro e he
      obtain ⟨L, hL, hk⟩ := Metric.mem_closure_iff.mp hK e he
      exact ⟨L, mem_image_of_mem _ hL, close_of_dist hk⟩
    · intro δ hδ
      obtain ⟨t, ht, h⟩ := hg δ hδ
      refine ⟨t, ht, ?_⟩
      rintro _ ⟨L, hL, rfl⟩
      exact h L hL
  · rintro ⟨T, hT, h⟩
    refine ⟨T, hT, fun δ _ => ⟨0, by norm_num, ?_⟩⟩
    intro K hK
    obtain ⟨c, hc⟩ := h K (subset_closure hK)
    exact ⟨c, fun x hx y hy he => hc x hx.1 y hy.1 he⟩

#print axioms Open5Guard.guarded_iff_uniform

end Open5Guard
