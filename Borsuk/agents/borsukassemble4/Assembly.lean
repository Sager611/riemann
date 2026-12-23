import Mathlib.Topology.MetricSpace.Thickening

set_option autoImplicit false

open Set Metric TopologicalSpace
open scoped NNReal BigOperators Quaternion

namespace Open5Assembly

open Open5NullImage
open Open5Extension (MaxLabel)

abbrev core (K : Set E) : Set E := closure (branch K)

theorem core_subset {K : Set E} (hK : IsCompact K) : core K ⊆ K :=
  closure_minimal (fun _ hx => hx.1) hK.isClosed

section Fibres

variable {X : Type*} [MetricSpace X]

def fibre (B : Set X) (c : X → Fin 5) (i : Fin 5) : Set X :=
  closure {x ∈ B | c x = i}

@[simp] theorem fibre_empty (c : X → Fin 5) (i : Fin 5) : fibre ∅ c i = ∅ := by simp [fibre]

theorem fibre_short {B : Set X} {c : X → Fin 5} {T : ℝ}
    (hc : ∀ x ∈ B, ∀ y ∈ B, c x = c y → dist x y ≤ T) (i : Fin 5) :
    ∀ x ∈ fibre B c i, ∀ y ∈ fibre B c i, dist x y ≤ T := by
  let A : Set X := {x ∈ B | c x = i}
  have h : closure (A ×ˢ A) ⊆ {p : X × X | dist p.1 p.2 ≤ T} :=
    closure_minimal (fun p hp => hc p.1 hp.1.1 p.2 hp.2.1 (hp.1.2.trans hp.2.2.symm))
      (isClosed_le (continuous_fst.dist continuous_snd) continuous_const)
  rw [closure_prod_eq] at h
  exact fun x hx y hy => h (show (x, y) ∈ closure A ×ˢ closure A from ⟨hx, hy⟩)

noncomputable def bump (A : Set X) (r : ℝ) (x : X) : ℝ := by
  classical
  exact if A.Nonempty then max (1 - infDist x A / r) 0 else 0

@[simp] theorem bump_empty (r : ℝ) (x : X) : bump (∅ : Set X) r x = 0 := by
  simp [bump]

theorem bump_nonneg (A : Set X) (r : ℝ) (x : X) : 0 ≤ bump A r x := by
  classical
  by_cases h : A.Nonempty <;> simp [bump, h]

theorem bump_at_mem {A : Set X} {x : X} (hx : x ∈ A) (r : ℝ) : bump A r x = 1 := by
  have hn : A.Nonempty := ⟨x, hx⟩
  simp [bump, hn, infDist_zero_of_mem hx]

theorem near_of_bump_pos {A : Set X} {r : ℝ} (hr : 0 < r) {x : X}
    (h : 0 < bump A r x) : ∃ a ∈ A, dist x a < r := by
  classical
  by_cases hn : A.Nonempty
  · rw [bump, ite_eq_left hn, lt_max_iff] at h
    exact (infDist_lt_iff hn).1 ((div_lt_one hr).1 (by linarith [h.resolve_right (lt_irrefl _)]))
  · simp [bump, hn] at h

theorem bump_lipschitz (A : Set X) {r : ℝ} (hr : 0 < r) :
    LipschitzWith ⟨r⁻¹, inv_nonneg.mpr hr.le⟩ (bump A r) := by
  classical
  apply LipschitzWith.of_dist_le_mul
  intro x y
  by_cases hn : A.Nonempty
  · let L : ℝ≥0 := ⟨r⁻¹, inv_nonneg.mpr hr.le⟩
    have hmul : LipschitzWith L (fun x : X => r⁻¹ * infDist x A) := by
      apply LipschitzWith.of_dist_le_mul
      intro v w
      have hh := (lipschitz_infDist_pt A).dist_le_mul v w
      simp only [NNReal.coe_one, one_mul] at hh
      rw [Real.dist_eq, ← mul_sub, abs_mul, abs_of_nonneg (inv_nonneg.mpr hr.le), ← Real.dist_eq]
      exact mul_le_mul_of_nonneg_left hh (inv_nonneg.mpr hr.le)
    simpa only [bump, ite_eq_left hn, zero_add, div_eq_inv_mul] using
      ((((LipschitzWith.const (α := X) (1 : ℝ)).sub hmul).max_const 0).dist_le_mul x y)
  · simp only [bump, ite_eq_right hn, dist_self]
    exact mul_nonneg (inv_nonneg.mpr hr.le) dist_nonneg

theorem bump_separated {A : Set X} {r T : ℝ}
    (hr : 0 < r) (hT : T + 2 * r < 1)
    (hA : ∀ a ∈ A, ∀ b ∈ A, dist a b ≤ T)
    {x y : X} (hxy : dist x y = 1) (hx : 0 < bump A r x) : bump A r y = 0 := by
  by_contra hb
  obtain ⟨a, ha, hxa⟩ := near_of_bump_pos hr hx
  obtain ⟨b, hb', hyb⟩ := near_of_bump_pos hr
    (lt_of_le_of_ne (bump_nonneg A r y) (fun he => hb he.symm))
  have ht := dist_triangle4 x a b y
  rw [hxy, dist_comm b y] at ht
  linarith [hA a ha b hb']

theorem exists_bumps {B : Set E} {T : ℝ} (hT : T < 1) (hc : Open5Guard.Colour B T) :
    ∃ (h : E → Scores) (L : ℝ≥0), LipschitzWith L h ∧ (∀ x i, 0 ≤ h x i) ∧
      (∀ x ∈ B, ∃ i, h x i = 1) ∧
      (∀ x y, dist x y = 1 → ∀ i, 0 < h x i → h y i = 0) := by
  obtain ⟨c, hc⟩ := hc
  let r := (1 - T) / 4
  have hr : 0 < r := by dsimp [r]; linarith
  have hj : T + 2 * r < 1 := by dsimp [r]; linarith
  let h (x : E) (i : Fin 5) := bump (fibre B c i) r x
  let L : ℝ≥0 := ⟨r⁻¹, inv_nonneg.mpr hr.le⟩
  refine ⟨h, L, LipschitzWith.of_dist_le_mul ?_, fun _ _ => bump_nonneg _ _ _, ?_, ?_⟩
  · intro x y
    exact (dist_pi_le_iff (mul_nonneg L.coe_nonneg dist_nonneg)).2
      fun i => (bump_lipschitz (fibre B c i) hr).dist_le_mul x y
  · intro x hx
    have hmem : x ∈ fibre B c (c x) := subset_closure (by exact ⟨hx, rfl⟩)
    exact ⟨c x, bump_at_mem hmem r⟩
  · intro x y hxy i hi
    exact bump_separated hr hj (fibre_short hc i) hxy hi

end Fibres

theorem endpoint_at {K : Set E} (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1)
    {x y : E} (hx : x ∈ K) (hy : y ∈ K) (hd : dist x y = 1) :
    x - y ∈ directions K ∧ endpoint K (x - y) = x := by
  let u : directions K := ⟨x - y, ⟨(x, y), ⟨⟨hx, hy⟩, hd⟩, rfl⟩⟩
  have hu := edgeOf_spec u
  refine ⟨u.property, ?_⟩
  change fill (fun v : directions K => (edgeOf v).1) (u : E) = x
  rw [fill_coe]
  apply Open5Extension.ordered_endpoint_unique hu.1.2 hd
    (hle _ hu.1.1.1 _ hy) (hle _ hx _ hu.1.1.2)
  exact hu.2

private theorem weights_pos {a : E} (ha : a ∈ weightBox) (i : Fin 5) :
    0 < weights a i := by
  refine Fin.lastCases ?_ (fun j => ?_) i
  · simp only [weights, Fin.snoc_last]; norm_num
  · have hj : a j ∈ Ioo (1 : ℝ) 2 := mem_iInter.mp ha j
    simpa only [weights, Fin.snoc_castSucc] using zero_lt_one.trans hj.1

theorem exists_maxLabel (v : Scores) : ∃ i, MaxLabel v i := by
  obtain ⟨i, _, hi⟩ := Finset.exists_max_image Finset.univ v Finset.univ_nonempty
  exact ⟨i, fun j => hi j (Finset.mem_univ _)⟩

theorem positive_max {v : meanZero} (hn : v ≠ 0) {i : Fin 5} (hi : MaxLabel v.val i) :
    0 < v.val i := by
  by_contra! h
  have hneg (j : Fin 5) : 0 ≤ -v.val j := neg_nonneg.mpr ((hi j).trans h)
  have hs : ∑ j : Fin 5, -v.val j = 0 := by
    rw [Finset.sum_neg_distrib, show ∑ j, v.val j = 0 from v.property, neg_zero]
  apply hn
  apply Subtype.ext
  funext j
  have hj := Finset.single_le_sum (f := fun k : Fin 5 => -v.val k)
    (fun k _ => hneg k) (Finset.mem_univ j)
  rw [hs] at hj
  change v.val j = 0
  linarith [hneg j]

theorem separated_center {p q : Scores} (hq : ∀ i, 0 ≤ q i) (hp : ∃ i, 0 < p i)
    (hsep : ∀ i, 0 < p i → q i = 0) (hnc : ¬ ∃ c : ℝ, ∀ i, p i = c) :
    centerScores (p - q) ≠ 0 ∧
      ∀ i, MaxLabel (centerScores (p - q)).val i ↔ MaxLabel p i := by
  refine ⟨?_, fun i => (center_maxLabels (p - q) i).trans
    (Open5Extension.maxLabel_sub_iff hq hp hsep)⟩
  intro hz
  let c := (∑ j, (p - q) j) / 5
  have he (j : Fin 5) : p j - q j = c := by
    have hj := congrArg (fun v : meanZero => v.val j) hz
    change p j - q j - c = 0 at hj
    exact sub_eq_zero.mp hj
  obtain ⟨k, hk⟩ := hp
  have hc : 0 < c := by rw [← he k, hsep k hk, sub_zero]; exact hk
  have hpos (j : Fin 5) : 0 < p j := by linarith [he j, hq j]
  exact hnc ⟨c, fun j => by simpa only [hsep j (hpos j), sub_zero] using he j⟩

def incident (K : Set E) : Set E :=
  directions K ∩ {u | endpoint K u ∈ core K ∨ endpoint K (-u) ∈ core K}

@[simp] theorem incident_of_empty_core {K : Set E} (h : core K = ∅) : incident K = ∅ := by
  simp [incident, h]

private theorem reverse_endpoint_continuousOn {K : Set E}
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) :
    ContinuousOn (fun u => endpoint K (-u)) (directions K) :=
  (endpoint_lipschitz hle).continuousOn.comp continuous_neg.continuousOn directions_neg

theorem incident_compact {K : Set E} (hK : IsCompact K)
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) : IsCompact (incident K) := by
  have hD := directions_compact hK
  have hC := isClosed_closure (s := branch K)
  have hfirst := (endpoint_lipschitz hle).continuousOn.preimage_isClosed_of_isClosed hD.isClosed hC
  have hsecond := (reverse_endpoint_continuousOn hle).preimage_isClosed_of_isClosed hD.isClosed hC
  refine hD.of_isClosed_subset ?_ inter_subset_left
  change IsClosed (directions K ∩ (endpoint K ⁻¹' core K ∪ (fun u => endpoint K (-u)) ⁻¹' core K))
  rw [inter_union_distrib_left]
  exact hfirst.union hsecond

theorem incident_neg {K : Set E} : MapsTo (fun u : E => -u) (incident K) (incident K) := by
  intro u hu
  refine ⟨directions_neg hu.1, ?_⟩
  change endpoint K (-u) ∈ core K ∨ endpoint K (-(-u)) ∈ core K
  rw [neg_neg]
  exact Or.symm hu.2

theorem field_at_branch {K : Set E} {a : E} {h : E → Scores}
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) (ha : a ∈ weightBox)
    (hn : ∀ x i, 0 ≤ h x i) (hc : ∀ x ∈ core K, ∃ i, h x i = 1)
    (hs : ∀ x y, dist x y = 1 → ∀ i, 0 < h x i → h y i = 0)
    (hw : ∀ x ∈ core K, ¬ ∃ c : ℝ, ∀ i, weights a i * h x i = c)
    {x y : E} (hx : x ∈ core K) (hxK : x ∈ K) (hy : y ∈ K) (hd : dist x y = 1) :
    field K a h (x - y) ≠ 0 ∧
      ∀ i, MaxLabel (field K a h (x - y)).val i ↔ MaxLabel (weightScores a (h x)) i := by
  rw [field, (endpoint_at hle hxK hy hd).2, neg_sub,
    (endpoint_at hle hy hxK (dist_comm y x ▸ hd)).2]
  apply separated_center
  · exact fun i => mul_nonneg (weights_pos ha i).le (hn y i)
  · obtain ⟨i, hi⟩ := hc x hx
    refine ⟨i, ?_⟩
    change 0 < weights a i * h x i
    rw [hi, mul_one]
    exact weights_pos ha i
  · intro i hi
    change 0 < weights a i * h x i at hi
    change weights a i * h y i = 0
    rw [hs x y hd i (pos_of_mul_pos_right hi (weights_pos ha i).le), mul_zero]
  · exact hw x hx

theorem exists_incident_margin {K : Set E} {G : E → meanZero}
    (hK : IsCompact K) (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1)
    (hG : ContinuousOn G (directions K)) (hn : ∀ u ∈ incident K, G u ≠ 0) :
    ∃ m : ℝ, 0 < m ∧ (∀ u ∈ incident K, m ≤ ‖G u‖) ∧
      ∀ u ∈ incident K, ∃ i, MaxLabel (G u).val i ∧ 0 < (G u).val i := by
  have hmax (u : E) (hu : u ∈ incident K) : ∃ i, MaxLabel (G u).val i ∧ 0 < (G u).val i := by
    obtain ⟨i, hi⟩ := exists_maxLabel (G u).val
    exact ⟨i, hi, positive_max (hn u hu) hi⟩
  by_cases hne : (incident K).Nonempty
  · obtain ⟨v, hv, hmin⟩ := (incident_compact hK hle).exists_isMinOn hne
      (hG.norm.mono inter_subset_left)
    exact ⟨‖G v‖, norm_pos_iff.mpr (hn v hv), fun _ hu => hmin hu, hmax⟩
  · exact ⟨1, zero_lt_one, fun u hu => (hne ⟨u, hu⟩).elim, hmax⟩

private theorem continuous_rotate (p : E) : Continuous (fun u : E => rotate u p) := by
  let e : ℍ ≃ₗᵢ[ℝ] E := Quaternion.linearIsometryEquivTuple
  change Continuous (fun u : E => e (e.symm u * e.symm p))
  exact e.continuous.comp (e.symm.continuous.mul continuous_const)

/-- Actual global scores, nonvanishing after a relative perturbation; every branch tie survives. -/
theorem exists_score_field {K : Set E} (hK : IsCompact K)
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1)
    (hcore : ∃ T < 1, Open5Guard.Colour (core K) T) :
    ∃ (f : E → Scores) (g : E → meanZero), ContinuousOn g (directions K) ∧
      (∀ u, g (-u) = -g u) ∧ (∀ u ∈ directions K, g u ≠ 0) ∧
      ∀ x ∈ core K, ∀ y ∈ K, dist x y = 1 →
        ∀ i, MaxLabel (g (x - y)).val i ↔ MaxLabel (f x) i := by
  obtain ⟨T, hT, hc⟩ := hcore
  obtain ⟨h, L, hh, hn, hc', hs⟩ := exists_bumps hT hc
  obtain ⟨a, ha, hw⟩ := exists_branch_weights hK hle hh.lipschitzOnWith hc'
  let G := field K a h
  have hf {x y : E} (hx : x ∈ core K) (hy : y ∈ K) (hd : dist x y = 1) :=
    field_at_branch hle ha hn hc' hs hw hx (core_subset hK hx) hy hd
  have hinc (u : E) (hu : u ∈ incident K) : G u ≠ 0 := by
    obtain ⟨⟨⟨x, y⟩, ⟨⟨hx, hy⟩, hd⟩, rfl⟩, hb⟩ := hu
    change dist x y = 1 at hd
    have hd' : dist y x = 1 := (dist_comm y x).trans hd
    change endpoint K (x - y) ∈ core K ∨ endpoint K (-(x - y)) ∈ core K at hb
    rw [(endpoint_at hle hx hy hd).2, neg_sub, (endpoint_at hle hy hx hd').2] at hb
    rcases hb with bx | by'
    · exact (hf bx hy hd).1
    · intro hz
      have hh' := field_odd K a h (x - y)
      change G (-(x - y)) = -G (x - y) at hh'
      rw [hz, neg_zero, neg_sub] at hh'
      exact (hf by' hx hd').1 hh'
  obtain ⟨_, hG⟩ := field_lipschitz hle a hh
  obtain ⟨m, hm, hmin, _⟩ := exists_incident_margin hK hle hG.continuousOn hinc
  obtain ⟨p, _, hp, hfix⟩ := exists_relative_cutoff_perturbation (directions_compact hK)
    (directions_subset_sphere K) isOpen_univ (Set.univ_nonempty : (Set.univ : Set E).Nonempty) hG hm
  let χ := relativeCutoff G m
  let g := perturb G χ p
  obtain ⟨_, hχ⟩ := relativeCutoff_lipschitz hG m
  have hcont : ContinuousOn g (directions K) := hG.continuousOn.add
    (hχ.continuousOn.smul (meanZeroCoordinates.continuous.comp (continuous_rotate p)).continuousOn)
  refine ⟨fun x => weightScores a (h x), g, hcont, ?_, hp, ?_⟩
  · intro u
    exact perturb_odd (field_odd K a h u) (by simp only [χ, relativeCutoff, G, field_odd, norm_neg])
  · intro x hx y hy hd i
    have he := endpoint_at hle (core_subset hK hx) hy hd
    have hu : x - y ∈ incident K := ⟨he.1, Or.inl (by rw [he.2]; exact hx)⟩
    have hfixed : g (x - y) = G (x - y) := hfix _ ((by linarith : m / 2 ≤ m).trans (hmin _ hu))
    rw [hfixed]
    exact (hf hx hy hd).2 i

def labelDirections (K : Set E) (g : E → meanZero) (i : Fin 5) : Set E :=
  directions K ∩ {u | MaxLabel (g u).val i}

noncomputable def labelSites (K : Set E) (g : E → meanZero) (i : Fin 5) : Set E :=
  endpoint K '' labelDirections K g i

theorem labelSites_compact {K : Set E} (hK : IsCompact K) {g : E → meanZero}
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) (hg : ContinuousOn g (directions K)) (i : Fin 5) :
    IsCompact (labelSites K g i) := by
  have hD := directions_compact hK
  have hcoord (j : Fin 5) : ContinuousOn (fun u => (g u).val j) (directions K) :=
    ((continuous_apply j).comp continuous_subtype_val).comp_continuousOn hg
  have hclosed (j : Fin 5) :
      IsClosed (directions K ∩ {u | (g u).val j ≤ (g u).val i}) := by
    convert ((hcoord j).sub (hcoord i)).preimage_isClosed_of_isClosed hD.isClosed
      (isClosed_Iic (a := (0 : ℝ))) using 1
    ext u
    simp
  have hU : labelDirections K g i = ⋂ j, directions K ∩ {u | (g u).val j ≤ (g u).val i} := by
    ext u
    constructor
    · exact fun hu => mem_iInter.mpr fun j => ⟨hu.1, hu.2 j⟩
    · intro hu
      exact ⟨(mem_iInter.mp hu 0).1, fun j => (mem_iInter.mp hu j).2⟩
  have hc := hD.of_isClosed_subset (hU ▸ isClosed_iInter hclosed) (show labelDirections K g i ⊆
    directions K from inter_subset_left)
  exact hc.image_of_continuousOn ((endpoint_lipschitz hle).continuousOn.mono inter_subset_left)

theorem labelSites_subset {K : Set E} {g : E → meanZero}
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) (i : Fin 5) : labelSites K g i ⊆ K := by
  rintro _ ⟨u, ⟨⟨⟨x, y⟩, ⟨⟨hx, hy⟩, hd⟩, rfl⟩, _⟩, rfl⟩
  rw [(endpoint_at hle hx hy hd).2]
  exact hx

theorem unit_in_labelSites {K : Set E} {g : E → meanZero}
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) {x y : E}
    (hx : x ∈ K) (hy : y ∈ K) (hd : dist x y = 1) : x ∈ ⋃ i, labelSites K g i := by
  have hu := endpoint_at hle hx hy hd
  obtain ⟨i, hi⟩ := exists_maxLabel (g (x - y)).val
  exact mem_iUnion.mpr ⟨i, x - y, ⟨hu.1, hi⟩, hu.2⟩

theorem label_every_partner {K : Set E} {f : E → Scores} {g : E → meanZero}
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1)
    (hf : ∀ x ∈ core K, ∀ y ∈ K, dist x y = 1 →
      ∀ i, MaxLabel (g (x - y)).val i ↔ MaxLabel (f x) i)
    {i : Fin 5} {x y : E} (hx : x ∈ labelSites K g i) (hy : y ∈ K) (hd : dist x y = 1) :
    MaxLabel (g (x - y)).val i := by
  obtain ⟨u, ⟨⟨⟨v, z⟩, ⟨⟨hv, hz⟩, hvz⟩, rfl⟩, hmax⟩, he⟩ := hx
  have hvx : v = x := (endpoint_at hle hv hz hvz).2.symm.trans he
  subst v
  by_cases hb : x ∈ core K
  · exact (hf x hb y hy hd i).mpr ((hf x hb z hz hvz i).mp hmax)
  · have heq : y = z := by
      by_contra hne
      exact hb (subset_closure (show x ∈ branch K from ⟨hv, y, hy, z, hz, hd, hvz, hne⟩))
    rw [heq]
    exact hmax

theorem labelSites_short {K : Set E} {f : E → Scores} {g : E → meanZero}
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1)
    (ho : ∀ u, g (-u) = -g u) (hn : ∀ u ∈ directions K, g u ≠ 0)
    (hf : ∀ x ∈ core K, ∀ y ∈ K, dist x y = 1 →
      ∀ i, MaxLabel (g (x - y)).val i ↔ MaxLabel (f x) i)
    (i : Fin 5) : ∀ x ∈ labelSites K g i, ∀ y ∈ labelSites K g i, dist x y < 1 := by
  intro x hx y hy
  have hxK := labelSites_subset hle i hx
  have hyK := labelSites_subset hle i hy
  refine lt_of_le_of_ne (hle x hxK y hyK) ?_
  intro hd
  have hxL := label_every_partner hle hf hx hyK hd
  have hyL := label_every_partner hle hf hy hxK ((dist_comm y x).trans hd)
  rw [← neg_sub x y, ho] at hyL
  have hne := hn _ (endpoint_at hle hxK hyK hd).1
  exact Open5Extension.no_double_max (g (x - y)).property (fun h => hne (Subtype.ext h))
    ⟨hxL, hyL⟩

section Absorption

variable {X : Type*} [MetricSpace X]

theorem compact_pair_cutoff {A B : Set X} (hA : IsCompact A) (hB : IsCompact B)
    (h : ∀ x ∈ A, ∀ y ∈ B, dist x y < 1) :
    ∃ T < 1, ∀ x ∈ A, ∀ y ∈ B, dist x y ≤ T := by
  by_cases hn : (A ×ˢ B).Nonempty
  · obtain ⟨p, hp, hm⟩ := (hA.prod hB).exists_isMaxOn hn
      (continuous_fst.dist continuous_snd).continuousOn
    exact ⟨dist p.1 p.2, h p.1 hp.1 p.2 hp.2, fun x hx y hy => hm (show (x, y) ∈ A ×ˢ B from ⟨hx, hy⟩)⟩
  · exact ⟨0, zero_lt_one, fun x hx y hy => (hn ⟨(x, y), hx, hy⟩).elim⟩

theorem absorb_remainder {K : Set X} {A : Fin 5 → Set X} (hK : IsCompact K)
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1)
    (hA : ∀ i, IsCompact (A i))
    (hs : ∀ i, ∀ x ∈ A i, ∀ y ∈ A i, dist x y < 1)
    (he : ∀ x ∈ K, (∃ y ∈ K, dist x y = 1) → x ∈ ⋃ i, A i) :
    ∃ T < 1, Open5Guard.Colour K T := by
  classical
  have hcut (i : Fin 5) := compact_pair_cutoff (hA i) (hA i) (hs i)
  choose t ht hb using hcut
  obtain ⟨i, _, hi⟩ := Finset.exists_max_image Finset.univ t Finset.univ_nonempty
  let r := (1 - t i) / 4
  have hr : 0 < r := by dsimp [r]; linarith [ht i]
  have hmargin : t i + 2 * r < 1 := by dsimp [r]; linarith [ht i]
  let R := K \ ⋃ j, thickening r (A j)
  have hR : IsCompact R := hK.diff (isOpen_iUnion fun _ => isOpen_thickening)
  have hRshort : ∀ x ∈ R, ∀ y ∈ K, dist x y < 1 := by
    intro x hx y hy
    refine lt_of_le_of_ne (hle x hx.1 y hy) ?_
    intro hxy
    obtain ⟨j, hj⟩ := mem_iUnion.mp (he x hx.1 ⟨y, hy, hxy⟩)
    exact hx.2 (mem_iUnion.mpr ⟨j, mem_thickening_iff.mpr
      ⟨x, hj, by simpa only [dist_self] using hr⟩⟩)
  obtain ⟨s, hs', hRs⟩ := compact_pair_cutoff hR hK hRshort
  let c (x : X) : Fin 5 := if hx : ∃ j, x ∈ thickening r (A j) then hx.choose else 0
  have hmem {x : X} (hx : x ∈ K) : x ∈ R ∨ x ∈ thickening r (A (c x)) := by
    by_cases h : ∃ j, x ∈ thickening r (A j)
    · exact Or.inr (by simpa only [c, dite_eq_left h] using h.choose_spec)
    · exact Or.inl ⟨hx, fun hm => h (mem_iUnion.mp hm)⟩
  refine ⟨max (t i + 2 * r) s, max_lt hmargin hs', c, ?_⟩
  intro x hx y hy heq
  rcases hmem hx with hxR | hxA
  · exact (hRs x hxR y hy).trans (le_max_right _ _)
  rcases hmem hy with hyR | hyA
  · exact ((dist_comm x y).trans_le (hRs y hyR x hx)).trans (le_max_right _ _)
  rw [← heq] at hyA
  obtain ⟨a, ha, hxa⟩ := mem_thickening_iff.mp hxA
  obtain ⟨b, hb', hyb⟩ := mem_thickening_iff.mp hyA
  have h := dist_triangle4 x a b y
  rw [dist_comm b y] at h
  have hh := (hb _ a ha b hb').trans (hi (c x) (Finset.mem_univ _))
  exact le_trans (show dist x y ≤ t i + 2 * r by linarith) (le_max_left _ _)

end Absorption

theorem compact_core_extension {K : Set E} (hK : IsCompact K)
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1)
    (hcore : ∃ T < 1, Open5Guard.Colour (core K) T) :
    ∃ T < 1, Open5Guard.Colour K T := by
  obtain ⟨f, g, hg, ho, hn, hf⟩ := exists_score_field hK hle hcore
  exact absorb_remainder hK hle (labelSites_compact hK hle hg)
    (labelSites_short hle ho hn hf) (fun _ hx ⟨y, hy, hd⟩ => unit_in_labelSites hle hx hy hd)

theorem compact_five_cover {K : Set E} (hK : IsCompact K)
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1)
    (hcore : ∃ T < 1, Open5Guard.Colour (core K) T) :
    ∃ T < 1, ∃ A : Fin 5 → Set E, K = ⋃ i, A i ∧
      ∀ i, IsCompact (A i) ∧ ∀ x ∈ A i, ∀ y ∈ A i, dist x y ≤ T := by
  obtain ⟨T, hT, c, hc⟩ := compact_core_extension hK hle hcore
  have hsub (i : Fin 5) : fibre K c i ⊆ K := closure_minimal inter_subset_left hK.isClosed
  refine ⟨T, hT, fibre K c, ?_, fun i =>
    ⟨hK.of_isClosed_subset isClosed_closure (hsub i), fibre_short hc i⟩⟩
  exact subset_antisymm (fun x hx => mem_iUnion.mpr ⟨c x, subset_closure
    (show x ∈ {y ∈ K | c y = c x} from ⟨hx, rfl⟩)⟩) (iUnion_subset hsub)

theorem compact_empty_core_extension {K : Set E} (hK : IsCompact K)
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) (h : core K = ∅) :
    ∃ T < 1, Open5Guard.Colour K T :=
  compact_core_extension hK hle ⟨0, zero_lt_one, by simp [h, Open5Guard.Colour]⟩

#print axioms fibre_short
#print axioms bump_empty
#print axioms exists_bumps
#print axioms endpoint_at
#print axioms positive_max
#print axioms field_at_branch
#print axioms incident_compact
#print axioms exists_incident_margin
#print axioms exists_score_field
#print axioms labelSites_compact
#print axioms labelSites_short
#print axioms absorb_remainder
#print axioms compact_core_extension
#print axioms compact_five_cover
#print axioms compact_empty_core_extension

end Open5Assembly
