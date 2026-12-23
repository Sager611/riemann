set_option autoImplicit false

open Set Metric TopologicalSpace Topology

namespace Open5Assembly

open Open5NullImage (E branch)

section Transport

variable {X : Type*} [MetricSpace X]

theorem branch_image {f : X → E} (hf : Isometry f) (K : Set X) :
    branch (f '' K) = f '' Open5Guard.Branch K := by
  ext p
  constructor
  · rintro ⟨⟨x, hx, rfl⟩, _, ⟨y, hy, rfl⟩, _, ⟨z, hz, rfl⟩, hxy, hxz, hne⟩
    refine ⟨x, ⟨hx, y, hy, z, hz, ?_, ?_, fun h => hne (congrArg f h)⟩, rfl⟩
    · simpa only [hf.dist_eq] using hxy
    · simpa only [hf.dist_eq] using hxz
  · rintro ⟨x, ⟨hx, y, hy, z, hz, hxy, hxz, hne⟩, rfl⟩
    refine ⟨mem_image_of_mem f hx, f y, mem_image_of_mem f hy, f z, mem_image_of_mem f hz,
      ?_, ?_, fun h => hne (hf.injective h)⟩
    · simpa only [hf.dist_eq] using hxy
    · simpa only [hf.dist_eq] using hxz

theorem colour_image_iff {f : X → E} (hf : Isometry f) (K : Set X) (T : ℝ) :
    Open5Guard.Colour (f '' K) T ↔ Open5Guard.Colour K T := by
  constructor
  · rintro ⟨c, hc⟩
    exact ⟨c ∘ f, fun x hx y hy he => (hf.dist_eq x y) ▸
      hc (f x) (mem_image_of_mem f hx) (f y) (mem_image_of_mem f hy) he⟩
  · classical
    rintro ⟨c, hc⟩
    let d (p : E) : Fin 5 := if hp : ∃ x, f x = p then c hp.choose else 0
    have hd (x : X) : d (f x) = c x := by
      have h : ∃ y, f y = f x := ⟨x, rfl⟩
      simp only [d, dite_eq_left h, hf.injective h.choose_spec]
    refine ⟨d, ?_⟩
    rintro _ ⟨x, hx, rfl⟩ _ ⟨y, hy, rfl⟩ he
    rw [hd x, hd y] at he
    rw [hf.dist_eq]
    exact hc x hx y hy he

theorem extend_closed_isometry {f : X → E} (hf : Isometry f) (hfc : IsClosedEmbedding f)
    {K : Set X} (hK : IsCompact K) (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1)
    (hcore : ∃ S < 1, Open5Guard.Colour (closure (Open5Guard.Branch K)) S) :
    ∃ T < 1, Open5Guard.Colour K T := by
  obtain ⟨S, hS, hc⟩ := hcore
  have he : core (f '' K) = f '' closure (Open5Guard.Branch K) := by
    rw [core, branch_image hf, ← hfc.closure_image_eq]
  have hle' : ∀ x ∈ f '' K, ∀ y ∈ f '' K, dist x y ≤ 1 := by
    rintro _ ⟨x, hx, rfl⟩ _ ⟨y, hy, rfl⟩
    rw [hf.dist_eq]
    exact hle x hx y hy
  have hcore' : Open5Guard.Colour (core (f '' K)) S := by
    rw [he]
    exact (colour_image_iff hf _ _).mpr hc
  obtain ⟨T, hT, h⟩ := compact_core_extension (hK.image hf.continuous) hle' ⟨S, hS, hcore'⟩
  exact ⟨T, hT, (colour_image_iff hf _ _).mp h⟩

theorem limit_unit {F : Set (NonemptyCompacts X)}
    (hF : ∀ L ∈ F, ∀ x ∈ (L : Set X), ∀ y ∈ (L : Set X), dist x y ≤ 1)
    (K : NonemptyCompacts X) (hK : K ∈ closure F) :
    ∀ x ∈ (K : Set X), ∀ y ∈ (K : Set X), dist x y ≤ 1 := by
  intro x hx y hy
  by_contra! h
  let e := (dist x y - 1) / 4
  have he : 0 < e := by dsimp [e]; linarith
  obtain ⟨L, hL, hKL⟩ := Metric.mem_closure_iff.mp hK e he
  rw [TopologicalSpace.NonemptyCompacts.dist_eq] at hKL
  have hfinite := Metric.hausdorffEDist_ne_top_of_nonempty_of_bounded
    K.nonempty L.nonempty K.isCompact.isBounded L.isCompact.isBounded
  obtain ⟨a, ha, hxa⟩ := Metric.exists_dist_lt_of_hausdorffDist_lt hx hKL hfinite
  obtain ⟨b, hb, hyb⟩ := Metric.exists_dist_lt_of_hausdorffDist_lt hy hKL hfinite
  have ht := dist_triangle4 x a b y
  rw [dist_comm b y] at ht
  dsimp [e] at hxa hyb
  linarith [hF L hL a ha b hb]

theorem guarded_compact_iff_uniform [CompactSpace X] {f : X → E}
    (hf : Isometry f) (hfc : IsClosedEmbedding f) {F : Set (NonemptyCompacts X)}
    (hF : ∀ L ∈ F, ∀ x ∈ (L : Set X), ∀ y ∈ (L : Set X), dist x y ≤ 1) :
    (∃ T < 1, ∀ δ > 0, ∃ t < (1 : ℝ), ∀ K ∈ F, Open5Guard.Colour (Open5Guard.Guard (K : Set X) t δ) T) ↔
      ∃ T < 1, ∀ K ∈ closure F, Open5Guard.Colour (K : Set X) T :=
  Open5Guard.guarded_iff_uniform
    (fun K hK => extend_closed_isometry hf hfc K.isCompact (limit_unit hF K hK))

end Transport

private theorem family_unit (K : NonemptyCompacts Open5Extension.Ball)
    (hK : K ∈ Open5Extension.Family) :
    ∀ x ∈ (K : Set Open5Extension.Ball), ∀ y ∈ (K : Set Open5Extension.Ball), dist x y ≤ 1 := by
  intro x hx y hy
  have hd : Metric.diam (Open5Extension.carrier K) = 1 := hK.2.1
  have hb : Bornology.IsBounded (Open5Extension.carrier K) :=
    (K.isCompact.image continuous_subtype_val).isBounded
  change dist (x : E) (y : E) ≤ 1
  exact (Metric.dist_le_diam_of_mem hb (mem_image_of_mem Subtype.val hx)
    (mem_image_of_mem Subtype.val hy)).trans hd.le

private theorem ball_closed_embedding : IsClosedEmbedding (Subtype.val : Open5Extension.Ball → E) :=
  isClosed_closedBall.isClosedEmbedding_subtypeVal

theorem p6_extension : Open5Extension.P6Extension :=
  fun K hK => extend_closed_isometry isometry_subtype_coe ball_closed_embedding
    K.isCompact (limit_unit family_unit K hK)

theorem p6_guarded_iff_uniform :
    (∃ T < 1, ∀ δ > 0, ∃ t < (1 : ℝ), ∀ K ∈ Open5Extension.Family,
      Open5Guard.Colour (Open5Guard.Guard (K : Set Open5Extension.Ball) t δ) T) ↔
    ∃ T < 1, ∀ K ∈ closure Open5Extension.Family,
      Open5Guard.Colour (K : Set Open5Extension.Ball) T :=
  guarded_compact_iff_uniform isometry_subtype_coe ball_closed_embedding family_unit

#print axioms extend_closed_isometry
#print axioms limit_unit
#print axioms guarded_compact_iff_uniform
#print axioms p6_extension
#print axioms p6_guarded_iff_uniform

end Open5Assembly
