import Mathlib.Topology.MetricSpace.Thickening

set_option autoImplicit false

open Set Metric

namespace Q8Kernel

private theorem prod_thickening_subset {P : Type*} [MetricSpace P] (r : ℝ) (F : Set P) :
    thickening r F ×ˢ thickening r F ⊆ thickening r (F ×ˢ F) := by
  intro p hp
  obtain ⟨x, hx, hpx⟩ := (mem_thickening_iff_exists_edist_lt F p.1).mp hp.1
  obtain ⟨y, hy, hpy⟩ := (mem_thickening_iff_exists_edist_lt F p.2).mp hp.2
  exact (mem_thickening_iff_exists_edist_lt (F ×ˢ F) p).mpr
    ⟨(x, y), ⟨hx, hy⟩, by simpa only [Prod.edist_eq, sup_lt_iff] using And.intro hpx hpy⟩

/-- Compact two-sign extension when no dedicated conflict lies entirely in the core.
F is the forced-contact core set; G is the forced-dedicated core set. -/
theorem core_cover_iff {P : Type*} [MetricSpace P] (F G : Set P) (CC : Set (P × P))
    (hF : IsCompact F) (hG : IsClosed G) (hCC : IsClosed CC) :
    (∃ C D : Set P, IsClosed C ∧ IsClosed D ∧ C ∪ D = univ ∧
      Disjoint F D ∧ Disjoint G C ∧ Disjoint (C ×ˢ C) CC) ↔
      Disjoint F G ∧ Disjoint (F ×ˢ F) CC := by
  constructor
  · rintro ⟨C, D, -, -, hcov, hFD, hGC, hC⟩
    have hFC : F ⊆ C := by
      intro x hx
      rcases (show x ∈ C ∪ D by rw [hcov]; trivial) with hc | hd
      · exact hc
      · exact (Set.disjoint_left.mp hFD hx hd).elim
    exact ⟨hGC.symm.mono_left hFC, hC.mono_left (prod_mono hFC hFC)⟩
  · rintro ⟨hFG, hC⟩
    obtain ⟨r₁, hr₁, h₁⟩ := hF.exists_cthickening_subset_open hG.isOpen_compl
      (disjoint_left.mp hFG)
    obtain ⟨r₂, hr₂, h₂⟩ := (hF.prod hF).exists_cthickening_subset_open hCC.isOpen_compl
      (disjoint_left.mp hC)
    let r := min r₁ r₂
    let U := thickening r F
    have hU : F ⊆ U := self_subset_thickening (lt_min hr₁ hr₂) F
    have hUG : closure U ⊆ Gᶜ :=
      (closure_mono (thickening_mono (min_le_left r₁ r₂) F)).trans
        ((closure_thickening_subset_cthickening r₁ F).trans h₁)
    have hUC : closure U ×ˢ closure U ⊆ CCᶜ := by
      rw [← closure_prod_eq]
      exact (closure_mono ((prod_thickening_subset r F).trans
        (thickening_mono (min_le_right r₁ r₂) (F ×ˢ F)))).trans
        ((closure_thickening_subset_cthickening r₂ (F ×ˢ F)).trans h₂)
    refine ⟨closure U, Uᶜ, isClosed_closure, isOpen_thickening.isClosed_compl,
      ?_, disjoint_left.mpr (fun _ hf hd ↦ hd (hU hf)),
      (disjoint_left.mpr hUG).symm, disjoint_left.mpr hUC⟩
    exact eq_univ_of_forall (fun x ↦ by
      by_cases hx : x ∈ U
      · exact Or.inl (subset_closure hx)
      · exact Or.inr hx)

variable {P H : Type*} [MetricSpace P] [MetricSpace H]

/-- Projection of a cross-conflict over a set of exterior sites with a chosen sign. -/
def trace (R : Set (P × H)) (B : Set H) : Set P :=
  Prod.fst '' ((univ ×ˢ B) ∩ R)

theorem trace_compact [CompactSpace P] {R : Set (P × H)} {B : Set H}
    (hR : IsClosed R) (hB : IsCompact B) : IsCompact (trace R B) :=
  ((isCompact_univ.prod hB).inter_right hR).image continuous_fst

/-- Fixed compact exterior signs admit a compact core extension iff the two
projected forced sets avoid each other and the core contact conflicts. -/
theorem exterior_extension [CompactSpace P] (Q : Set P) (CC : Set (P × P))
    (crossC crossD : Set (P × H)) (Cₕ Dₕ : Set H) (hQ : IsCompact Q)
    (hCC : IsClosed CC) (hC : IsClosed crossC) (hD : IsClosed crossD)
    (hCₕ : IsCompact Cₕ) (hDₕ : IsCompact Dₕ) :
    let F := Q ∪ trace crossD Dₕ
    let G := trace crossC Cₕ
    (∃ C D : Set P, IsCompact C ∧ IsCompact D ∧ C ∪ D = univ ∧
      Disjoint Q D ∧ Disjoint (C ×ˢ C) CC ∧
      Disjoint (C ×ˢ Cₕ) crossC ∧ Disjoint (D ×ˢ Dₕ) crossD) ↔
      Disjoint F G ∧ Disjoint (F ×ˢ F) CC := by
  dsimp only
  have hcpt := trace_compact hC hCₕ
  have hdpt := trace_compact hD hDₕ
  rw [← core_cover_iff _ _ _ (hQ.union hdpt) hcpt.isClosed hCC]
  have equiv (R : Set (P × H)) (B : Set H) (A : Set P) :
      Disjoint (A ×ˢ B) R ↔ Disjoint (trace R B) A := by
    constructor
    · intro hr
      rw [Set.disjoint_left]
      rintro x ⟨⟨p, h⟩, ⟨⟨-, hh⟩, hR⟩, hx⟩ hxA
      subst x
      exact Set.disjoint_left.mp hr ⟨hxA, hh⟩ hR
    · intro hr
      rw [Set.disjoint_left]
      rintro ⟨p, h⟩ ⟨hp, hh⟩ hR
      exact Set.disjoint_left.mp hr ⟨(p, h), ⟨⟨mem_univ _, hh⟩, hR⟩, rfl⟩ hp
  simp only [equiv, disjoint_union_left]
  constructor
  · rintro ⟨C, D, hCc, hDc, hcov, hq, hcc, hc, hd⟩
    exact ⟨C, D, hCc.isClosed, hDc.isClosed, hcov, ⟨hq, hd⟩, hc, hcc⟩
  · rintro ⟨C, D, hc, hd, hcov, ⟨hq, htd⟩, htc, hcc⟩
    exact ⟨C, D, hc.isCompact, hd.isCompact, hcov, hq, hcc, htc, htd⟩

#print axioms core_cover_iff
#print axioms exterior_extension

end Q8Kernel
