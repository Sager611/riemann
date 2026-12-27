import Space

/-! Compactness of the entire family gives a common slack, hence one T. -/
noncomputable section
namespace Three
open Set TopologicalSpace

def Paint (X : Set Pt) : Prop :=
  ∃ ε : ℝ, 0 < ε ∧ ∃ f : Pt → Fin 5, ∀ x ∈ X, ∀ y ∈ X, f x = f y → ε ≤ slack x y

def OpenPaint (X : Set Pt) (ε : ℝ) : Prop :=
  ∃ U : Fin 5 → Set Pt, (∀ i, IsOpen (U i)) ∧ X ⊆ ⋃ i, U i ∧
    ∀ i, ∀ x ∈ U i, ∀ y ∈ U i, ε < slack x y

lemma Paint.thicken {X : Set Pt} (h : Paint X) (hc : IsCompact X) :
    ∃ ε : ℝ, 0 < ε ∧ OpenPaint X ε := by
  obtain ⟨ε,hε,f,hf⟩ := h
  let C (i : Fin 5) := {x | x ∈ X ∧ f x = i}
  have aux (i : Fin 5) : ∃ U : Set Pt, IsOpen U ∧ C i ⊆ U ∧
      ∀ x ∈ U, ∀ y ∈ U, ε / 2 < slack x y := by
    have hk : IsCompact (closure (C i)) := hc.of_isClosed_subset isClosed_closure
      (closure_minimal (fun _ hx => hx.1) hc.isClosed)
    have hcl : IsClosed {p : Pt × Pt | ε ≤ slack p.1 p.2} := isClosed_le continuous_const (by fun_prop)
    have hs : closure (C i) ×ˢ closure (C i) ⊆ {p : Pt × Pt | ε ≤ slack p.1 p.2} := by
      rw [← closure_prod_eq]
      exact closure_minimal (fun p hp => hf _ hp.1.1 _ hp.2.1 (hp.1.2.trans hp.2.2.symm)) hcl
    have ho : IsOpen {p : Pt × Pt | ε / 2 < slack p.1 p.2} := isOpen_lt continuous_const (by fun_prop)
    obtain ⟨u,v,hu,hv,hsu,hsv,huv⟩ := generalized_tube_lemma hk hk ho
      (fun p hp => lt_of_lt_of_le (half_lt_self hε) (hs hp))
    exact ⟨u ∩ v, hu.inter hv, subset_closure.trans (subset_inter hsu hsv),
      fun x hx y hy => huv (a := (x,y)) ⟨hx.1,hy.2⟩⟩
  choose U hu hcu hg using aux
  exact ⟨ε/2, half_pos hε,U,hu,fun x hx => mem_iUnion.mpr ⟨f x,hcu _ ⟨hx,rfl⟩⟩,hg⟩

lemma uniform_slack (h : ∀ X, Model X → Paint X) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ X, Model X → OpenPaint X ε := by
  let I := {ε : ℝ // 0 < ε}
  let _ : Nonempty I := ⟨⟨1,one_pos⟩⟩
  let U (ε : I) := {K : Compacts Pt | OpenPaint K ε}
  have ho (ε : I) : IsOpen (U ε) := by
    rw [isOpen_iff_forall_mem_open]
    intro K hK
    obtain ⟨V,hV,hKV,hg⟩ := hK
    exact ⟨{K : Compacts Pt | (K : Set Pt) ⊆ ⋃ i, V i}, fun _ hs => ⟨V,hV,hs,hg⟩,
      Compacts.isOpen_subsets_of_isOpen (isOpen_iUnion hV),hKV⟩
  have hc : Cohort ⊆ ⋃ ε, U ε := by
    intro K hK
    obtain ⟨ε,hε,he⟩ := (h K hK).thicken K.isCompact
    exact mem_iUnion.mpr ⟨⟨ε,hε⟩,he⟩
  have anti {a b : I} (hab : a.val ≤ b.val) : U b ⊆ U a := by
    rintro K ⟨V,hV,hk,hg⟩
    exact ⟨V,hV,hk,fun i x hx y hy => hab.trans_lt (hg i x hx y hy)⟩
  have dir : Directed (· ⊆ ·) U := by
    intro i j
    rcases le_total i.val j.val with h' | h'
    · exact ⟨i,Subset.rfl,anti h'⟩
    exact ⟨j,anti h',Subset.rfl⟩
  obtain ⟨ε,hε⟩ := compact_cohort.elim_directed_cover U ho hc dir
  exact ⟨ε,ε.property,fun X hX => hε (a := ⟨X,hX.compact⟩) hX⟩

/-- Only the image and the exact slack identity matter to the final transfer. -/
def Frames : Prop :=
  ∀ K, AtThird K → ∃ p : E → Pt, Model (p '' K) ∧
    ∀ x ∈ K, ∀ y ∈ K, slack (p x) (p y) = 3 - 3 * dist x y ^ 2

theorem uniform_of_paint (fr : Frames) (h : ∀ X, Model X → Paint X) : UniformEndpoint := by
  obtain ⟨ε,hε,h⟩ := uniform_slack h
  let T := Real.sqrt (1 - ε / 3)
  have ht : T < 1 := (Real.sqrt_lt' one_pos).2 (by linarith)
  refine ⟨T,ht,?_⟩
  intro K hK
  obtain ⟨p,hp,he⟩ := fr K hK
  obtain ⟨U,_,hs,hg⟩ := h _ hp
  refine ⟨fun i => p ⁻¹' U i, ?_, ?_⟩
  · intro x hx
    obtain ⟨i,hi⟩ := mem_iUnion.mp (hs ⟨x,hx,rfl⟩)
    exact mem_iUnion.mpr ⟨i,hi⟩
  intro i
  apply Metric.diam_le_of_forall_dist_le (Real.sqrt_nonneg _)
  rintro x ⟨hx,hx'⟩ y ⟨hy,hy'⟩
  have hu := hg i (p x) hx (p y) hy
  rw [he _ hx' _ hy'] at hu
  exact Real.le_sqrt_of_sq_le (by linarith)

end Three
