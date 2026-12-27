import Outside

namespace Three

open _root_.Three.Dense in
theorem dense : DenseCase := by
  intro X m hi hj
  have s : Split X := ⟨m,hi,hj⟩
  obtain ⟨a,ha,ha',hmax⟩ := well_away s
  obtain ⟨w,hw⟩ := buffer s (show 0 < a/50 by positivity)
  obtain ⟨B,hB⟩ := tail s
  obtain ⟨f,pf,ht,r,hr,hf⟩ := hB w hw.pos
  obtain ⟨ε,hε,h⟩ := inks s ha ha' hw pf ht hr hf
  have chooseInk (x : Pt) : ∃ q, x ∈ X → Use f B a x q := by
    by_cases hx : x ∈ X
    · by_cases cx : Core x
      · exact ⟨_,fun _ => .core cx⟩
      by_cases sp : Spare x
      · exact ⟨_,fun _ => .spare sp⟩
      rcases le_total x.rad (a/50) with l|l
      · exact ⟨_,fun _ => .wide (wide (m.good _ hx) cx sp (by linarith)) l⟩
      exact ⟨_,fun _ => .large l (hmax _ hx (.inr sp))⟩
    exact ⟨none, fun h' => (hx h').elim⟩
  choose q hq using chooseInk
  let e : Ink ≃ Fin 5 := Fintype.equivFinOfCardEq (by decide)
  refine ⟨ε,hε,fun x => e (q x),?_⟩
  intro x hx y hy he
  exact h _ hx _ hy (q y) ((e.injective he) ▸ hq x hx) (hq y hy)

/-- Uniform three-contact endpoint. The diameter bound T precedes the compact set. -/
theorem uniform_endpoint : UniformEndpoint := sufficient dense

/-- Route6.Open3 restricted to R² = 1/3. -/
theorem endpoint : Endpoint := uniform_endpoint.endpoint

#print axioms dense
#print axioms uniform_endpoint
#print axioms endpoint

end Three
