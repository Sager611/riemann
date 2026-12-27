import Rows

/-! The finite Boolean assertion whose truth implies OSI for one mass band. -/
namespace Three.Cert

variable {a : Data} {b : Band} {μ : ℝ}

@[simp] lemma mem_ids (i : Ix) : i ∈ ids := by simp [ids]
@[simp] lemma mem_earlier {j i : Ix} : j ∈ earlier i ↔ j < i := by simp [earlier]

theorem row_spec (hv : verify b a = true) (hμ : 1 ≤ μ) (hm : μ ≤ 3/2)
    (hb : b.Contains μ) : ∃ n, ∃ r : Row n, r.OSI μ := by
  simp only [verify, Bool.and_eq_true, List.all_eq_true] at hv
  have mesh' (i : Ix) := hv.1.2 i (mem_ids i)
  simp only [mesh, Bool.and_eq_true, List.all_eq_true, Bool.or_eq_true, decide_eq_true_eq,
    List.any_eq_true, mem_earlier] at mesh'
  have ok (i : Ix) := (mesh' i).1.1
  have ord (i j : Ix) (h : j < i) := (mesh' i).1.2 j h
  have he := Entry.end_spec (ok (Fin.last 46)) hv.1.1
  let r : Row 46 :=
    ⟨fun i => (a i).axis, fun i => (a i).L, fun i => Entry.sq (ok i),
    fun i => (Entry.safe (ok i)).down,
    fun j i h => Entry.ordered (ok i) (ok j) (ord i j h), he.1⟩
  refine ⟨46,r,he.2,?_⟩
  intro i t ht hprev
  obtain ⟨sub, hs⟩ := mode ht
  have hi : History (a i).axis μ t (dirs a i) := by
    intro f hf
    obtain ⟨j,hj,rfl⟩ := List.mem_map.mp hf
    exact ⟨_,_,Entry.covers (ok j),Entry.safe (ok j),(Entry.levels (ok j)).2,
      hprev j (mem_earlier.mp hj)⟩
  apply step_spec hμ hb hs (Entry.covers (ok i)) (Entry.safe (ok i)) hi _ (hv.2 i (mem_ids i))
  rcases (mesh' i).2 with h | ⟨j,hj,h⟩
  · exact first hs hμ (Entry.safe (ok i)) (Entry.front (ok i) h)
  exact later hs hμ hm (Entry.safe (ok i)) (Entry.safe (ok j)) (Entry.levels (ok j)).1
    (Entry.near_spec (ok i) (ok j) (ord i j hj) h) (hprev j hj)

end Three.Cert
