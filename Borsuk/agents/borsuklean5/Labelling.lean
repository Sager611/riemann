import Orbit

noncomputable section
namespace Small
open Set Metric

abbrev Color := F × Fin 3
def rays (i : Color) : Gen := (frame ∘ i.1.succAbove) ∘ label i.2
lemma regular (i : Color) : Regular (rays i) := (generators simplex_frame _).perm _

def bad (K : Set E) (i : Color) := event K
  (cone frame i.1 ∩ side (rays i)) (cone frame i.1 ∩ side (rays i ∘ opposite))

lemma closed_bad {K : Set E} (h : IsCompact K) (i : Color) : IsClosed (bad K i) :=
  closed_event h ((cone_closed ..).inter (side_closed ..)) ((cone_closed ..).inter (side_closed ..))

set_option maxHeartbeats 400000 in
lemma classify {K : Set E} (g : Group4) (hr : ∀ x ∈ K, ‖x‖^2 ≤ 30922/100000)
    (j : F) {x y : E} (hx : x ∈ K) (hy : y ∈ K) (hd : dist x y = 1)
    (hx' : iso g x ∈ cone frame j) (hy' : iso g y ∈ cone frame j) :
    ∃ k, g ∈ bad K (j,k) := by
  have he : ‖iso g x-iso g y‖ = 1 := by rw [← map_sub,LinearIsometryEquiv.norm_map,← dist_eq_norm,hd]
  obtain ⟨a,b,c⟩ := separation (x := iso g x) (y := iso g y)
    (by simpa using hr x hx) (by simpa using hr y hy) he
  obtain ⟨p,hp,t,ht,h₁⟩ := decomposition simplex_frame hx' a
  obtain ⟨q,hq,u,hu,h₂⟩ := decomposition simplex_frame hy' b
  rw [h₁,h₂] at c
  have hv := generators simplex_frame j
  obtain ⟨k,hk⟩ := labels hv hp hq (pressure ht hu c)
  refine ⟨k,?_⟩
  have equ : rays (j,k) ∘ opposite = (frame ∘ j.succAbove) ∘ direct (label k) := rfl
  unfold bad
  rw [equ]
  rcases hk with ⟨ha,hb⟩|⟨ha,hb⟩
  · exact ⟨x,hx,y,hy,hd,⟨hx',(side_perm hv ht h₁ (label k)).mpr ha⟩,
      hy',(side_perm hv hu h₂ (direct (label k))).mpr hb⟩
  exact ⟨y,hy,x,hx,(dist_comm ..).trans hd,⟨hy',(side_perm hv hu h₂ (label k)).mpr ha⟩,
    hx',(side_perm hv ht h₁ (direct (label k))).mpr hb⟩

lemma sides {K : Set E} (hr : ∀ x ∈ K, ‖x‖^2 ≤ 30922/100000)
    {g : Group4} {i : Color} (he : g ∈ bad K i) :
    ∃ x ∈ K, ∃ y ∈ K, ∃ d : Duo,
      physical (rays i) (iso g x) = data d.p false d.x ∧
      physical (rays i) (iso g y) = data d.q true d.y := by
  obtain ⟨x,hx,y,hy,hd,⟨h₁,h₂⟩,h₃,h₄⟩ := he
  have hh : ‖iso g x-iso g y‖ = 1 := by rw [← map_sub,LinearIsometryEquiv.norm_map,← dist_eq_norm,hd]
  have hx' : ‖iso g x‖^2 ≤ 30922/100000 := by simpa using hr _ hx
  have hy' : ‖iso g y‖^2 ≤ 30922/100000 := by simpa using hr _ hy
  obtain ⟨hx₀,hy₀,_⟩ := separation hx' hy' hh
  obtain ⟨p,hp,t,ht,hxv⟩ := decomposition simplex_frame h₁ hx₀
  obtain ⟨q,hq,u,hu,hyv⟩ := decomposition simplex_frame h₃ hy₀
  refine ⟨x,hx,y,hy,duo (regular i) ⟨h₂,h₄,hh,hx',hy',_,_,hp.perm (label i.2),
    hq.perm (label i.2),t,u,ht,hu,?_,?_⟩⟩
  · rw [rays,eq_perm,hxv]
  rw [rays,eq_perm,hyv]

def Diameter (K : Set E) := ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1

lemma admissible_orbit (hc : separate positive positive 60 = true) (hban : Ban)
    {K : Set E} (hr : ∀ x ∈ K, ‖x‖^2 ≤ 30922/100000) (hd : Diameter K)
    (i : Color) (g : Group4) :
    ∃ S : Finset Circle, Admissible S ∧ ∀ j, shift (regular i) j * g ∈ bad K i → j ∈ S := by
  classical
  let S := Finset.univ.filter (fun j => shift (regular i) j * g ∈ bad K i)
  by_cases hn : S.Nonempty
  · have hh (j : Circle) : ∃ (x y : E) (d : Duo), j ∈ S → x ∈ K ∧ y ∈ K ∧
        physical (rays i) (iso (shift (regular i) j * g) x) = data d.p false d.x ∧
        physical (rays i) (iso (shift (regular i) j * g) y) = data d.q true d.y := by
      by_cases hj : j ∈ S
      · obtain ⟨x,hx,y,hy,d,ha,hb⟩ := sides hr (Finset.mem_filter.mp hj).2
        exact ⟨x,y,d,fun _ => ⟨hx,hy,ha,hb⟩⟩
      obtain ⟨j,hj'⟩ := hn
      obtain ⟨x,hx,y,hy,d,_⟩ := sides hr (Finset.mem_filter.mp hj').2
      exact ⟨x,y,d,fun h => (hj h).elim⟩
    choose x y d hd' using hh
    have H : Family S d := by
      intro j hj k hk
      have ha := hd' j hj
      have hb := hd' (j+k) hk
      have h := pairwise (regular i) j k g (hd _ hb.1 _ ha.2.1)
      rw [hb.2.2.1,ha.2.2.2] at h
      exact h
    exact ⟨S,⟨family_gap hc H,family_cut hban H⟩,fun j h => Finset.mem_filter.mpr
      ⟨Finset.mem_univ _,h⟩⟩
  exact ⟨∅,⟨fun i hi => (Finset.notMem_empty i hi).elim,fun i hi =>
    (Finset.notMem_empty i hi).elim⟩,fun j h => (hn ⟨j,Finset.mem_filter.mpr
      ⟨Finset.mem_univ _,h⟩⟩).elim⟩

set_option maxHeartbeats 800000 in
lemma strict_diam {K : Set E} (h : IsCompact K) (hd : Diameter K)
    (hf : ∀ x ∈ K, ∀ y ∈ K, dist x y ≠ 1) : diam K < 1 := by
  rcases K.eq_empty_or_nonempty with rfl|he
  · simp
  obtain ⟨⟨x,y⟩,⟨hx,hy⟩,hh⟩ := (h.prod h).exists_isMaxOn (he.prod he)
    (f := fun z => dist z.1 z.2) (by fun_prop)
  exact lt_of_le_of_lt (diam_le_of_forall_dist_le (dist_nonneg (x := x) (y := y))
    (fun z hz w hw => hh (a := (z,w)) (show (z,w) ∈ K ×ˢ K from ⟨hz,hw⟩)))
    ((hd x hx y hy).lt_of_ne (hf x hx y hy))

theorem avoid_all (hc : separate positive positive 60 = true) (hban : Ban)
    {K : Set E} (hk : IsCompact K) (hr : ∀ x ∈ K, ‖x‖^2 ≤ 30922/100000) (hd : Diameter K) :
    ∃ A : F → Set E, K ⊆ ⋃ j, A j ∧ ∀ j, diam (A j ∩ K) < 1 := by
  let : CompactSpace Group4 := compact
  let : MeasurableSpace Group4 := borel Group4
  let : BorelSpace Group4 := ⟨rfl⟩
  obtain ⟨g,hg⟩ := avoid (by decide : Fintype.card Color = 15) _ (closed_bad hk)
    (fun i => shift (regular i)) (admissible_orbit hc hban hr hd)
  refine ⟨fun j => iso g ⁻¹' cone frame j,?_,?_⟩
  · intro x _
    obtain ⟨j,hj⟩ := mem_iUnion.mp (show iso g x ∈ ⋃ j, cone frame j by rw [cone_union];trivial)
    exact mem_iUnion.mpr ⟨j,hj⟩
  intro j
  apply strict_diam (hk.inter_left ((cone_closed frame j).preimage (iso g).continuous))
    (fun x hx y hy => hd _ hx.2 _ hy.2)
  intro x hx y hy he
  obtain ⟨k,hk'⟩ := classify g hr j hx.2 hy.2 he hx.1 hy.1
  exact hg (j,k) hk'

end Small
