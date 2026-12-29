import Averaging
import Simplex
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Topology.Algebra.Star.Unitary
import Mathlib.Analysis.Normed.Module.FiniteDimension

noncomputable section
namespace Small
open Set Metric
open scoped RealInnerProductSpace

abbrev Group4 := unitary (E →L[ℝ] E)
def iso : Group4 ≃* (E ≃ₗᵢ[ℝ] E) := Unitary.linearIsometryEquiv

instance star_cont : ContinuousStar (E →L[ℝ] E) :=
  ⟨ContinuousLinearMap.adjoint.continuous⟩

lemma compact : CompactSpace Group4 := by
  have hc : IsClosed (unitary (E →L[ℝ] E) : Set (E →L[ℝ] E)) := isClosed_unitary
  have hs : (unitary (E →L[ℝ] E) : Set (E →L[ℝ] E)) ⊆ closedBall 0 1 := by
    intro f h
    rw [mem_closedBall,dist_zero_right]
    apply ContinuousLinearMap.opNorm_le_bound _ zero_le_one
    intro x
    rw [one_mul]
    exact ((iso ⟨f,h⟩).norm_map x).le
  exact isCompact_iff_compactSpace.mp ((isCompact_closedBall _ _).of_isClosed_subset hc hs)

lemma cont {X : Type} [TopologicalSpace X] {f : X → Group4} {g : X → E}
    (h : Continuous f) (hg : Continuous g) : Continuous (fun x => iso (f x) (g x)) :=
  h.subtype_val.clm_apply hg

def event (K A B : Set E) : Set Group4 :=
  {g | ∃ x ∈ K, ∃ y ∈ K, dist x y = 1 ∧ iso g x ∈ A ∧ iso g y ∈ B}

lemma closed_event {K A B : Set E} (h : IsCompact K) (a : IsClosed A) (b : IsClosed B) :
    IsClosed (event K A B) := by
  let : CompactSpace Group4 := compact
  let S : Set (Group4 × E × E) := {u | dist u.2.1 u.2.2 = 1 ∧
    iso u.1 u.2.1 ∈ A ∧ iso u.1 u.2.2 ∈ B}
  have eq : event K A B = Prod.fst '' ((univ ×ˢ K ×ˢ K) ∩ S) := by
    ext g
    constructor
    · rintro ⟨x,hx,y,hy,d,bx,by'⟩
      exact ⟨(g,x,y),⟨⟨mem_univ _,hx,hy⟩,d,bx,by'⟩,rfl⟩
    rintro ⟨⟨g,x,y⟩,⟨⟨_,hx,hy⟩,d,bx,by'⟩,rfl⟩
    exact ⟨x,hx,y,hy,d,bx,by'⟩
  have hs : IsClosed S := by
    have hc : Continuous (fun u : Group4 × E × E => iso u.1 u.2.1) :=
      cont continuous_fst (by fun_prop)
    have hd : Continuous (fun u : Group4 × E × E => iso u.1 u.2.2) :=
      cont continuous_fst (by fun_prop)
    exact (isClosed_eq (by fun_prop) continuous_const).inter
      ((a.preimage hc).inter (b.preimage hd))
  rw [eq]
  exact (((isCompact_univ.prod (h.prod h)).inter_right hs).image continuous_fst).isClosed

def endpoint (v : Gen) (i : J) (x : E) := 4*⟪v i,x⟫ + (∑ j, 4*⟪v j,x⟫)
def lead (v : Gen) (i j : J) : Set E :=
  {x | ∀ k, k ≠ i → k ≠ j → endpoint v k x ≤ endpoint v i x ∧ endpoint v k x ≤ endpoint v j x}

lemma lead_closed (v : Gen) (i j : J) : IsClosed (lead v i j) := by
  simp only [lead,Set.ofPred_forall]
  refine isClosed_iInter (fun k => isClosed_iInter (fun _ => isClosed_iInter (fun _ => ?_)))
  have hc (k : J) : Continuous (endpoint v k) := by unfold endpoint;fun_prop
  exact (isClosed_le (hc k) (hc i)).inter (isClosed_le (hc k) (hc j))

end Small
