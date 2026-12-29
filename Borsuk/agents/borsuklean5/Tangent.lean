import Estimate

/-! All tangent cuts are necessary; the supplied linearisation
points need not be feasible. -/
noncomputable section
namespace Five
open Set

def energy (x : P) := ∑ i, (coords x i)^2
def pred (f : H) (x : P) := energy x + f.eval x / scale ≤ 0
def center (p : H) : P :=
  ![(p.x:ℝ)/grid,(p.y:ℝ)/grid,(p.z:ℝ)/grid,(p.t:ℝ)/grid]

def side (c : Cell) (top : Bool) (x : P) :=
  if top then 0 ≤ c.plane.eval x else c.plane.eval x ≤ 0

def subject (c : Cell) (top : Bool) (x : P) :=
  x ∈ poly (H.box c.floor) ∧ side c top x ∧ ∀ f ∈ c.forms, pred f x

lemma energy_eq (x : P) :
    4 * energy x = 3*x 0^2+4*x 1^2+3*x 2^2+4*x 3^2 +
      4*x 0*x 1+2*x 0*x 2+4*x 1*x 2 := by
  simp [energy,Fin.sum_univ_succ,coords];ring

lemma energy_nonneg (x : P) : 0 ≤ energy x :=
  Finset.sum_nonneg fun _ _ => sq_nonneg _

lemma tangent_eq (p f : H) (x : P) :
    (tangent f p).eval x = 4*(grid:ℝ)^2*scale *
      (energy x + f.eval x / scale - energy (x-center p)) := by
  have hx := energy_eq x
  have he := energy_eq (x-center p)
  simp [Pi.sub_apply,center,grid] at he
  simp [tangent,expr,grid,scale,gram,H.dot,center]
  linarith only [hx,he]

lemma tangent_spec {f : H} {x : P} (p : H) (h : pred f x) :
    (tangent f p).eval x ≤ 0 := by
  rw [tangent_eq]
  exact mul_nonpos_of_nonneg_of_nonpos (by norm_num [scale,grid])
    (sub_nonpos.mpr (le_trans h (energy_nonneg _)))

lemma subject.poly_mem {c : Cell} {top : Bool} {x : P} (h : subject c top x) :
    x ∈ poly (c.planes top) := by
  intro a ha
  rcases List.mem_cons.mp ha with rfl|ha
  · have hs := h.2.1
    cases top
    · exact hs
    change 0 ≤ c.plane.eval x at hs
    simp [expr,H.scale] at hs ⊢
    linarith
  obtain ⟨q,_,he⟩ := List.mem_filterMap.mp ha
  obtain ⟨f,hf,rfl⟩ := Option.map_eq_some_iff.mp he
  exact tangent_spec q.p (h.2.2 _ (List.mem_of_getElem? hf))

theorem both_spec {c : Cell} (h : both c = true) {x y : P} {top : Bool}
    (hx : subject c top x) (hy : subject c top y) : ds top x y ≤ goal := by
  apply cell_spec _ hx.1 hy.1 hx.poly_mem hy.poly_mem
  cases top
  · exact (Bool.and_eq_true_iff.mp h).1
  exact (Bool.and_eq_true_iff.mp h).2

#print axioms both_spec
end Five
