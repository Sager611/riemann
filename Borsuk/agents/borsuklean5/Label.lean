import Order

/-! The polytope certificates control arbitrary sets through one
isometric coordinate map. -/
noncomputable section
namespace Five
open Set Metric

variable {E : Type*} [MetricSpace E] {X : Set E} {c : Cell}

structure Map (X : Set E) (c : Cell) where
  x : E → P
  t : E → ℝ
  sum : ∀ p ∈ X, ∑ i, x p i = 0
  dist_eq : ∀ p ∈ X, ∀ q ∈ X,
    dist p q ^ 2 = (∑ i, (x p i - x q i)^2) + (t p-t q)^2
  box : ∀ p ∈ X, gaps (sorted (x p)) (t p) ∈ poly (H.box c.floor)
  inequalities : ∀ p ∈ X, ∀ f ∈ c.forms, pred f (gaps (sorted (x p)) (t p))

namespace Map

def input (m : Map X c) (p : E) := gaps (sorted (m.x p)) (m.t p)
def low (m : Map X c) (p : E) := decide (0 ≤ c.plane.eval (m.input p))
def color (m : Map X c) (p : E) : Option (Fin 4) :=
  if m.low p then some (order (m.x p) 0) else none

lemma fits (m : Map X c) {p : E} (h : p ∈ X) :
    subject c (m.low p) (m.input p) := by
  refine ⟨m.box p h,?_,m.inequalities p h⟩
  unfold low side
  split
  next h => exact (of_decide_eq_true h)
  next h => exact le_of_not_ge (fun e => h (decide_eq_true e))

lemma matched (m : Map X c) {p q : E} (h : m.color p = m.color q) :
    m.low p = m.low q ∧ (m.low p → order (m.x p) 0 = order (m.x q) 0) := by
  unfold color at h
  cases a : m.low p <;> cases b : m.low q <;> simp [a,b] at h ⊢
  assumption

lemma gap (m : Map X c) (h : both c = true) {p q : E}
    (hp : p ∈ X) (hq : q ∈ X) (he : m.color p = m.color q) :
    dist p q ≤ 99999/100000 := by
  obtain ⟨a,b⟩ := m.matched he
  have hq' := m.fits hq
  rw [← a] at hq'
  apply le_of_sq_le_sq _ (by norm_num)
  rw [m.dist_eq _ hp _ hq]
  exact (rearrange _ _ _ _ _ (m.sum _ hp) (m.sum _ hq) b).trans (both_spec h (m.fits hp) hq')

theorem cover (m : Map X c) (h : both c = true) :
    ∃ A : Fin 5 → Set E, X ⊆ ⋃ i, A i ∧ ∀ i, diam (A i ∩ X) ≤ 99999/100000 := by
  let e : Option (Fin 4) ≃ Fin 5 := Fintype.equivFinOfCardEq (by decide)
  refine ⟨fun i => {x | e (m.color x) = i},fun x _ => mem_iUnion.mpr ⟨_,rfl⟩,?_⟩
  intro i
  apply diam_le_of_forall_dist_le (by norm_num)
  rintro p ⟨hp,hp'⟩ q ⟨hq,hq'⟩
  exact m.gap h hp' hq' (e.injective (Eq.trans hp (Eq.symm hq)))

end Map

#print axioms Map.cover
end Five
