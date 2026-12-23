import Mathlib.Logic.Equiv.Basic

namespace Q12Selector

section Fibres
variable {C S K : Type*} {V L I : C → Type*}
variable (E : ∀ c, V c → V c → Prop)
variable (A : ∀ c, I c → V c → Prop) (B : ∀ c, L c → V c → Prop)

def Local (c : C) (a : I c → K) (f : V c → K) (l : L c → K) : Prop :=
  (∀ u v, E c u v → f u ≠ f v) ∧
  (∀ i v, A c i v → a i ≠ f v) ∧
  (∀ i v, B c i v → l i ≠ f v)

/-- Exact over each shared tuple, not just over existence of a tuple. -/
theorem project (pin : ∀ c, I c → S) (a : S → K) :
    (∃ (f : ∀ c, V c → K) (l : ∀ c, L c → K),
      ∀ c, Local E A B c (a ∘ pin c) (f c) (l c)) ↔
    (∀ c, ∃ f l, Local E A B c (a ∘ pin c) f l) := by
  constructor
  · rintro ⟨f, l, h⟩ c
    exact ⟨f c, l c, h c⟩
  · intro h
    classical
    let f : ∀ c, V c → K := fun c => Classical.choose (h c)
    let l : ∀ c, L c → K := fun c => Classical.choose (Classical.choose_spec (h c))
    exact ⟨f, l, fun c => Classical.choose_spec (Classical.choose_spec (h c))⟩

theorem rename {c : C} {a : I c → K} {f : V c → K} {l : L c → K}
    (h : Local E A B c a f l) (s : K ≃ K) :
    Local E A B c (s ∘ a) (s ∘ f) (s ∘ l) :=
  ⟨fun u v e => s.injective.ne (h.1 u v e),
   fun i v e => s.injective.ne (h.2.1 i v e),
   fun i v e => s.injective.ne (h.2.2 i v e)⟩

/-- A column using a globally unused local colour is free at every incidence. -/
theorem spare {c : C} {f : V c → K} {a b : K}
    (proper : ∀ u v, E c u v → f u ≠ f v) (miss : ∀ v, b ≠ f v)
    (s : K ≃ K) (tag : s b = a) :
    Local E A B c (fun _ => a) (s ∘ f) (fun _ => a) := by
  rw [← tag]
  exact ⟨fun u v e => s.injective.ne (proper u v e),
    fun _ v _ => s.injective.ne (miss v), fun _ v _ => s.injective.ne (miss v)⟩
end Fibres

abbrev Color := Fin 8

inductive Demand where
  | same | diff | both
  deriving DecidableEq

namespace Demand

def Allows : Demand → Color → Color → Prop
  | same, a, b => a = b
  | diff, a, b => a ≠ b
  | both, _, _ => True

def merge : Demand → Demand → Demand
  | same, d => d
  | d, same => d
  | _, _ => both

def score : Demand → Nat
  | same => 0
  | diff => 1
  | both => 2

private theorem pairSwap {a b x y : Color} (ab : a ≠ b) (xy : x ≠ y) :
    ∃ s : Equiv.Perm Color, s a = x ∧ s b = y := by
  let s := Equiv.swap a x
  have ha : s a = x := Equiv.swap_apply_left a x
  have hb : s b ≠ x := fun h => ab (s.injective (ha.trans h.symm))
  let t := Equiv.swap (s b) y
  have tx : t x = x := Equiv.swap_apply_of_ne_of_ne (Ne.symm hb) xy
  refine ⟨s.trans t, ?_, Equiv.swap_apply_left (s b) y⟩
  change t (s a) = x
  rw [ha, tx]

theorem unary (R : Color → Prop) (inv : ∀ (s : Equiv.Perm Color) a, R (s a) ↔ R a)
    (ok : ∃ a, R a) : ∀ a, R a := by
  obtain ⟨b, hb⟩ := ok
  intro a
  simpa using (inv (Equiv.swap b a) b).2 hb

theorem binary (R : Color → Color → Prop)
    (inv : ∀ (s : Equiv.Perm Color) a b, R (s a) (s b) ↔ R a b)
    (ok : ∃ a b, R a b) : ∃ d : Demand, ∀ a b, R a b ↔ d.Allows a b := by
  classical
  have he (a : Color) : R a a ↔ R 0 0 := by
    simpa using inv (Equiv.swap 0 a) 0 0
  have hd {a b : Color} (h : a ≠ b) : R a b ↔ R 0 1 := by
    obtain ⟨s, ha, hb⟩ := pairSwap (by decide : (0 : Color) ≠ 1) h
    simpa only [ha, hb] using inv s 0 1
  by_cases e : R 0 0 <;> by_cases d : R 0 1
  · refine ⟨both, fun a b => ⟨fun _ => trivial, fun _ => ?_⟩⟩
    by_cases h : a = b
    · subst b
      exact (he a).2 e
    · exact (hd h).2 d
  · refine ⟨same, fun a b => ?_⟩
    by_cases h : a = b
    · subst b
      simp [Allows, (he a).2 e]
    · simp [Allows, h, hd h, d]
  · refine ⟨diff, fun a b => ?_⟩
    by_cases h : a = b
    · subst b
      simp [Allows, he a, e]
    · simp [Allows, h, (hd h).2 d]
  · obtain ⟨a, b, hab⟩ := ok
    by_cases h : a = b
    · subst b
      exact (e ((he a).1 hab)).elim
    · exact (d ((hd h).1 hab)).elim

private theorem third : ∀ a b : Color, ∃ c : Color, a ≠ c ∧ c ≠ b := by decide

theorem merge_iff (d e : Demand) (a b : Color) :
    (∃ c, d.Allows a c ∧ e.Allows c b) ↔ (merge d e).Allows a b := by
  cases d <;> cases e <;> simp [merge, Allows]
  · exact third a b
  · exact (third a b).imp fun _ h => h.1
  · exact (third a b).imp fun _ h => h.2

def chain : List Demand → Color → Color → Prop
  | [], a, b => a = b
  | d :: ds, a, b => ∃ c, d.Allows a c ∧ chain ds c b

def reduce : List Demand → Demand
  | [] => same
  | d :: ds => merge d (reduce ds)

def total : List Demand → Nat
  | [] => 0
  | d :: ds => d.score + total ds

theorem reduce_iff (ds : List Demand) (a b : Color) :
    chain ds a b ↔ (reduce ds).Allows a b := by
  induction ds generalizing a with
  | nil => rfl
  | cons d ds ih => simpa only [chain, reduce, ih] using merge_iff d (reduce ds) a b

private theorem score_merge (d e : Demand) :
    (merge d e).score = min 2 (d.score + e.score) := by
  cases d <;> cases e <;> decide

theorem score_reduce (ds : List Demand) : (reduce ds).score = min 2 (total ds) := by
  induction ds with
  | nil => rfl
  | cons d ds ih =>
    rw [reduce, score_merge, ih, total]
    omega

/-- A cycle fails exactly when it has one diff and all other edges same. -/
theorem cycle_bad (ds : List Demand) (a : Color) : ¬chain ds a a ↔ total ds = 1 := by
  rw [reduce_iff]
  have h := score_reduce ds
  cases hr : reduce ds <;> simp [hr, Allows, score] at h ⊢ <;> omega

example : ¬chain [same, diff] 0 0 := (cycle_bad _ _).2 rfl
example : chain [diff, diff, diff] 0 0 := by
  rw [reduce_iff]
  trivial
example : chain [both, diff] 0 0 := by
  rw [reduce_iff]
  trivial

end Demand

#print axioms project
#print axioms rename
#print axioms spare
#print axioms Demand.unary
#print axioms Demand.binary
#print axioms Demand.cycle_bad
end Q12Selector
