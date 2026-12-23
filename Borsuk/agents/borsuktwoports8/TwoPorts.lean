import Mathlib.Basic.Real.Basic
import Mathlib.Data.Set.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Tauto

set_option autoImplicit false
set_option warningAsError true

namespace D7TwoPorts

/-- Subtracting the squared projection for a unit clique leaves a large link. -/
theorem link_sq_radius (τ : ℝ) (t : ℕ) (hτ : 0 < τ) :
    1 / 2 < 1 / 2 + τ - (t : ℝ) * τ ^ 2 / (1 / 2 + (t : ℝ) * τ) := by
  have hden : 0 < 1 / 2 + (t : ℝ) * τ := by positivity
  have hprod : (t : ℝ) * τ ^ 2 < τ * (1 / 2 + (t : ℝ) * τ) := by nlinarith
  linarith [(div_lt_iff₀ hden).mpr hprod]

/-- With no distinct-colour choice, two nonempty unions coincide as singletons. -/
theorem clash_common_singleton {α : Type*} (s t : Set α)
    (hs : s.Nonempty) (ht : t.Nonempty)
    (h : ∀ x ∈ s, ∀ y ∈ t, x = y) :
    ∃ c, s = {c} ∧ t = {c} := by
  obtain ⟨x, hx⟩ := hs
  obtain ⟨y, hy⟩ := ht
  have hxy := h x hx y hy
  have hxt : x ∈ t := hxy.symm ▸ hy
  refine ⟨x, ?_, ?_⟩
  · ext a
    simp only [Set.mem_singleton_iff]
    exact ⟨fun ha => (h a ha y hy).trans hxy.symm, fun e => e.symm ▸ hx⟩
  · ext a
    simp only [Set.mem_singleton_iff]
    exact ⟨fun ha => (h x hx a ha).symm, fun e => e.symm ▸ hxt⟩

/-- Singletons after both choices for the pendant force the same two raw colours. -/
theorem triangle_two_deletions {α : Type*} {p q r a b : α}
    (hpq : p ≠ q) (hpr : p ≠ r) (hqr : q ≠ r)
    (raw : α → Prop) (hTwo : ∃ x y, raw x ∧ raw y ∧ x ≠ y)
    (hCover : ∀ x, raw x → x = p ∨ x = q ∨ x = r)
    (hAfterP : ∀ x, raw x → x ≠ p → x = a)
    (hAfterQ : ∀ x, raw x → x ≠ q → x = b) :
    ¬raw r ∧ raw p ∧ raw q ∧ a = q ∧ b = p := by
  obtain ⟨x, y, hx, hy, hxy⟩ := hTwo
  have hr : ¬raw r := by
    intro hr
    have hra := hAfterP r hr hpr.symm
    have hrb := hAfterQ r hr hqr.symm
    have onlyR (z : α) (hz : raw z) : z = r := by
      by_cases h : z = p
      · exact (hAfterQ z hz (fun e => hpq (h.symm.trans e))).trans hrb.symm
      · exact (hAfterP z hz h).trans hra.symm
    exact hxy ((onlyR x hx).trans (onlyR y hy).symm)
  have both (z : α) (hz : raw z) : z = p ∨ z = q :=
    (hCover z hz).imp id (fun h => h.resolve_right (fun e => hr (e ▸ hz)))
  have hp : raw p := by
    by_contra hn
    have onlyQ (z : α) (hz : raw z) : z = q :=
      (both z hz).resolve_left (fun e => hn (e ▸ hz))
    exact hxy ((onlyQ x hx).trans (onlyQ y hy).symm)
  have hq : raw q := by
    by_contra hn
    have onlyP (z : α) (hz : raw z) : z = p :=
      (both z hz).resolve_right (fun e => hn (e ▸ hz))
    exact hxy ((onlyP x hx).trans (onlyP y hy).symm)
  exact ⟨hr, hp, hq, (hAfterP q hq hpq.symm).symm, (hAfterQ p hp hpq).symm⟩

/-- Two usable owners offering exactly two colours can be assigned distinct representatives. -/
theorem two_representatives (aP aQ bP bQ : Prop)
    (ha : aP ∨ aQ) (hb : bP ∨ bQ) (hp : aP ∨ bP) (hq : aQ ∨ bQ) :
    (aP ∧ bQ) ∨ (aQ ∧ bP) := by tauto

end D7TwoPorts

#print axioms D7TwoPorts.link_sq_radius
#print axioms D7TwoPorts.clash_common_singleton
#print axioms D7TwoPorts.triangle_two_deletions
#print axioms D7TwoPorts.two_representatives
