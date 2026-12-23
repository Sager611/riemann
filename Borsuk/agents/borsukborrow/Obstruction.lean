import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

namespace Q10Grid

abbrev Colour := Fin 4
abbrev Row := Colour × Colour × Colour

private def labels : List Colour := [0, 1, 2, 3]

private theorem memLabels (x : Colour) : x ∈ labels := (by decide : ∀ y : Colour, y ∈ labels) x

def Allowed (r : Row) (z : Colour) : Prop :=
  r.1 ≠ 0 ∧ r.1 ≠ z ∧ r.2.1 ≠ 1 ∧ r.2.1 ≠ z ∧ r.2.2 ≠ 2 ∧ r.2.2 ≠ z

def Cross (r s : Row) : Prop :=
  r.1 ≠ s.2.1 ∧ r.1 ≠ s.2.2 ∧ r.2.1 ≠ s.1 ∧
  r.2.1 ≠ s.2.2 ∧ r.2.2 ≠ s.1 ∧ r.2.2 ≠ s.2.1

def Distinct (z : Row) : Prop :=
  z.1 ≠ z.2.1 ∧ z.1 ≠ z.2.2 ∧ z.2.1 ≠ z.2.2

private def available (z i : Colour) : List Colour :=
  labels.filter fun x => decide (x ≠ i ∧ x ≠ z)

private theorem memAvailable {x z i : Colour} (hi : x ≠ i) (hz : x ≠ z) :
    x ∈ available z i := by
  simp [available, memLabels, hi, hz]

private def rows (z : Colour) : List Row :=
  (available z 0).flatMap fun a =>
    (available z 1).flatMap fun b =>
      (available z 2).map fun c => (a,b,c)

private theorem memRows (r : Row) (z : Colour) (h : Allowed r z) : r ∈ rows z := by
  rcases h with ⟨h0, hz0, h1, hz1, h2, hz2⟩
  exact List.mem_flatMap.mpr ⟨r.1, memAvailable h0 hz0,
    List.mem_flatMap.mpr ⟨r.2.1, memAvailable h1 hz1,
      List.mem_map.mpr ⟨r.2.2, memAvailable h2 hz2, rfl⟩⟩⟩

private def borrowers : List Row :=
  labels.flatMap fun a => labels.flatMap fun b => labels.map fun c => (a,b,c)

private theorem memBorrowers (z : Row) : z ∈ borrowers :=
  List.mem_flatMap.mpr ⟨z.1, memLabels _,
    List.mem_flatMap.mpr ⟨z.2.1, memLabels _,
      List.mem_map.mpr ⟨z.2.2, memLabels _, rfl⟩⟩⟩

private def sep (r s : Row) : Bool :=
  decide (r.1 ≠ s.2.1 ∧ r.1 ≠ s.2.2 ∧ r.2.1 ≠ s.1 ∧
    r.2.1 ≠ s.2.2 ∧ r.2.2 ≠ s.1 ∧ r.2.2 ≠ s.2.1)

private def works (z : Row) : Bool :=
  decide (z.1 ≠ z.2.1 ∧ z.1 ≠ z.2.2 ∧ z.2.1 ≠ z.2.2) &&
  (rows z.1).any fun a =>
    (rows z.2.1).any fun b =>
      sep a b && (rows z.2.2).any fun c => sep a c && sep b c

set_option maxRecDepth 8192 in
set_option maxHeartbeats 1500000 in
private theorem allChoices : borrowers.any works = false := by decide

theorem noFour (z a b c : Row) (hz : Distinct z)
    (ha : Allowed a z.1) (hb : Allowed b z.2.1) (hc : Allowed c z.2.2)
    (hab : Cross a b) (hac : Cross a c) (hbc : Cross b c) : False := by
  have h : borrowers.any works = true := by
    apply List.any_eq_true.mpr
    refine ⟨z, memBorrowers z, ?_⟩
    unfold works
    apply Bool.and_eq_true_iff.mpr
    refine ⟨by simpa [Distinct] using hz, List.any_eq_true.mpr ⟨a, memRows a _ ha, ?_⟩⟩
    apply List.any_eq_true.mpr
    refine ⟨b, memRows b _ hb, Bool.and_eq_true_iff.mpr ⟨by simpa [sep, Cross] using hab, ?_⟩⟩
    apply List.any_eq_true.mpr
    exact ⟨c, memRows c _ hc,
      Bool.and_eq_true_iff.mpr ⟨by simpa [sep, Cross] using hac, by simpa [sep, Cross] using hbc⟩⟩
  rw [allChoices] at h
  contradiction

theorem forcedNear (qi qj qk n e : ℝ) (h : qi+qj+qk = 3*(1+n)) (hn : n ≤ 1)
    (hj : 3-e < qj) (hk : 3-e < qk) : qi < 2*e := by linarith

theorem fallbackMargin (u v δ : ℝ)
    (hδ : 0 ≤ δ) (hδ' : δ ≤ 1) (hu' : u^2 ≤ 3-δ) (hv' : v^2 ≤ δ^2/48) :
    (u+v)^2 ≤ 3-δ^2/96 := by
  have hm := mul_nonneg (sq_nonneg v) (show 0 ≤ 3-u^2 by nlinarith)
  have hp : (u*v)^2 ≤ δ^2/16 := by nlinarith
  have huv : u*v ≤ δ/4 := by
    by_contra! h
    have hpos := mul_pos (sub_pos.mpr h)
      (show 0 < u*v+δ/4 by linarith)
    nlinarith
  nlinarith [mul_nonneg hδ (sub_nonneg.mpr hδ')]

#print axioms noFour
#print axioms forcedNear
#print axioms fallbackMargin

end Q10Grid
