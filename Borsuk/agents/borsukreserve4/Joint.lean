import Mathlib.Basic.Real.Basic
import Mathlib.Logic.Relation
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

namespace JointReserve

/-- Each pair records (slack, demand). The zero function handles an empty side. -/
def rail (ds : List (ℝ × ℝ)) (t : ℝ) : ℝ :=
  ds.foldr (fun p y => max (p.2 - max 0 (p.1 - t)) y) 0

lemma rail_ge_zero (ds : List (ℝ × ℝ)) (t : ℝ) : 0 ≤ rail ds t := by
  induction ds with
  | nil => rfl
  | cons p ps ih => exact ih.trans (le_max_right _ _)

lemma rail_ge (ds : List (ℝ × ℝ)) (p : ℝ × ℝ) (hp : p ∈ ds) (t : ℝ) :
    p.2 - max 0 (p.1 - t) ≤ rail ds t := by
  induction ds with
  | nil => simp at hp
  | cons q qs ih =>
    rcases List.mem_cons.mp hp with rfl | h
    · exact le_max_left _ _
    · exact (ih h).trans (le_max_right _ _)

lemma rail_ge_demand (ds : List (ℝ × ℝ)) (p : ℝ × ℝ) (hp : p ∈ ds) :
    p.2 ≤ rail ds p.1 := by simpa using rail_ge ds p hp p.1

lemma rail_le (ds : List (ℝ × ℝ)) (t U : ℝ) (hU : 0 ≤ U)
    (h : ∀ p ∈ ds, p.2 - max 0 (p.1 - t) ≤ U) : rail ds t ≤ U := by
  induction ds with
  | nil => exact hU
  | cons p ps ih =>
    exact max_le (h p List.mem_cons_self) (ih (fun q hq => h q (List.mem_cons_of_mem _ hq)))

lemma rail_increment (ds : List (ℝ × ℝ)) (s t : ℝ) (hst : s ≤ t) :
    rail ds s ≤ rail ds t ∧ rail ds t ≤ rail ds s + (t - s) := by
  constructor
  · apply rail_le _ _ _ (rail_ge_zero _ _)
    intro p hp
    have hg := rail_ge ds p hp t
    have hm : max 0 (p.1 - t) ≤ max 0 (p.1 - s) := max_le_max le_rfl (by linarith)
    linarith
  · apply rail_le _ _ _ (by linarith [rail_ge_zero ds s])
    intro p hp
    have hg := rail_ge ds p hp s
    have hm : max 0 (p.1 - s) ≤ max 0 (p.1 - t) + (t - s) := by
      apply max_le
      · linarith [le_max_left (0 : ℝ) (p.1 - t)]
      · linarith [le_max_right (0 : ℝ) (p.1 - t)]
    linarith

theorem finite_split (P M : List (ℝ × ℝ))
    (hP : ∀ p ∈ P, p.2 ≤ p.1) (hM : ∀ m ∈ M, m.2 ≤ m.1)
    (hPM : ∀ p ∈ P, ∀ m ∈ M, p.2 + m.2 ≤ max p.1 m.1) :
    ∃ f g : ℝ → ℝ, Monotone f ∧ Monotone g ∧
      (∀ t, 0 ≤ t → 0 ≤ f t ∧ 0 ≤ g t ∧ f t + g t = t) ∧
      (∀ p ∈ P, p.2 ≤ f p.1) ∧ (∀ m ∈ M, m.2 ≤ g m.1) := by
  refine ⟨rail P, fun t => t - rail P t, ?_, ?_, ?_, rail_ge_demand P, ?_⟩
  · intro s t h
    exact (rail_increment P s t h).1
  · intro s t h
    dsimp
    linarith [(rail_increment P s t h).2]
  · intro t ht
    have h : rail P t ≤ t := by
      apply rail_le _ _ _ ht
      intro p hp
      linarith [hP p hp, le_max_right (0 : ℝ) (p.1 - t)]
    exact ⟨rail_ge_zero _ _, sub_nonneg.mpr h, by linarith⟩
  · intro m hm
    have h : rail P m.1 ≤ m.1 - m.2 := by
      apply rail_le _ _ _ (sub_nonneg.mpr (hM m hm))
      intro p hp
      rcases le_total p.1 m.1 with h | h
      · have hb := hPM p hp m hm
        rw [max_eq_right h] at hb
        linarith [le_max_left (0 : ℝ) (p.1 - m.1)]
      · have hb := hPM p hp m hm
        rw [max_eq_left h] at hb
        linarith [le_max_right (0 : ℝ) (p.1 - m.1)]
    linarith

theorem guard_clauses {V : Type*} (a b : Prop) (r : V → Prop) :
    (a ∨ b ∨ (∀ w, r w)) ↔ ∀ w, a ∨ b ∨ r w := by
  constructor
  · intro h w
    rcases h with ha | hb | hr
    · exact Or.inl ha
    · exact Or.inr (Or.inl hb)
    · exact Or.inr (Or.inr (hr w))
  · intro h
    by_cases ha : a
    · exact Or.inl ha
    by_cases hb : b
    · exact Or.inr (Or.inl hb)
    exact Or.inr (Or.inr (fun w => ((h w).resolve_left ha).resolve_left hb))

/-- After flipping the minus-side bits, directed reachability is exact, even on infinite sets. -/
theorem pin_path {V : Type*} (E : V → V → Prop) (T F : V → Prop) :
    (∃ q : V → Prop, (∀ v, T v → q v) ∧ (∀ v, F v → ¬ q v) ∧
        ∀ x y, E x y → q x → q y) ↔
      ¬ ∃ x y, T x ∧ F y ∧ Relation.ReflTransGen E x y := by
  constructor
  · rintro ⟨q, ht, hf, he⟩ ⟨x, y, htx, hfy, hxy⟩
    have hq : q y := by
      clear hfy
      induction hxy with
      | refl => exact ht x htx
      | tail _ hy ih => exact he _ _ hy ih
    exact hf y hfy hq
  · intro h
    refine ⟨fun y => ∃ x, T x ∧ Relation.ReflTransGen E x y, ?_, ?_, ?_⟩
    · exact fun y hy => ⟨y, hy, .refl⟩
    · rintro y hy ⟨x, hx, hr⟩
      exact h ⟨x, y, hx, hy, hr⟩
    · rintro x y he ⟨z, hz, hr⟩
      exact ⟨z, hz, hr.tail he⟩

theorem endpoint_cosine (d e BD q : ℝ) (hd : 0 ≤ d) (he : 0 ≤ e)
    (hs : d + e ≤ 1 / 2) (hb : 3 / 16 ≤ BD) (hq : 2 * BD * q ≤ d * e) :
    q ≤ 1 / 6 := by
  have hh : (d + e) ^ 2 ≤ (1 / 2 : ℝ) ^ 2 := by
    exact pow_le_pow_left₀ (add_nonneg hd he) hs _
  have hp : d * e ≤ 1 / 16 := by nlinarith [sq_nonneg (d - e)]
  by_contra! h
  have hm := mul_lt_mul_of_pos_left h (show 0 < 2 * BD by linarith)
  linarith

end JointReserve

namespace JointReserveControl

-- Contacts, then X Z Y P H K, in the unscaled integer root coordinates.
def arcs (v : Fin 9) : Fin 5 × Fin 5 :=
  match v.val with
  | 0 => (0, 1)
  | 1 => (1, 3)
  | 2 => (3, 0)
  | 3 => (2, 3)
  | 4 => (1, 2)
  | 5 => (3, 4)
  | 6 => (4, 2)
  | 7 => (4, 1)
  | _ => (0, 4)

def coord (v : Fin 9) (j : Fin 5) : ℤ :=
  (if j = (arcs v).1 then 1 else 0) - (if j = (arcs v).2 then 1 else 0)

def dot (u v : Fin 9) : ℤ :=
  ((List.finRange 5).map (fun j => coord u j * coord v j)).sum

def dist6 (u v : Fin 9) : ℤ :=
  ((List.finRange 5).map (fun j => (coord u j - coord v j) ^ 2)).sum

def unit (u v : Fin 9) : Bool := dist6 u v == 6

def owner (v : Fin 9) : Fin 3 :=
  match v.val with
  | 1 | 3 | 4 => 1
  | 2 | 5 | 6 => 2
  | _ => 0
def contact (i : Fin 3) : Fin 9 := ⟨i.val, Nat.lt_trans i.isLt (by decide)⟩

def patch : List (Fin 9) := [3, 4, 5, 6, 7, 8]

def proj (v : Fin 9) : ℤ × ℤ :=
  (coord v 2 - coord v 4,
    -2 * coord v 0 - 2 * coord v 1 - 2 * coord v 3 + 3 * coord v 2 + 3 * coord v 4)

def expectedEdges : List (Fin 9 × Fin 9) :=
  [(3, 4), (3, 5), (3, 6), (4, 7), (5, 6), (5, 7), (6, 8), (7, 8)]

def active (xs : List (Fin 9)) (v : Fin 9) : Bool :=
  xs.any fun w => owner v == owner w && unit v w

theorem geometry :
    ((List.finRange 9).all fun v => dot v v == 2 &&
      (List.finRange 9).all (fun w => decide (dist6 v w ≤ 6))) &&
    ((List.finRange 5).all fun j => coord 0 j + coord 1 j + coord 2 j == 0) &&
    unit 0 1 && unit 1 2 && unit 2 0 &&
    (patch.all fun v => (List.finRange 3).all (fun i =>
      if i = owner v ∨ v = 6 then decide (dot v (contact i) = dot v (contact (owner v)))
      else decide (dot v (contact i) < dot v (contact (owner v))))) &&
    (patch.map proj == [(1, 5), (-1, -5), (1, -5), (-2, 0), (-1, 5), (1, -5)]) &&
    (patch.all fun v =>
      let (a, b) := proj v
      decide (16 * (15 * a ^ 2 + b ^ 2) ≥ 180)) &&
    (patch.all fun v => patch.all fun w =>
      unit v w == (expectedEdges.contains (v, w) || expectedEdges.contains (w, v))) &&
    (patch.all fun v => active patch v) = true := by decide

def plus : List (Fin 9) := [3, 5, 8]
def minus : List (Fin 9) := [4, 6, 7]

def budget (r : List (Fin 9)) : Bool :=
  !(r.contains 3 && r.contains 4) && !(r.contains 5 && r.contains 6) &&
  !(r.contains 7) && (r.all fun v => patch.contains v)

def localCheck (r A B : List (Fin 9)) (j : Fin 3) : Bool :=
  let guard := fun v => owner v == j && (B.all fun w => !unit v w || r.contains w)
  A.all fun x => A.all fun y =>
    !unit x y || r.contains x || r.contains y || guard x || guard y

def works (r : List (Fin 9)) (j₃ j₄ : Fin 3) : Bool :=
  budget r && localCheck r plus minus j₃ && localCheck r minus plus j₄

def anySwitch (r : List (Fin 9)) : Bool :=
  (List.finRange 3).any fun j₃ => (List.finRange 3).any fun j₄ => works r j₃ j₄

def majority (a b c : List (Fin 9)) : List (Fin 9) :=
  patch.filter fun v =>
    let x := a.contains v
    let y := b.contains v
    let z := c.contains v
    x && y || x && z || y && z

theorem jointly_repaired :
    (works [3] 1 1 && works [5, 4] 1 1 && works [4, 6] 1 1) = true := by decide

theorem majority_rejected :
    majority [3] [5, 4] [4, 6] = [4] ∧ anySwitch [4] = false := by decide

theorem activity_required : active (patch.filter (· != 6)) 5 = false := by decide

theorem common_phase_escapes :
    ([[3], [5, 8], [4], [6], [7]] : List (List (Fin 9))).all
      (fun C => C.all fun v => C.all fun w => !unit v w) = true := by decide

theorem angle_receipt (A : ℝ) (hlo : 45 < A) (hhi : A < 60) :
    let a := (60 - A) / 2
    let e₀ := -A
    let e₁ := A - 30
    let e₂ := -A - a
    e₀ = -A ∧ 0 < 180 - A - (e₀ + 120) ∧ 180 - A < e₀ + 240 ∧
    0 < A - e₁ ∧ A < e₁ + 120 ∧ e₁ + 120 < 180 + A ∧ 180 + A < e₁ + 240 ∧
    0 < -A - e₂ ∧ -A < e₂ + 120 ∧ e₂ + 120 < 180 ∧ 180 < e₂ + 240 ∧
    (e₂ + 240 - 180) = a := by
  dsimp
  refine ⟨rfl, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith

end JointReserveControl

#print axioms JointReserve.finite_split
#print axioms JointReserve.guard_clauses
#print axioms JointReserve.pin_path
#print axioms JointReserve.endpoint_cosine
#print axioms JointReserveControl.geometry
#print axioms JointReserveControl.jointly_repaired
#print axioms JointReserveControl.majority_rejected
#print axioms JointReserveControl.activity_required
#print axioms JointReserveControl.common_phase_escapes
#print axioms JointReserveControl.angle_receipt
