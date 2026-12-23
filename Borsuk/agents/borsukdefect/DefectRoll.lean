import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

set_option autoImplicit false
open scoped BigOperators

namespace DefectRoll

noncomputable def ε : ℝ := 1 / (2 : ℝ)^52
noncomputable def t : ℝ := 1 / (2 : ℝ)^23

theorem scales : t^2 = 64 * ε ∧ (2 * 3^4 : ℝ) * (2 * (512 * t)) = 81 / 4096 := by
  norm_num [t, ε]

theorem near_unit_defects {ρ a b : ℝ}
    (h : (1 - 7 * ρ)^2 ≤ 2 * (3 / 4 - a - b)) :
    a + b ≤ 1 / 4 + 7 * ρ := by
  nlinarith only [h, sq_nonneg ρ]

theorem prefix_gap {D : ℝ} (h₁ : 9 / 200 ≤ D) (h₂ : D ≤ 13 / 50) :
    39 / 200 < (1 + 4 * D - 2 * D^2) / 6 := by
  have hp := mul_nonneg (sub_nonneg.mpr h₁) (show 0 ≤ 4 - 2 * (D + 9 / 200) by linarith)
  nlinarith only [hp]

theorem small_defect_gap :
    (1 - 2 * (157 / 1000 : ℝ)^2) * (1 - 2 * (613 / 1000 : ℝ)^2) /
      (109 / 100 : ℝ)^2 - (9 / 200 : ℝ)^2 > 39 / 200 := by
  norm_num

theorem guard_gap {ρ F : ℝ} (hρ : ρ ≤ ε)
    (hF : 39 / 200 - 57 * ρ ≤ F) :
    F > 14 * ρ + 2 * (157 / 1000) * (613 / 1000) := by
  have h : (14 + 57) * ε + 2 * (157 / 1000) * (613 / 1000) < 39 / 200 := by
    norm_num [ε]
  linarith only [h, hρ, hF]

theorem lower_product {a b d L : ℝ} (hd : 0 ≤ d) (hL : 0 ≤ L)
    (ha : -d ≤ a) (hb : -d ≤ b) (haL : a ≤ L) (hbL : b ≤ L) :
    -(d * L) ≤ a * b := by
  by_cases ha0 : 0 ≤ a
  · have h₁ := mul_nonneg ha0 (show 0 ≤ b + d by linarith)
    have h₂ := mul_nonneg hd (show 0 ≤ L - a by linarith)
    nlinarith only [h₁, h₂]
  · by_cases hb0 : 0 ≤ b
    · have h₁ := mul_nonneg hb0 (show 0 ≤ a + d by linarith)
      have h₂ := mul_nonneg hd (show 0 ≤ L - b by linarith)
      nlinarith only [h₁, h₂]
    · have hp := mul_nonneg_of_nonpos_of_nonpos (le_of_not_ge ha0) (le_of_not_ge hb0)
      linarith only [hp, mul_nonneg hd hL]

theorem soft_bounds {ρ prod m plane normal : ℝ} (hρ : ρ ≤ ε) (hprod : prod ≤ ε)
    (hm : 0 ≤ m) (hp : -(10 * ε) < plane) (hn : -(ε^2) ≤ normal)
    (near : m + 2 * (plane + normal) ≤ 4 * prod + 14 * ρ) :
    m < 40 * ε ∧ plane < 10 * ε := by
  have he : ε^2 < ε := by norm_num [ε]
  constructor <;> linarith only [he, hρ, hprod, hm, hp, hn, near]

theorem cross_lower {ρ a b m plane normal : ℝ} (hρ : 0 ≤ ρ) (hr : ρ ≤ ε)
    (ha : -(3 * ρ) ≤ a) (hb : -(3 * ρ) ≤ b) (ha' : a ≤ 3 / 8) (hb' : b ≤ 3 / 8)
    (hm : m < 5 * t) (hn : normal ≤ ε^2)
    (compat : 4 * a * b ≤ m + 2 * (plane + normal)) :
    -(3 * t) < plane := by
  have hab := lower_product (show 0 ≤ 3 * ρ by linarith) (by norm_num) ha hb ha' hb'
  have he : (9 / 2 : ℝ) * ε + 2 * ε^2 < t := by norm_num [t, ε]
  linarith only [hab, he, hr, hm, hn, compat]

theorem disjoint_large_entries {ι : Type} [Fintype ι] {M N : ι → ℝ} {a : ℝ}
    (hM : ∀ i, 0 ≤ M i) (hN : ∀ i, 0 ≤ N i) (ha : 0 ≤ a)
    (hs : ∀ i, M i ≤ a ∨ N i ≤ a) :
    (∑ i, M i * N i) ≤ a * ((∑ i, M i) + (∑ i, N i)) := by
  calc
    (∑ i, M i * N i) ≤ ∑ i, a * (M i + N i) := by
      apply Finset.sum_le_sum
      intro i _
      rcases hs i with hi | hi
      · have hb := mul_le_mul_of_nonneg_right hi (hN i)
        linarith only [hb, mul_nonneg ha (hM i)]
      · have hb := mul_le_mul_of_nonneg_left hi (hM i)
        linarith only [hb, mul_nonneg ha (hN i)]
    _ = _ := by simp only [mul_add, Finset.sum_add_distrib, Finset.mul_sum]

structure Test (α : Type) where
  c : α → α → Prop
  d : α → α → Prop
  pin : α → Prop

def Pass {α : Type} (G : Test α) (s : α → Bool) : Prop :=
  (∀ x y, G.c x y → s x = true ∨ s y = true) ∧
  (∀ x y, G.d x y → s x = false ∨ s y = false) ∧
  (∀ x, G.pin x → s x = false)

def hardOnly {α : Type} (G : Test α) (hard : α → α → Prop) : Test α :=
  ⟨G.c, fun x y => G.d x y ∧ hard x y, G.pin⟩

theorem pass_hard_iff {α : Type} {G : Test α} {hard : α → α → Prop} {s : α → Bool}
    (clean : ∀ x y, G.d x y → hard x y) :
    Pass (hardOnly G hard) s ↔ Pass G s := by
  constructor
  · rintro ⟨hc, hd, hp⟩
    exact ⟨hc, fun x y he => hd x y ⟨he, clean x y he⟩, hp⟩
  · rintro ⟨hc, hd, hp⟩
    exact ⟨hc, fun x y he => hd x y he.1, hp⟩

theorem pass_borrowers {α : Type} {G : Test α} {W : α → Prop}
    (sym : ∀ ⦃x y : α⦄, G.c x y → G.c y x) (hit : ∀ x y, G.c x y → W x ∨ W y)
    (boundary : ∀ x y, G.c x y → W x → ¬ W y → ¬ G.pin x)
    (internal : ∀ x y, G.c x y → W x → W y → ¬ (G.pin x ∧ G.pin y))
    (dedicated : ∀ x y, G.d x y → W x → W y → False) :
    ∃ s, Pass G s := by
  classical
  refine ⟨fun x => if W x ∧ ¬ G.pin x then true else false, ?_, ?_, ?_⟩
  · intro x y he
    by_cases hx : W x ∧ ¬ G.pin x
    · exact Or.inl (by simp [hx])
    by_cases hy : W y ∧ ¬ G.pin y
    · exact Or.inr (by simp [hy])
    exfalso
    rcases hit x y he with hwx | hwy
    · have hpx : G.pin x := Classical.byContradiction fun h => hx ⟨hwx, h⟩
      have hwy : W y := Classical.byContradiction fun h => boundary x y he hwx h hpx
      have hpy : G.pin y := Classical.byContradiction fun h => hy ⟨hwy, h⟩
      exact internal x y he hwx hwy ⟨hpx, hpy⟩
    · have hpy : G.pin y := Classical.byContradiction fun h => hy ⟨hwy, h⟩
      have hwx : W x := Classical.byContradiction fun h => boundary y x (sym he) hwy h hpy
      have hpx : G.pin x := Classical.byContradiction fun h => hx ⟨hwx, h⟩
      exact internal x y he hwx hwy ⟨hpx, hpy⟩
  · intro x y he
    by_cases hx : W x ∧ ¬ G.pin x
    · right
      have hy : ¬ (W y ∧ ¬ G.pin y) := fun h => dedicated x y he hx.1 h.1
      simp [hy]
    · exact Or.inl (by simp [hx])
  · intro x hp
    have hx : ¬ (W x ∧ ¬ G.pin x) := fun h => h.2 hp
    simp [hx]

abbrev Lit (α : Type) := α × Bool

def Holds {α : Type} (s : α → Bool) (x : Lit α) : Prop := s x.1 = x.2

inductive Arrow {α : Type} (G : Test α) : Lit α → Lit α → Prop
  | c₁ {x y : α} : G.c x y → Arrow G (x, false) (y, true)
  | c₂ {x y : α} : G.c x y → Arrow G (y, false) (x, true)
  | d₁ {x y : α} : G.d x y → Arrow G (x, true) (y, false)
  | d₂ {x y : α} : G.d x y → Arrow G (y, true) (x, false)
  | pin {x : α} : G.pin x → Arrow G (x, true) (x, false)

theorem Arrow.preserves {α : Type} {G : Test α} {s : α → Bool} {a b : Lit α}
    (sat : Pass G s) (h : Arrow G a b) (source : Holds s a) : Holds s b := by
  cases h with
  | c₁ he =>
    rcases sat.1 _ _ he with hx | hy
    · simp [Holds, hx] at source
    · exact hy
  | c₂ he =>
    rcases sat.1 _ _ he with hx | hy
    · exact hx
    · simp [Holds, hy] at source
  | d₁ he =>
    rcases sat.2.1 _ _ he with hx | hy
    · simp [Holds, hx] at source
    · exact hy
  | d₂ he =>
    rcases sat.2.1 _ _ he with hx | hy
    · exact hx
    · simp [Holds, hy] at source
  | pin he => exact sat.2.2 _ he

inductive Path {α : Type} (G : Test α) : Lit α → Lit α → Prop
  | refl (a : Lit α) : Path G a a
  | tail {a b c : Lit α} : Path G a b → Arrow G b c → Path G a c

theorem Path.preserves {α : Type} {G : Test α} {s : α → Bool} {a b : Lit α}
    (sat : Pass G s) (p : Path G a b) (h : Holds s a) : Holds s b := by
  induction p with
  | refl => exact h
  | tail _ edge ih => exact edge.preserves sat ih

theorem opposite_paths {α : Type} {G : Test α} {x : α}
    (p : Path G (x, false) (x, true)) (q : Path G (x, true) (x, false)) :
    ¬ ∃ s, Pass G s := by
  rintro ⟨s, hs⟩
  cases h : s x with
  | false =>
    have h' := p.preserves hs (show Holds s (x, false) from h)
    simp [Holds, h] at h'
  | true =>
    have h' := q.preserves hs (show Holds s (x, true) from h)
    simp [Holds, h] at h'

theorem control_constants :
    let h : ℝ := 1 / 256
    let S := 1 + 4 * h
    let b := 1 / 4 - 2 * h - 2 * h^2
    let g := (1 / 4 + 2 * h) / (2 * b)
    b > (5 / 32)^2 ∧ 0 < g ∧ 1 < 9 * g^2 ∧ 3 * g^2 < 1 ∧ h^2 > ε ∧
    1 / 3 - S^2 / (144 * b) > 1 / 4 ∧ (81 / 4096 : ℝ) < 1 / 8 := by
  norm_num [ε]

inductive Site where
  | ap | am | np | nm

def mixedControl : Test Site :=
  ⟨fun x y => (x = .ap ∧ y = .am) ∨ (x = .np ∧ y = .nm),
   fun x y => x = .am ∧ y = .nm,
   fun x => x = .ap ∨ x = .np⟩

theorem bad_control : ¬ ∃ s, Pass mixedControl s := by
  rintro ⟨s, hc, hd, hp⟩
  have ha := hp .ap (Or.inl rfl)
  have hn := hp .np (Or.inr rfl)
  have ha' := hc .ap .am (Or.inl ⟨rfl, rfl⟩)
  have hn' := hc .np .nm (Or.inr ⟨rfl, rfl⟩)
  have hb := hd .am .nm ⟨rfl, rfl⟩
  simp [ha] at ha'
  simp [hn] at hn'
  simp [ha', hn'] at hb

def escapeControl : Test Site :=
  ⟨mixedControl.c, mixedControl.d, fun x => x = .ap⟩

theorem escape_control : ∃ s, Pass escapeControl s := by
  refine ⟨fun x => match x with | .am | .np => true | _ => false, ?_, ?_, ?_⟩
  · intro x y he
    rcases he with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · exact Or.inr rfl
    · exact Or.inl rfl
  · intro x y he
    rcases he with ⟨rfl, rfl⟩
    exact Or.inr rfl
  · intro x he
    change x = .ap at he
    subst x
    rfl

end DefectRoll
