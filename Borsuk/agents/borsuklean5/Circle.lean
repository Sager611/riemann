import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Data.Finset.Prod
import Mathlib.Data.Nat.Cast.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Finset.Union

/-! Discrete orbit estimate for one label. Every accepted class has
cardinality ≤ 551, except that four large empty arcs are cheaper. -/
namespace Small
open Finset
abbrev Circle := ZMod 24796

structure Admissible (S : Finset Circle) : Prop where
  gap : ∀ i ∈ S, ∀ k : ℕ, 691 ≤ k → k ≤ 5919 → i+(k:Circle) ∉ S
  cut : ∀ i ∈ S, ∀ k : ℕ, 551 ≤ k → k ≤ 690 → i+(k:Circle) ∈ S →
    (∀ m : ℕ, 442 ≤ m → m+109 ≤ k → i+(m:Circle) ∉ S) ∨
    (∀ m : ℕ, 109 ≤ m → m+442 ≤ k → i+(m:Circle) ∉ S)

variable {S : Finset Circle}
def runStart (S : Finset Circle) (i : Circle) : Prop :=
  i ∈ S ∧ ∀ k : ℕ, 1 ≤ k → k ≤ 690 → i-(k:Circle) ∉ S

open scoped Classical in
noncomputable def starts (S : Finset Circle) := S.filter (runStart S)

def run (S : Finset Circle) (i : Circle) :=
  (range 691).filter (fun k : ℕ => i+(k:Circle) ∈ S)

lemma back_gap (h : Admissible S) {i : Circle} (hi : i ∈ S) {k : ℕ} (a : 691 ≤ k) (b : k ≤ 5919) :
    i-(k:Circle) ∉ S := by
  intro he
  exact h.gap _ he k a b (by simpa)

lemma start_mem {i : Circle} : i ∈ starts S ↔ runStart S i := by
  classical
  rw [starts,mem_filter];exact ⟨fun h => h.2,fun h => ⟨h.1,h⟩⟩

lemma prior (h : Admissible S) {i : Circle} (hi : i ∈ S) :
    ∃ j ∈ starts S, ∃ d ∈ run S j, j+(d:Circle)=i := by
  let R := (range 691).filter (fun k : ℕ => i-(k:Circle) ∈ S)
  have he : R.Nonempty := ⟨0,by simp [R,hi]⟩
  let d := R.max' he
  have hh := mem_filter.mp (R.max'_mem he)
  have hd : d < 691 := mem_range.mp hh.1
  refine ⟨i-(d:Circle),start_mem.mpr ⟨hh.2,?_⟩,d,?_,sub_add_cancel _ _⟩
  · intro k hk hk' ht
    rw [sub_sub,← Nat.cast_add] at ht
    by_cases hz : 691 ≤ d+k
    · exact back_gap h hi hz (by omega) ht
    have hu : d+k ≤ d := R.le_max' _ (mem_filter.mpr ⟨mem_range.mpr (by omega),ht⟩)
    omega
  exact mem_filter.mpr ⟨hh.1,by rw [sub_add_cancel];exact hi⟩

lemma empty_run (h : Admissible S) {i : Circle} (hi : i ∈ starts S)
    {k : ℕ} (ha : 1 ≤ k) (hb : k ≤ 5919) : i-(k:Circle) ∉ S := by
  rcases le_or_gt 691 k with hl|hl
  · exact back_gap h (start_mem.mp hi).1 hl hb
  exact (start_mem.mp hi).2 k ha (by omega)

lemma run_le (h : Admissible S) {i : Circle} (hi : i ∈ starts S) :
    (run S i).card ≤ 551 := by
  have hs := (start_mem.mp hi).1
  have he : (run S i).Nonempty := ⟨0,by simp [run,hs]⟩
  let k := (run S i).max' he
  have hk := mem_filter.mp ((run S i).max'_mem he)
  have ht : k < 691 := mem_range.mp hk.1
  have hd (m) (hm : m ∈ run S i) : m ≤ k := le_max' _ _ hm
  by_cases hu : 551 ≤ k
  · have aux (a b : ℕ) (hab : a+b=551)
        (hp : ∀ m : ℕ, a ≤ m → m+b ≤ k → i+(m:Circle) ∉ S) : (run S i).card ≤ 551 := by
      have hh : run S i ⊆ range a ∪ (range b).image (fun n => k-n) := by
        intro m hm
        have hx := hd m hm
        by_cases ha : m < a
        · exact mem_union_left _ (mem_range.mpr ha)
        have hl : k < m+b := lt_of_not_ge (fun e => hp m (by omega) e (mem_filter.mp hm).2)
        exact mem_union_right _ (mem_image.mpr ⟨k-m,mem_range.mpr (by omega),by omega⟩)
      exact (card_le_card hh).trans ((card_union_le _ _).trans
        ((Nat.add_le_add (card_range _).le (card_image_le.trans (card_range _).le)).trans hab.le))
    rcases h.cut i hs k hu (by omega) hk.2 with hl|hl
    · exact aux 442 109 rfl hl
    exact aux 109 442 rfl hl
  have hh : run S i ⊆ range 551 := fun m hm => mem_range.mpr (by have := hd m hm;omega)
  exact (card_le_card hh).trans (card_range _).le

lemma cast_inj {a b : ℕ} (ha : a ≤ 5919) (hb : b ≤ 5919)
    (h : (a:Circle) = b) : a = b := by
  have he := congrArg ZMod.val h
  rw [ZMod.val_natCast,ZMod.val_natCast,Nat.mod_eq_of_lt (by omega),
    Nat.mod_eq_of_lt (by omega)] at he
  exact he

noncomputable def gaps (S : Finset Circle) := starts S ×ˢ range 5919

def skip (p : Circle × ℕ) := p.1-((p.2+1:ℕ):Circle)

lemma skips (h : Admissible S) : Set.InjOn skip (gaps S : Set (Circle × ℕ)) := by
  rintro ⟨i,a⟩ hi ⟨j,b⟩ hj he
  have hi' := mem_product.mp hi
  have hj' := mem_product.mp hj
  have ha : a < 5919 := mem_range.mp hi'.2
  have hb : b < 5919 := mem_range.mp hj'.2
  change i-((a+1:ℕ):Circle) = j-((b+1:ℕ):Circle) at he
  rcases lt_trichotomy a b with hl|rfl|hl
  · have hh := empty_run h hj'.1 (k := b-a) (by omega) (by omega)
    rw [show j-((b-a:ℕ):Circle) = i by rw [Nat.cast_sub hl.le];push_cast at he;linear_combination -he] at hh
    exact (hh (start_mem.mp hi'.1).1).elim
  · rw [sub_left_inj] at he
    rw [he]
  have hh := empty_run h hi'.1 (k := a-b) (by omega) (by omega)
  rw [show i-((a-b:ℕ):Circle) = j by rw [Nat.cast_sub hl.le];push_cast at he;linear_combination he] at hh
  exact (hh (start_mem.mp hj'.1).1).elim

theorem circle_bound (h : Admissible S) : S.card ≤ 1653 := by
  classical
  rcases le_or_gt (starts S).card 3 with hl|hl
  · have hh : S ⊆ (starts S).biUnion fun i => (run S i).image (fun d : ℕ => i+(d:Circle)) := by
      intro i hi
      obtain ⟨j,hj,d,hd,he⟩ := prior h hi
      exact mem_biUnion.mpr ⟨j,hj,mem_image.mpr ⟨d,hd,he⟩⟩
    have ht := (card_le_card hh).trans card_biUnion_le
    have hu := Finset.sum_le_sum (s := starts S) (fun i hi =>
      (card_image_le (s := run S i) (f := fun d : ℕ => i+(d:Circle))).trans (run_le h hi))
    simp only [Finset.sum_const,smul_eq_mul] at hu
    omega
  have he : Disjoint S ((gaps S).image skip) := by
    rw [disjoint_left]
    intro i hi hg
    obtain ⟨⟨j,k⟩,hm,rfl⟩ := mem_image.mp hg
    have hh := mem_product.mp hm
    exact empty_run h hh.1 (by omega : 1 ≤ k+1) (mem_range.mp hh.2) hi
  have hh := card_le_univ (S ∪ (gaps S).image skip)
  rw [card_union_of_disjoint he,card_image_of_injOn (skips h),gaps,card_product,
    card_range,ZMod.card] at hh
  omega

end Small
