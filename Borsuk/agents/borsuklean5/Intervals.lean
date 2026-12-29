import BoxCase

namespace Five
open Moment

abbrev Invoice := Cell × (J → J → Coeff)

def coveredBy (lo hi : ℚ) (cells : List Invoice) (a b : ℚ) : Bool :=
  decide (lo - b^2 ≥ K ∨ (0 ≤ a ∧ hi < 16*a^2)) ||
    cells.any fun q => decide (q.1.lo ≠ 0 ∧ L q.1 ≤ lo ∧ hi ≤ U q.1 ∧
      lower q.1 ≤ a ∧ b ≤ upperR q.1)

def across (L : List ℚ) (p : ℚ → ℚ → Bool) : Bool :=
  (L.zip L.tail).all fun ab => p ab.1 ab.2

def edges : List ℚ := [3659/10000,36635/100000,3665/10000,367/1000,368/1000,
  369/1000,371/1000,3884/10000]

def ranges (hs : List ℚ) (cs : List Invoice) :=
  across edges (fun x y => across hs (coveredBy x y cs))

lemma crossing (L : List ℚ) (p : ℚ → ℚ → Bool) (x : ℝ)
    (h : across L p = true)
    (a b : ℚ) (ha : L.head? = some a) (hb : L.getLast? = some b)
    (hn : 2 ≤ L.length) (hl : (a:ℝ) ≤ x) (hu : x ≤ (b:ℝ)) :
    ∃ a b : ℚ, (a:ℝ) ≤ x ∧ x ≤ (b:ℝ) ∧ p a b = true := by
  induction L generalizing a with
  | nil => simp at ha
  | cons c cs ih =>
    simp at ha
    subst c
    cases cs with
    | nil =>
      simp at hn
    | cons d ds =>
      have ht : p a d = true ∧ across (d::ds) p = true := by
        simpa [across] using h
      rcases le_or_gt x (d:ℝ) with h'|h'
      · exact ⟨a,d,hl,h',ht.1⟩
      have he : 2 ≤ (d::ds).length := by
        cases ds
        · simp at hb;subst b;linarith
        simp
      exact ih ht.2 d rfl (by simpa using hb) he h'.le

end Five
