import BlockSum

noncomputable section
namespace Small

def Legal (p : Params) := feasible p.s p.d p.f
def orient (j : Bool) (x : Vec ℝ) := if j then rotated x else x
def data (p : Params) (j : Bool) (r : ℝ) := coords (orient j (vector p.s p.d p.f)) r

lemma GoodBox.trim {a : Box} {p : Params} (g : GoodBox a) (h : Covers a p) (e : Legal p) :
    ∃ b, Small.trim a = some b ∧ Covers b p ∧ GoodBox b := by
  obtain ⟨b,hb,hc,hl,hh⟩ := trim_spec e h g.1
  exact ⟨b,hb,hc,hl,(Int.mul_le_mul_of_nonneg_left hh (by decide : (0:ℤ) ≤ 10)).trans g.2⟩

lemma GoodBox.split {a : Box} {k : ℕ} {m : ℤ} (g : GoodBox a)
    (h : k = 0 → a.s.l ≤ m ∧ m ≤ a.s.h) :
    GoodBox (a.left k m) ∧ GoodBox (a.right k m) :=
  Pass.good_cut g k (fun ht => ⟨g.1.trans (h ht).1,
    (Int.mul_le_mul_of_nonneg_left (h ht).2 (by decide : (0:ℤ) ≤ 10)).trans g.2⟩)

lemma GoodBox.picked {a : Box} {p : Params} (g : GoodBox a) (h : Covers a p) :
    GoodBox (a.left a.pick.1 a.pick.2) ∧ GoodBox (a.right a.pick.1 a.pick.2) := by
  apply g.split
  unfold Box.pick
  have he : a.s.l ≤ a.s.h := by exact_mod_cast h.1.1.trans h.1.2
  split_ifs <;> simp [I.mid]
  omega

lemma verify_ok (p : Params) {a : Box} {t : ℝ} {j : Bool} (q : Quad) (hd : diag q)
    (h : Legal p) (ht : feasibleLength p.s p.d p.f t) (ha : GoodBox a) (hc : Covers a p)
    (n : ℕ) (he : verify q j a n = true) :
    ideal q (data p j t) ≤ (q.bound:ℝ)*U^4 := by
  induction n generalizing a with
  | zero => contradiction
  | succ n ih =>
    obtain ⟨b,hb,h',g'⟩ := ha.trim hc h
    rw [verify,hb] at he
    dsimp only at he
    by_cases hm : enough q (if j then swap (direction b) else direction b) (len b) = true
    · have ht' := hm
      have hh := dir_hits h h' g'
      have hi := first_pos h
      apply block_sum _ hd ((len_spec h h' g').trans ht.1) ht.2
        ((min_positive h).le.trans ht.1) ht'
      cases j
      · exact hh
      exact swap_hits hh hi.1.le hi.2
    · rw [ite_eq_right hm] at he
      obtain ⟨hl,hr⟩ := Bool.and_eq_true_iff.mp he
      obtain ⟨gl,gr⟩ := g'.picked h'
      rcases divide h' b.pick.1 b.pick.2 with hh|hh
      · exact ih gl hh hl
      exact ih gr hh hr

lemma concentration (p : Params) {a : Box} (h : Legal p) (ha : GoodBox a) (hc : Covers a p)
    (n : ℕ) (he : conc a n = true) :
    92*(U:ℝ) ≤ 100*(vector p.s p.d p.f).x := by
  induction n generalizing a with
  | zero => contradiction
  | succ n ih =>
    obtain ⟨b,hb,h',g'⟩ := ha.trim hc h
    rw [conc,hb] at he
    dsimp only at he
    split at he
    next ht =>
      have ht' : 92*(U:ℝ) ≤ 100*((direction b).x.l:ℝ) := by exact_mod_cast ht
      linarith only [ht',(dir_hits h h' g').1.1]
    next ht =>
      obtain ⟨hl,hr⟩ := Bool.and_eq_true_iff.mp he
      obtain ⟨gl,gr⟩ := g'.picked h'
      rcases divide h' b.pick.1 b.pick.2 with hh|hh
      · exact ih gl hh hl
      exact ih gr hh hr

end Small
