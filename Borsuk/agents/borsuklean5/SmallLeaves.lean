import Unsat
import DistanceTest

noncomputable section
namespace Small

lemma active_ok {p : Vec Params} {l : Vec ℝ} (h : Legal4 p) (e : lengths p l)
    {k u : ℝ} (h₀ : Compatible false k u) (h₁ : distTest p.x p.y l.x l.y k u ≤ 0)
    {a : Vec Box} (hg : Ready a) (hm : Match a p) : impossible a = false := by
  obtain ⟨b,hb,hb',hgb⟩ := hg.1.trim hm.1 h.1
  obtain ⟨c,hc,hc',hgc⟩ := hg.2.1.trim hm.2.1 h.2.1
  rw [impossible,hb,hc]
  exact Bool.eq_false_iff.mpr (fun he => not_lt_of_ge h₁
    (test_ok h₀ h.1 h.2.1 e.1 e.2.1 hb' hc' hgb hgc he))

lemma pass {p : Vec Params} {l : Vec ℝ} (h : Legal4 p) (e : lengths p l)
    {k u : ℝ} (h₀ : Compatible false k u) (h₁ : distTest p.x p.y l.x l.y k u ≤ 0)
    (v : valid4 p l) (ho : |p.y.d| ≤ p.x.d) : Pass p :=
  ⟨ho,fun _ => live_ok h, fun _ => active_ok h e h₀ h₁, fun _ => safe_ok h e v⟩

lemma qsplit {a : Box} {p : Params} (g : GoodBox a) (h : Covers a p) :
    GoodBox (a.left (splitQ a).1 (splitQ a).2) ∧ GoodBox (a.right (splitQ a).1 (splitQ a).2) := by
  apply g.split
  unfold splitQ
  have he : a.s.l ≤ a.s.h := by exact_mod_cast h.1.1.trans h.1.2
  split_ifs <;> simp [I.mid]
  omega

lemma separate_ok {p q : Params} {x y k l : ℝ} (h : Compatible true k l)
    (hp : Legal p) (hq : Legal q) (ht : feasibleLength p.s p.d p.f x)
    (ht' : feasibleLength q.s q.d q.f y) {a b : Box} (ha : GoodBox a) (hb : GoodBox b)
    (h₁ : Covers a p) (h₂ : Covers b q) (n : ℕ) (he : separate a b n = true) :
    0 < outerDist p q x y k l := by
  induction n generalizing a b with
  | zero => contradiction
  | succ n ih =>
    obtain ⟨r,hr,hr',gr⟩ := ha.trim h₁ hp
    obtain ⟨s,hs,hs',gs⟩ := hb.trim h₂ hq
    rw [separate,hr,hs] at he
    dsimp only at he
    split at he
    next ht'' => exact test_ok h hp hq ht ht' hr' hs' gr gs ht''
    split at he
    · obtain ⟨hl,hh⟩ := Bool.and_eq_true_iff.mp he
      obtain ⟨gl,gh⟩ := qsplit gr hr'
      rcases divide hr' (splitQ r).1 (splitQ r).2 with hm|hm
      · exact ih gl gs hm hs' hl
      exact ih gh gs hm hs' hh
    obtain ⟨hl,hh⟩ := Bool.and_eq_true_iff.mp he
    obtain ⟨gl,gh⟩ := qsplit gs hs'
    rcases divide hs' (splitQ s).1 (splitQ s).2 with hm|hm
    · exact ih gr gl hr' hm hl
    exact ih gr gh hr' hm hh

lemma initial {p : Params} (h : Legal p) : Covers full p := by
  obtain ⟨hs,hu,hf,hd,_⟩ := h
  rw [abs_le] at hf
  have hn := neg_le_abs p.d
  have hl := le_abs_self p.d
  norm_num [U] at hu hd
  norm_num [Covers,Inside,full,Mem]
  exact ⟨⟨hs,by linarith⟩,⟨by linarith,by linarith⟩,by linarith,by linarith⟩

lemma enters {p : Vec Params} (h : Legal4 p) (h' : |p.y.d| ≤ p.x.d) : Match rootBox p := by
  have hm := initial h.1
  refine ⟨⟨hm.1,⟨?_,hm.2.1.2⟩,hm.2.2⟩,initial h.2.1,initial h.2.2.1,initial h.2.2.2⟩
  change ((0:ℤ):ℝ) ≤ p.x.d
  simpa using (abs_nonneg _).trans h'

end Small
