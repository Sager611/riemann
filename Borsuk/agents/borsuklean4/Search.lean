import Bisect

/-! The search over the earlier point c. -/
namespace Three.Cert
open Box

structure Query.Holds (z : Query) (d : V) (l μ : ℝ) (t : Test) : Prop where
  dir : z.d.Covers d l
  ctx : Chunk.Holds d t z.k
  pic : z.p.Holds d t
  mem : Mode z.sub d μ t

variable {z : Query} {d v : V} {e : Dir} {l l' μ : ℝ} {t c : Test}
  {p : Pic} {te m : Box} {sub : Bool}

lemma possible_spec (hμ : 1 ≤ μ) (ht : z.Holds d l μ t) (hte : te.Has (v.dot t.P))
    (hp : p.Holds v c) (hc : Mode sub v μ c) (hm : m.Has c.M)
    (h : A d v t c ∨ B d t c) : possible z te p sub m = true := by
  have ht0 := ht.mem.pos (by linarith)
  have hc0 := hc.pos (by linarith)
  have lo := massLo_spec hp hc hm
  have cr := cross_spec ht.pic hp
  simp only [possible, Bool.or_eq_true, Bool.and_eq_true, decide_eq_true_eq]
  rcases h with ⟨hd,hp',ha⟩ | ⟨hd,hp'⟩
  · left
    refine ⟨⟨val_le.mp ((vzero.le.trans hd).trans cr.hi),
      factor_spec ht0 hc0 ht.ctx.mass hm hte hp.dot hc.1 hp' lo⟩, ?_⟩
    by_cases hsub : z.sub = true
    · exact .inl (.inl hsub)
    by_cases he : te.l ≤ p.dot.h
    · exact .inl (.inr he)
    right
    have hu := cap_spec ht0 hc0 ht.ctx.mass hm hte hp.dot hc.1 hp' (lt_of_not_ge he)
    have hlt := hp.dot.hi.trans_lt ((val_lt.mpr (lt_of_not_ge he)).trans_le hte.lo)
    have hn := ht.mem.2.2.2
    rw [ite_eq_right hsub] at hn
    exact alpha_spec ht.pic.r hp.r ht.ctx.mass.lo hu (ht.mem.max hμ)
      ht.ctx.cell.nu (orth_spec ht.dir hp) hn.2.2.2 (ha hn.1 hlt)
  · right
    have h0 : 0 ≤ d.dot c.P := by
      by_contra! hneg
      have hk : 0 < Kfac t c := zero_lt_one.trans_le (le_max_left _ _)
      exact not_lt_of_ge (ht.mem.1.trans hp') (mul_neg_of_pos_of_neg hk hneg)
    exact ⟨val_le.mp ((cr.lo.trans hd).trans vzero.ge),
      factor_spec ht0 hc0 ht.ctx.mass hm ht.pic.dot (proj_spec ht.dir hp) h0 hp' lo⟩

lemma reject_spec {b : Band} (hμ : 1 ≤ μ) (hb : b.Contains μ)
    (ht : z.Holds d l μ t) (he : e.Covers v l') (hc : Mode sub v μ c)
    (h : A d v t c ∨ B d t c) (hc' : (cbox e sub).Holds v c)
    (hh : kill b z e = true) : False := by
  let x := turn z.d e z.k.cell
  have hr : tile Cell.fork (reject z e x sub (b.mass sub)) 24 (cbox e sub) = true := by
    simp only [kill, Bool.and_eq_true] at hh
    cases sub
    · exact hh.1.2
    exact hh.2
  refine tile_sound (fun a : Cell => a.Holds v c) (fork := Cell.fork)
    (fun h => h.cases) ?_ hc' hr
  intro a ha hr'
  have hp := plotting he ha
  have h₁ := valid_spec he hp hc (hb.mass hc)
  have h₂ := possible_spec hμ ht (turning ht.dir he ht.ctx.cell) hp hc (hb.mass hc) h
  simp only [reject, x, h₁, h₂, Bool.and_self, Bool.not_true, Bool.false_eq_true] at hr'

end Three.Cert
