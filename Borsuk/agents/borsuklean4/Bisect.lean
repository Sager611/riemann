import Factor

/-! Binary subdivision. A fuel limit affects completeness only. -/
namespace Three.Cert
open Box

lemma Box.Has.cases {a : Box} {x : ℝ} (h : a.Has x) : a.low.Has x ∨ a.high.Has x :=
  (le_total x (val ((a.l+a.h)/2))).imp (fun e => ⟨h.lo,e⟩) (fun e => ⟨e,h.hi⟩)

lemma Cell.Holds.cases {c : Cell} {d : V} {t : Test} (h : c.Holds d t) :
    c.fork.1.Holds d t ∨ c.fork.2.Holds d t := by
  unfold fork
  split
  · exact h.la.cases.imp (fun e => ⟨e,h.nu⟩) (fun e => ⟨e,h.nu⟩)
  exact h.nu.cases.imp (fun e => ⟨h.la,e⟩) (fun e => ⟨h.la,e⟩)

structure Chunk.Holds (d : V) (t : Test) (k : Chunk) : Prop where
  cell : k.cell.Holds d t
  mass : k.mass.Has t.M

lemma Chunk.Holds.cases {k : Chunk} {d : V} {t : Test} (h : k.Holds d t) :
    Holds d t k.fork.1 ∨ Holds d t k.fork.2 := by
  unfold fork
  split
  · exact h.mass.cases.imp (fun e => ⟨h.cell,e⟩) (fun e => ⟨h.cell,e⟩)
  exact h.cell.cases.imp (fun e => ⟨e,h.mass⟩) (fun e => ⟨e,h.mass⟩)

theorem tile_sound {α : Type} (H : α → Prop) {fork : α → α × α} {cut : α → Bool}
    (split : ∀ {c}, H c → H (fork c).1 ∨ H (fork c).2)
    (step : ∀ {c}, H c → cut c = true → False)
    {n : ℕ} {c : α} (hc : H c) (h : tile fork cut n c = true) : False := by
  induction n generalizing c with
  | zero => exact step hc h
  | succ n ih =>
    rw [tile, ite_eq_right (step hc), Bool.and_eq_true] at h
    exact (split hc).elim (fun ha => ih ha h.1) (fun hb => ih hb h.2)

structure Band.Contains (b : Band) (μ : ℝ) : Prop where
  lo : 1024 ≤ b.l
  lower : (b.l:ℝ) ≤ 1024 * μ
  upper : 1024 * μ ≤ b.h

variable {b : Band} {μ : ℝ} {d : V} {t : Test} {sub : Bool}

lemma Band.Contains.pos (h : b.Contains μ) : 0 < μ := by
  have he : (1024:ℝ) ≤ b.l := by exact_mod_cast h.lo
  linarith [h.lower]

lemma Band.Contains.mass (h : b.Contains μ) (g : Mode sub d μ t) :
    (b.mass sub).Has t.M := by
  have hl : (0:ℤ) < b.l := by linarith [h.lo]
  have hl' : (0:ℝ) < b.l := by exact_mod_cast hl
  have hu' : (0:ℝ) < b.h := by linarith [h.pos, h.upper]
  have hu : (0:ℤ) < b.h := by exact_mod_cast hu'
  obtain ⟨_,_,_,hm⟩ := g
  cases sub
  · refine ⟨vone.le.trans hm.1, hm.2.1.trans ((le_trans ?_ (up_div 1536 hl)))⟩
    rw [div_le_div_iff₀ (by linarith [h.pos] : 0 < 2*μ) hl']
    push_cast; linarith [h.lower]
  refine ⟨(down_div 1024 hu).trans (le_trans ?_ hm.1), hm.2.1.trans vone.ge⟩
  rw [div_le_div_iff₀ hu' h.pos]
  push_cast; linarith [h.upper]

lemma Mode.pos (h : Mode sub d μ t) (hμ : 0 < μ) : 0 < t.M := by
  obtain ⟨_,_,_,h⟩ := h
  cases sub
  · exact zero_lt_one.trans_le h.1
  exact (one_div_pos.mpr hμ).trans_le h.1

lemma Mode.max (h : Mode sub d μ t) (hμ : 1 ≤ μ) : t.M ≤ 3 / 2 := by
  obtain ⟨_,_,_,h⟩ := h
  cases sub
  · apply h.2.1.trans
    exact div_le_div_of_nonneg_left (by norm_num) (by norm_num) (by linarith)
  exact h.2.1.trans (by norm_num)

end Three.Cert
