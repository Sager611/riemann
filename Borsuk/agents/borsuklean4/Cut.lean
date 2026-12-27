import Bounds

/-! Discarding a box of t is justified by one earlier direction
against both kinds of c. -/
namespace Three.Cert
open Box

variable {b : Band} {d v : V} {e f : Dir} {l l' μ : ℝ} {t : Test} {sub : Bool}

lemma startC {c : Test} (he : e.Covers v l') (hv : Safe v) (hμ : 1 ≤ μ)
    (hc : Mode sub v μ c) (hl : v.lam c.P ≤ l') (hl' : l' ≤ 1) : (cbox e sub).Holds v c := by
  refine ⟨⟨?_, hl.trans he.L.hi⟩, hc.nu hμ hv (by linarith)⟩
  change val (-e.x.h) ≤ _
  rw [val_neg]
  unfold V.lam
  linarith only [hc.1, he.x.hi]

lemma startT (hb : b.Contains μ) (he : e.Covers d l) (hd : Safe d) (hμ : 1 ≤ μ)
    (ht : Mode sub d μ t) (hl : l ≤ d.lam t.P) (hl' : d.lam t.P ≤ 3) :
    Chunk.Holds d t (initial b e sub) := by
  have he3 : val (3*Q) = 3 := by norm_num [val,Q]
  exact ⟨⟨⟨he.L.lo.trans hl,hl'.trans he3.ge⟩,ht.nu hμ hd hl'⟩,hb.mass ht⟩

lemma kill_spec {z : Query} (hμ : 1 ≤ μ) (hb : b.Contains μ)
    (ht : z.Holds d l μ t) (he : e.Covers v l') (hv : Safe v) (hl : l' ≤ 1)
    (h : Prior d μ t v l') (hk : kill b z e = true) : False := by
  rcases h with hf | ⟨c,hc,hlc,ha⟩
  · have hh := turning ht.dir he ht.ctx.cell
    let x := turn z.d e z.k.cell
    have hg : 3 * e.x.h < 2 * x.l := by
      simp only [kill, Bool.and_eq_true, decide_eq_true_eq] at hk
      exact hk.1.1.1.2
    have h' : (3:ℝ) * e.x.h < 2 * x.l := by exact_mod_cast hg
    have hl' : 3 * val e.x.h < 2 * val x.l := by
      unfold val; have hq := qpos; field_simp; exact h'
    unfold F at hf
    have hlo : val x.l ≤ v.dot t.P := hh.lo
    linarith only [hl', he.x.hi, hlo, hf]
  obtain ⟨s,hs⟩ := mode hc
  exact reject_spec hμ hb ht he hs ha (startC he hv hμ hs hlc hl) hk

def History (d : V) (μ : ℝ) (t : Test) (prev : List Dir) : Prop :=
  ∀ f ∈ prev, ∃ v l', f.Covers v l' ∧ Safe v ∧ l' ≤ 1 ∧ Prior d μ t v l'

lemma exclude_spec {k : Chunk} {prev : List Dir} (hμ : 1 ≤ μ) (hb : b.Contains μ)
    (ht : Mode sub d μ t) (he : e.Covers d l) (hi : History d μ t prev)
    (hc : Chunk.Holds d t k) (hx : exclude b e prev sub k = true) : False := by
  have hp := plotting he hc.cell
  have hn := valid_spec he hp ht hc.mass
  simp only [exclude, hn, Bool.not_true, Bool.false_or, List.any_eq_true] at hx
  obtain ⟨u,hu,hk⟩ := hx
  obtain ⟨v,l',hf,hs,hl,h⟩ := hi u hu
  exact kill_spec hμ hb (z := ⟨e,k,plot e k.cell,sub⟩) ⟨he,hc,hp,ht⟩ hf hs hl h hk

lemma step_spec {prev : List Dir} (hμ : 1 ≤ μ) (hb : b.Contains μ)
    (ht : Mode sub d μ t) (he : e.Covers d l) (hd : Safe d)
    (hi : History d μ t prev) (hl' : d.lam t.P ≤ 3) (hs : step b e prev = true) :
    d.lam t.P < l := by
  by_contra! h
  have hc := startT hb he hd hμ ht h hl'
  have hu : tile Chunk.fork (exclude b e prev sub) 44 (initial b e sub) = true := by
    rw [step, Bool.and_eq_true] at hs
    cases sub
    · exact hs.1
    exact hs.2
  exact tile_sound (Chunk.Holds d t) (fun h => h.cases) (exclude_spec hμ hb ht he hi) hc hu

end Three.Cert
