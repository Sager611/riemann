import Residual

noncomputable section
namespace Small

def Legal4 (p : Vec Params) :=
  Legal p.x ∧ Legal p.y ∧ Legal p.z ∧ Legal p.t
def lengths (p : Vec Params) (l : Vec ℝ) :=
  feasibleLength p.x.s p.x.d p.x.f l.x ∧ feasibleLength p.y.s p.y.d p.y.f l.y ∧
  feasibleLength p.z.s p.z.d p.z.f l.z ∧ feasibleLength p.t.s p.t.d p.t.f l.t
def valid4 (p : Vec Params) (l : Vec ℝ) :=
  saturated (data p.x false l.x) (data p.y true l.y) (data p.z false l.z) (data p.t true l.t)

lemma safe_ok {p : Vec Params} {l : Vec ℝ} (h : Legal4 p) (e : lengths p l)
    (v : valid4 p l) {a : Vec Box} (hg : Ready a) (hm : Match a p)
    (c : Cert) (hc : ∃ z, c = parse z) : safe c a = false := by
  apply Bool.eq_false_iff.mpr
  intro h'
  simp only [safe,Bool.and_eq_true] at h'
  obtain ⟨⟨⟨⟨⟨h₁,h₂⟩,h₃⟩,h₄⟩,h₅⟩,h₆⟩ := h'
  have hs : Qsym c := by
    obtain ⟨_,rfl⟩ := hc
    exact ⟨⟨rfl,rfl,rfl,rfl,rfl,rfl⟩,⟨rfl,rfl,rfl,rfl,rfl,rfl⟩,
      ⟨rfl,rfl,rfl,rfl,rfl,rfl⟩,⟨rfl,rfl,rfl,rfl,rfl,rfl⟩⟩
  exact reject c _ _ _ _ hs h₁ h₂
    (verify_ok _ _ hs.1 h.1 e.1 hg.1 hm.1 _ h₃)
    (verify_ok _ _ hs.2.1 h.2.1 e.2.1 hg.2.1 hm.2.1 _ h₄)
    (verify_ok _ _ hs.2.2.1 h.2.2.1 e.2.2.1 hg.2.2.1 hm.2.2.1 _ h₅)
    (verify_ok _ _ hs.2.2.2 h.2.2.2 e.2.2.2 hg.2.2.2 hm.2.2.2 _ h₆) v

lemma live_ok {p : Vec Params} (h : Legal4 p) {a : Vec Box} (hg : Ready a) (hm : Match a p) :
    dead a = false := by
  obtain ⟨_,x,_⟩ := hg.1.trim hm.1 h.1
  obtain ⟨_,y,_⟩ := hg.2.1.trim hm.2.1 h.2.1
  obtain ⟨_,z,_⟩ := hg.2.2.1.trim hm.2.2.1 h.2.2.1
  obtain ⟨_,w,_⟩ := hg.2.2.2.trim hm.2.2.2 h.2.2.2
  simp [dead,x,y,z,w]

end Small
