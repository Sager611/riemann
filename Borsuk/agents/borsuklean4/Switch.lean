import Route

/-! Compact transition across a single step. -/
namespace Three.Dense

def Proper (X : Set Pt) (a : ℝ) (f : Pt → Ink) : Prop :=
  ∃ ε : ℝ, 0 < ε ∧ ∀ x ∈ X, ∀ y ∈ X, Core x → Core y →
    a ≤ x.rad → a ≤ y.rad → f x = f y → ε ≤ slack x y

structure Buffer (X : Set Pt) (u v : ℝ) : Prop where
  pos : 0 < v
  lt : v < u
  sep : ∃ ε : ℝ, 0 < ε ∧ ∀ x ∈ X, ∀ y ∈ X, u ≤ x.rad → Core y → y.rad ≤ v → ε ≤ slack x y

variable {X : Set Pt} {u v w δ : ℝ} {z : Slide} {x y : Pt} {f : Pt → Ink}

lemma buffer (s : Split X) (hu : 0 < u) : ∃ v, Buffer X u v := by
  obtain ⟨v,p,l,h⟩ := levels s hu
  exact ⟨v,p,l,h⟩

def Change (X : Set Pt) (z : Slide) (δ u v : ℝ) (x : Pt) (a : Ink) : Prop :=
  (a = some (tint z.B z.t x) ∧ (u ≤ x.rad ∨ (Low x ∧ ¬ Reach X z δ x) ∨ ¬ Flip z x)) ∨
  (a = some (tint z.B z.r x) ∧ (x.rad ≤ v ∨ (Low x ∧ Reach X z δ x) ∨ ¬ Flip z x)) ∨
  (a = none ∧ ¬ Low x ∧ Flip z x)

lemma change_exists (hu : v < u)
    (_h : ∀ x, Reach X z δ x → x.rad < u) :
    ∃ f : Pt → Ink, ∀ x, Change X z δ u v x (f x) ∧
      (u ≤ x.rad → f x = some (tint z.B z.t x)) ∧
      (x.rad ≤ v → f x = some (tint z.B z.r x)) := by
  classical
  have aux (x : Pt) : ∃ a : Ink, Change X z δ u v x a ∧
      (u ≤ x.rad → a = some (tint z.B z.t x)) ∧
      (x.rad ≤ v → a = some (tint z.B z.r x)) := by
    rcases le_or_gt u x.rad with hi|hi
    · exact ⟨_,.inl ⟨rfl,.inl hi⟩,fun _ => rfl,fun e => (hu.not_ge (hi.trans e)).elim⟩
    rcases le_or_gt x.rad v with lo|lo
    · exact ⟨_,.inr (.inl ⟨rfl,.inl lo⟩),fun e => (hi.not_ge e).elim,fun _ => rfl⟩
    suffices ∃ a, Change X z δ u v x a by
      obtain ⟨a,ha⟩ := this
      exact ⟨a,ha,fun e => (hi.not_ge e).elim,fun e => (lo.not_ge e).elim⟩
    by_cases l : Low x
    · by_cases r : Reach X z δ x
      · exact ⟨_,.inr (.inl ⟨rfl,.inr (.inl ⟨l,r⟩)⟩)⟩
      exact ⟨_,.inl ⟨rfl,.inr (.inl ⟨l,r⟩)⟩⟩
    by_cases hf : Flip z x
    · exact ⟨_,.inr (.inr ⟨rfl,l,hf⟩)⟩
    exact ⟨_,.inl ⟨rfl,.inr (.inr hf)⟩⟩
  exact Classical.axiomOfChoice aux

lemma switch_safe (s : Split X) (hv : Buffer X δ v) (hw : Buffer X u w) (hdu : δ ≤ u)
    (reach : ∀ x, Reach X z δ x → x.rad < w)
    (h : ∀ x, Change X z δ u v x (f x)) {a : ℝ} (ha : 0 < a) : Proper X a f := by
  obtain ⟨b,hb,hb'⟩ := apart s.1
  obtain ⟨c,hc,hc'⟩ := angular s.1 ha
  obtain ⟨e,he,he'⟩ := hv.sep
  obtain ⟨l,hl,hl'⟩ := hw.sep
  let ε := min δ (min b (min c (min e l)))
  have hd := hv.pos.trans hv.lt
  have hp : 0 < ε := lt_min hd (lt_min hb (lt_min hc (lt_min he hl)))
  have d0 : ε ≤ δ := min_le_left _ _
  have b0 : ε ≤ b := (min_le_right _ _).trans (min_le_left _ _)
  have c0 : ε ≤ c :=
    (min_le_right _ _).trans ((min_le_right _ _).trans (min_le_left _ _))
  have p0 : ε ≤ min e l :=
    (min_le_right _ _).trans ((min_le_right _ _).trans (min_le_right _ _))
  have e0 := p0.trans (min_le_left _ _)
  have l0 := p0.trans (min_le_right _ _)
  have mixed (x y : Pt) (hx : x ∈ X) (hy : y ∈ X) (cx : Core x) (cy : Core y)
      (ax : a ≤ x.rad) (ay : a ≤ y.rad)
      (hs : slack x y < ε)
      (rx : x.rad ≤ v ∨ (Low x ∧ Reach X z δ x) ∨ ¬ Flip z x)
      (ry : u ≤ y.rad ∨ (Low y ∧ ¬ Reach X z δ y) ∨ ¬ Flip z y)
      (eq : tint z.B z.r x = tint z.B z.t y) : False := by
    have o := hb' _ hx _ hy cx cy (hs.trans_le b0)
    obtain ⟨hdot,hp'⟩ := hc' _ hx _ hy ax ay (hs.trans_le c0)
    have gx := s.1.good _ hx
    have gy := s.1.good _ hy
    have fx : Flip z x := fun h =>
      state z.B (z.lt.trans_le z.hi).le gx gy o hdot (h.trans eq)
    have fy : Flip z y := fun h =>
      state z.B z.hi gx gy o hdot (eq.trans h)
    have hcl : Close x y := by
      have hh := dot_err fx.close fy.close
      rw [perpendicular z gx gy o] at hh
      exact ⟨o,hdot,hp' (by linarith [(abs_le.mp hh).1])⟩
    have hy' : y.rad < u := by
      rcases rx with rx|rx|rx
      · by_contra! h'
        have hy0 := e0.trans (he' _ hy _ hx (hdu.trans h') cx rx)
        rw [slack_comm] at hy0
        exact hs.not_ge hy0
      · by_contra! h'
        have hy0 := l0.trans (hl' _ hy _ hx h' cx (reach x rx.2).le)
        rw [slack_comm] at hy0
        exact hs.not_ge hy0
      exact (rx fx).elim
    have lowy : Low y ∧ ¬ Reach X z δ y := by
      rcases ry with h|h|h
      · exact (hy'.not_ge h).elim
      · exact h
      exact (h fy).elim
    have hh := mark hy cy lowy.1 (ha.trans_le ay) fy
    apply lowy.2
    rcases rx with rx|rx|rx
    · apply seed hh
      by_contra! h'
      have hy0 := e0.trans (he' _ hy _ hx h'.le cx rx)
      rw [slack_comm] at hy0
      exact hs.not_ge hy0
    · exact rx.2.more hh hcl (hs.trans_le d0) (z.ref_turn gx gy o fx fy eq)
    exact (rx fx).elim
  refine ⟨ε,hp,?_⟩
  intro x hx y hy cx cy ax ay eq
  by_contra! hs
  have o := hb' _ hx _ hy cx cy (hs.trans_le b0)
  obtain ⟨hdot,hp'⟩ := hc' _ hx _ hy ax ay (hs.trans_le c0)
  have gx := s.1.good _ hx
  have gy := s.1.good _ hy
  rcases h x with ⟨ex,rx⟩|⟨ex,rx⟩|⟨ex,lx,fx⟩ <;>
    rcases h y with ⟨ey,ry⟩|⟨ey,ry⟩|⟨ey,ly,fy⟩ <;> rw [ex,ey] at eq <;> try contradiction
  · exact state _ (z.lt.trans_le z.hi).le gx gy o hdot (Option.some.inj eq)
  · exact mixed y x hy hx cy cx ay ax (by rw [slack_comm];exact hs) ry rx (Option.some.inj eq.symm)
  · exact mixed x y hx hy cx cy ax ay hs rx ry (Option.some.inj eq)
  · exact state _ z.hi gx gy o hdot (Option.some.inj eq)
  have hh := dot_err fx.close fy.close
  rw [perpendicular z gx gy o] at hh
  exact Close.no_high ⟨o,hdot,hp' (by linarith [(abs_le.mp hh).1])⟩ lx ly gx gy

end Three.Dense
