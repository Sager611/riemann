import Switch

/-! Case 2. Glue at a scale with no long links. Induct from the terminal
state to the ordinary quadrant rule. -/
namespace Three.Dense

def Tail (X : Set Pt) (B : Basis) (t : ℝ) : Prop :=
  ∀ u : ℝ, 0 < u → ∃ f : Pt → Ink, Proper X 0 f ∧
    (∀ x, u ≤ x.rad → f x = some (tint B t x)) ∧ (∃ w : ℝ, 0 < w ∧ ∀ x, f x = none → w ≤ x.rad ∧ ¬ Low x)

variable {X : Set Pt} {B : Basis} {u w v δ : ℝ} {z : Slide} {x y : Pt} {f g : Pt → Ink}

lemma splice (b : Buffer X v w)
    (h : Proper X w f) (k : Proper X 0 g)
    (he : ∀ x, w ≤ x.rad → x.rad ≤ v → f x = g x) :
    Proper X 0 (fun x => if x.rad ≤ v then g x else f x) := by
  obtain ⟨ε,hε,h⟩ := h
  obtain ⟨η,hη,k⟩ := k
  obtain ⟨l,hl,p⟩ := b.sep
  let a := min ε (min η l)
  have he' : a ≤ ε := min_le_left _ _
  have hn : a ≤ η := (min_le_right _ _).trans (min_le_left _ _)
  have hp : a ≤ l := (min_le_right _ _).trans (min_le_right _ _)
  have aux (x y : Pt) (hx : x ∈ X) (hy : y ∈ X) (cx : Core x) (cy : Core y)
      (vx : x.rad ≤ v) (vy : v < y.rad) (e : g x = f y) : a ≤ slack x y := by
    rcases le_total w x.rad with hw|hw
    · exact he'.trans (h _ hx _ hy cx cy hw (b.lt.trans vy).le ((he _ hw vx).trans e))
    rw [slack_comm];exact hp.trans (p _ hy _ hx vy.le cx hw)
  refine ⟨a,lt_min hε (lt_min hη hl),?_⟩
  intro x hx y hy cx cy ax ay eq
  dsimp only at eq
  split at eq <;> split at eq
  next => exact hn.trans (k _ hx _ hy cx cy ax ay eq)
  next l r => exact aux _ _ hx hy cx cy l (lt_of_not_ge r) eq
  next l r => rw [slack_comm];exact aux _ _ hy hx cy cx r (lt_of_not_ge l) eq.symm
  next l r => exact he'.trans (h _ hx _ hy cx cy (by linarith [b.lt]) (by linarith [b.lt]) eq)

lemma Reach.increase (h : Reach X z δ x) (hv : δ ≤ v) : Reach X z v x := by
  obtain ⟨n,f,d,c,lo,hx,he⟩ := h
  exact ⟨n,f,d,⟨c.at',fun i hi =>
    ⟨(c.link _ hi).1,(c.link _ hi).2.1.trans_le hv,(c.link _ hi).2.2⟩⟩,
    lo.trans hv,hx,he⟩

lemma tail_step (s : Split X) (h : ¬ Blocked X z.B.up z.base) (k : Tail X z.B z.r) :
    Tail X z.B z.t := by
  intro u hu
  obtain ⟨w,hw⟩ := buffer s hu
  obtain ⟨δ',hd,hd'⟩ := unblocked h hw.pos
  let δ := min δ' w
  have hd0 : 0 < δ := lt_min hd hw.pos
  have hdw : δ ≤ w := min_le_right _ _
  have hr (x : Pt) (hx : Reach X z δ x) : x.rad < w :=
    hd' _ (hx.increase (min_le_left _ _))
  obtain ⟨v,hv⟩ := buffer s hd0
  have hvu := hv.lt.trans (hdw.trans_lt hw.lt)
  obtain ⟨f,hf⟩ := change_exists (X := X) (z := z) (δ := δ) hvu
    (fun x hx => (hr x hx).trans hw.lt)
  obtain ⟨a,ha⟩ := buffer s hv.pos
  have pf := switch_safe s hv hw (hdw.trans hw.lt.le) hr (fun x => (hf x).1) ha.pos
  obtain ⟨g,pg,hg,w',hw',hg'⟩ := k a ha.pos
  have he (x : Pt) (h₁ : a ≤ x.rad) (h₂ : x.rad ≤ v) : f x = g x :=
    ((hf x).2.2 h₂).trans (hg x h₁).symm
  refine ⟨_,splice ha pf pg he,?_,?_⟩
  · intro x hx
    rw [ite_eq_right (not_le_of_gt (hvu.trans_le hx))]
    exact (hf x).2.1 hx
  refine ⟨min v w',lt_min hv.pos hw',?_⟩
  intro x hx
  split at hx
  · exact ⟨(min_le_right _ _).trans (hg' _ hx).1,(hg' _ hx).2⟩
  next hvl =>
   refine ⟨(min_le_left _ _).trans (le_of_not_ge hvl),?_⟩
   rcases (hf x).1 with ⟨e,_⟩|⟨e,_⟩|⟨_,h',_⟩
   · rw [e] at hx; contradiction
   · rw [e] at hx; contradiction
   exact h'

lemma terminal (s : Split X) (B : Basis) : Tail X B 1 := by
  intro u hu
  let f (x : Pt) : Ink := some (tint B 1 x)
  obtain ⟨ε,hε,h⟩ := apart s.1
  refine ⟨f,⟨ε,hε,?_⟩,fun _ _ => rfl,1,one_pos,fun _ e => nomatch e⟩
  intro x hx y hy cx cy _ _ e
  have aux {x y : Pt} (g : y.good) (hi : I x) (hj : J y)
      (he : tint B 1 x = tint B 1 y) : False := by
    rw [tint_i B 1 hi,tint_j B 1 g hj] at he
    simp [bit] at he
    grind
  by_contra! h'
  rcases h _ hx _ hy cx cy h' with ⟨hi,hj⟩|⟨hj,hi⟩
  · exact aux (s.1.good _ hy) hi hj (Option.some.inj e)
  exact aux (s.1.good _ hx) hi hj (Option.some.inj e.symm)

theorem tail (s : Split X) : ∃ B, Tail X B 0 := by
  obtain ⟨B,hB⟩ := route s
  let N := 1000000
  let p (n : ℕ) := 1 - (n : ℝ)/1000000
  have aux (n : ℕ) (hn : n ≤ N) : Tail X B (p n) := by
    induction n with
    | zero => simpa [p] using terminal s B
    | succ n ih =>
      have hn' : (n : ℝ) + 1 ≤ 1000000 := by
        change n+1 ≤ 1000000 at hn
        exact_mod_cast hn
      let z : Slide := ⟨B,p (n+1),p n,by unfold p;push_cast;linarith,
        by unfold p;have := Nat.cast_nonneg (α := ℝ) n;linarith,
        by unfold p;push_cast;linarith,by unfold p;push_cast;linarith⟩
      exact tail_step s (hB z rfl) (ih (Nat.le_of_succ_le hn))
  have he : p N = 0 := by norm_num [p,N]
  exact ⟨B, he ▸ aux N le_rfl⟩

end Three.Dense
