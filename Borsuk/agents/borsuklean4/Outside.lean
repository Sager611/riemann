import Tail

/-! Case 2. Add the remaining points in three stages.
The spare colour is available whenever the k component dominates |b|.
For the others max(i,j) is bounded away from zero. -/
namespace Three.Dense

def Spare (x : Pt) := 1/25 ≤ x.k ∧ x.rad ≤ x.k/15
def Wide (x : Pt) := 1/25 ≤ x.i ∧ 1/25 ≤ x.j

variable {X : Set Pt} {r a : ℝ} {x y : Pt}

lemma well_away (s : Split X) :
    ∃ a : ℝ, 0 < a ∧ a ≤ 1/25 ∧
      ∀ x ∈ X, Core x ∨ ¬ Spare x → a ≤ max x.i x.j := by
  obtain ⟨δ,hd,h⟩ := bound2 s.1 (fun x _ => max x.i x.j) (by fun_prop)
    (fun x _ => 1/25 ≤ x.rad) (isClosed_le (by fun_prop) (by fun_prop))
    (by
      intro x hx _ _ hr
      have g := s.1.good _ hx
      rcases g.1.eq_or_lt with he|he
      · have hb := s.2.1 x hx he.symm
        linarith
      exact he.trans_le (le_max_left _ _))
  refine ⟨min δ (1/25),lt_min hd (by norm_num),min_le_right _ _,?_⟩
  intro x hx hh
  have he : min δ (1/25) ≤ 1/25 := min_le_right _ _
  rcases hh with (hi|hj)|hs
  · exact he.trans (le_trans (by linarith : 1/25 ≤ x.i) (le_max_left _ _))
  · exact he.trans (le_trans (by linarith : 1/25 ≤ x.j) (le_max_right _ _))
  rcases le_or_gt (1/25) x.rad with hr|hr
  · exact (min_le_left _ _).trans (h x hx x hx hr)
  have hk : x.k < 9/10 := by
    by_contra! h'
    exact hs ⟨by linarith,by linarith⟩
  have g := s.1.good _ hx
  linarith only [hk, he, g.2.2.2.2.2.1,g.2.2.2.1,le_max_left x.i x.j,le_max_right x.i x.j]

lemma wide (gx : x.good) (hc : ¬ Core x) (h : ¬ Spare x) (hl : x.rad ≤ 1/500) :
    Wide x := by
  have hk : x.k < 1/25 := by
    by_contra! he
    exact h ⟨he,by linarith⟩
  unfold Core at hc
  push Not at hc
  have he := gx.2.2.2.2.2.1
  have hd := gx.2.2.2.1
  exact ⟨by linarith, by linarith⟩

lemma wide_safe (m : Model X) (ha : 0 < a) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x ∈ X, ∀ y ∈ X, Wide x → x.rad ≤ a/50 →
      a ≤ max y.i y.j → ε ≤ slack x y := by
  obtain ⟨ε,hε,h⟩ := positive m
    (fun x y => Wide x ∧ x.rad ≤ a/50 ∧ a ≤ max y.i y.j)
    (by
      unfold Wide
      simp only [Set.ofPred_and]
      repeat' first | apply IsClosed.inter | apply isClosed_le
      all_goals fun_prop)
    (by
      rintro x hx y hy ⟨⟨hi,hj⟩,hr,he⟩ e
      have gx := m.good _ hx
      have gy := m.good _ hy
      have hp := (Pt.bound gx gy e).trans ((mul_le_of_le_one_right x.rad0 (Pt.rad1 gy)).trans hr)
      rcases le_max_iff.mp he with hi'|hj'
      · linarith only [ha,(Pt.prod_ge gx gy).1.trans hp,
          mul_le_mul hi hi' ha.le (by linarith)]
      linarith only [ha,(Pt.prod_ge gx gy).2.1.trans hp,
        mul_le_mul hj hj' ha.le (by linarith)])
  exact ⟨ε,hε,fun x hx y hy a b c => h _ hx _ hy ⟨a,b,c⟩⟩

def Active (r : ℝ) (x : Pt) := r ≤ x.rad ∧ x.rad/10 ≤ x.k

lemma spare_safe (m : Model X) (hr : 0 < r) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x ∈ X, ∀ y ∈ X, Spare x →
      Spare y ∨ Active r y → ε ≤ slack x y := by
  obtain ⟨ε,hε,h⟩ := positive m (fun x y => Spare x ∧ (Spare y ∨ Active r y))
    (by
      unfold Spare Active
      simp only [Set.ofPred_and,Set.ofPred_or]
      repeat' first | apply IsClosed.inter | apply IsClosed.union | apply isClosed_le
      all_goals fun_prop)
    (by
      rintro x hx y hy ⟨⟨a,b⟩,e⟩ h
      have gx := m.good _ hx
      have gy := m.good _ hy
      have he := (Pt.prod_ge gx gy).2.2.trans (Pt.bound gx gy h)
      have hp : 0 < x.k := by linarith
      have hk : y.rad < 15*y.k := by
        rcases e with ⟨d,f⟩|⟨d,f⟩ <;> linarith
      linarith only [he, mul_lt_mul_of_pos_left hk hp, mul_le_mul_of_nonneg_right b y.rad0])
  exact ⟨ε,hε,fun x hx y hy a b => h _ hx _ hy ⟨a,b⟩⟩

/-- Each case specifies a permitted ink, not a tie-breaking convention. -/
inductive Use (f : Pt → Ink) (B : Basis) (a : ℝ) (x : Pt) : Ink → Prop
  | core : Core x → Use f B a x (f x)
  | spare : Spare x → Use f B a x none
  | wide : Wide x → x.rad ≤ a/50 → Use f B a x (some (false,false))
  | large : a/50 ≤ x.rad → a ≤ max x.i x.j → Use f B a x (some (tint B 0 x))

variable {f : Pt → Ink} {B : Basis} {u : Ink}

lemma Use.extra (h : Use f B a y none) (hf : ∀ x, f x = none → r ≤ x.rad ∧ ¬ Low x) :
    Spare y ∨ Active r y := by
  generalize he : (none : Ink) = b at h
  cases h with
  | core g =>
    have hp := hf _ he.symm
    exact .inr ⟨hp.1,(lt_of_not_ge hp.2).le⟩
  | spare g => exact .inl g
  | wide => contradiction
  | large => contradiction

lemma Use.colored {q : Bits} (h : Use f B a y (some q)) (ha : a ≤ 1/25) :
    a ≤ max y.i y.j := by
  generalize he : (some q : Ink) = b at h
  cases h with
  | core g =>
    rcases g with h|h
    · exact le_max_of_le_left (by linarith)
    exact le_max_of_le_right (by linarith)
  | spare => contradiction
  | wide g => exact le_max_of_le_left (ha.trans g.1)
  | large _ g => exact g

lemma inks (s : Split X) {a w r : ℝ} (ha : 0 < a) (ha' : a ≤ 1/25)
    (hw : Buffer X (a/50) w) (pf : Proper X 0 f)
    (ht : ∀ x, w ≤ x.rad → f x = some (tint B 0 x)) (hr : 0 < r)
    (hf : ∀ x, f x = none → r ≤ x.rad ∧ ¬ Low x) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x ∈ X, ∀ y ∈ X, ∀ q, Use f B a x q → Use f B a y q → ε ≤ slack x y := by
  obtain ⟨u,hu,hu'⟩ := spare_safe s.1 hr
  obtain ⟨v,hv,hv'⟩ := wide_safe s.1 ha
  obtain ⟨g,hg,hg'⟩ := hw.sep
  obtain ⟨p,hp,hp'⟩ := pf
  obtain ⟨d,hd,hd'⟩ := angular s.1 hw.pos
  let ε := min u (min v (min g (min p d)))
  have eu : ε ≤ u := min_le_left _ _
  have ev : ε ≤ v := (min_le_right _ _).trans (min_le_left _ _)
  have eh : ε ≤ min g (min p d) := (min_le_right _ _).trans (min_le_right _ _)
  have eg := eh.trans (min_le_left _ _)
  have ep := eh.trans ((min_le_right _ _).trans (min_le_left _ _))
  have ed := eh.trans ((min_le_right _ _).trans (min_le_right _ _))
  have angular' (x : Pt) (hx : x ∈ X) (y : Pt) (hy : y ∈ X)
      (xw : w ≤ x.rad) (yw : w ≤ y.rad) (e : tint B 0 x = tint B 0 y) : ε ≤ slack x y := by
    by_contra! h
    exact (init_safe _ e).not_gt (hd' _ hx _ hy xw yw (h.trans_le ed)).1
  have mixed (x : Pt) (hx : x ∈ X) (y : Pt) (hy : y ∈ X)
      (cx : Core x) (gy : a/50 ≤ y.rad) (e : f x = some (tint B 0 y)) : ε ≤ slack x y := by
    rcases le_total w x.rad with h|h
    · exact angular' _ hx _ hy h (hw.lt.le.trans gy) (Option.some.inj ((ht _ h).symm.trans e))
    rw [slack_comm];exact eg.trans (hg' _ hy _ hx gy cx h)
  refine ⟨ε,lt_min hu (lt_min hv (lt_min hg (lt_min hp hd))),?_⟩
  intro x hx y hy q xx yy
  have spareX := fun (e : q = none) => Use.extra (e ▸ xx) hf
  have spareY := fun (e : q = none) => Use.extra (e ▸ yy) hf
  have wideX := fun (e : q = some (false,false)) => Use.colored (e ▸ xx) ha'
  have wideY := fun (e : q = some (false,false)) => Use.colored (e ▸ yy) ha'
  generalize hqx : q = qx at xx
  generalize hqy : q = qy at yy
  have e := hqx.symm.trans hqy
  cases xx with
  | spare sp => exact eu.trans (hu' _ hx _ hy sp (spareY hqx))
  | wide g h => exact ev.trans (hv' _ hx _ hy g h (wideY hqx))
  | core cx =>
    cases yy with
    | core cy => exact ep.trans (hp' _ hx _ hy cx cy x.rad0 y.rad0 e)
    | wide g h => rw [slack_comm];exact ev.trans (hv' _ hy _ hx g h (wideX hqy))
    | spare sp => rw [slack_comm];exact eu.trans (hu' _ hy _ hx sp (spareX hqy))
    | large g _ => exact mixed _ hx _ hy cx g e
  | large g _ =>
    cases yy with
    | core cy => rw [slack_comm];exact mixed _ hy _ hx cy g e.symm
    | wide hg' h => rw [slack_comm];exact ev.trans (hv' _ hy _ hx hg' h (wideX hqy))
    | spare => contradiction
    | large k _ => exact angular' _ hx _ hy (hw.lt.le.trans g) (hw.lt.le.trans k) (Option.some.inj e)

end Three.Dense
