import Reduce

/-! Case 2. Two blind contacts, and local positive margins for distant scales. -/
namespace Three.Dense
open Set

def Core (x : Pt) : Prop := 9/10 ≤ x.i ∨ 9/10 ≤ x.j
def Low (x : Pt) : Prop := x.k ≤ x.rad/10
def Opp (x y : Pt) : Prop :=
  (9/10 ≤ x.i ∧ 9/10 ≤ y.j) ∨ (9/10 ≤ x.j ∧ 9/10 ≤ y.i)

def Close (x y : Pt) : Prop :=
  Opp x y ∧ x.b.dot y.b < 0 ∧ x.prod y ≤ (x.rad*y.rad)/1000

def Split (X : Set Pt) : Prop := Model X ∧ Blind X Pt.i ∧ Blind X Pt.j

variable {X : Set Pt} {x y : Pt} {r : ℝ}

lemma core_closed : IsClosed {x | Core x} :=
  (isClosed_le continuous_const Pt.ci).union (isClosed_le continuous_const Pt.cj)

lemma Opp.symm (h : Opp x y) : Opp y x := h.elim
  (fun h => .inr h.symm) (fun h => .inl h.symm)

lemma Close.symm (h : Close x y) : Close y x := by
  obtain ⟨a,b,c⟩ := h
  refine ⟨a.symm, by rw [V.comm]; exact b,?_⟩
  unfold Pt.prod at *
  linarith

lemma Close.no_high (h : Close x y) (a : ¬ Low x) (b : ¬ Low y) (gx : x.good) (gy : y.good) :
    False := by
  have he := (Pt.prod_ge gx gy).2.2.trans h.2.2
  have h₁ := lt_of_not_ge a
  have h₂ := lt_of_not_ge b
  have h₂' : 0 < y.k := (div_nonneg y.rad0 (by norm_num)).trans_lt h₂
  linarith only [he,mul_lt_mul_of_pos_right h₁ h₂',
    mul_le_mul_of_nonneg_left h₂.le x.rad0,mul_nonneg x.rad0 y.rad0]

lemma Pt_pair_pos (g : x.good) (h : y.good) (hu : slack x y = 0)
    (hx : 0 < x.rad) (hy : 0 < y.rad) : x.b.dot y.b < 0 := by
  have aux {a : Pt} (ga : a.good) (ha : 0 < a.rad) : a.reg := by
    obtain ⟨i,j,k⟩ := Pt.rad_t ga
    have hr := sq_pos_of_pos ha
    exact Pt.reg_of_t ga (by linarith) (by linarith) (by linarith)
  exact Pt.strict g h (aux g hx) (aux h hy) hu

lemma bound2 (m : Model X) (p : Pt → Pt → ℝ) (hp : Continuous (fun z : Pt × Pt => p z.1 z.2))
    (P : Pt → Pt → Prop) (hP : IsClosed {z : Pt × Pt | P z.1 z.2})
    (h : ∀ x ∈ X, ∀ y ∈ X, P x y → 0 < p x y) :
    ∃ r : ℝ, 0 < r ∧ ∀ x ∈ X, ∀ y ∈ X, P x y → r ≤ p x y := by
  let A := (X ×ˢ X) ∩ {z : Pt × Pt | P z.1 z.2}
  have hc : IsCompact A := (m.compact.prod m.compact).inter_right hP
  rcases A.eq_empty_or_nonempty with he|he
  · exact ⟨1,one_pos,fun x hx y hy hu =>
      False.elim (by have ha : (x,y) ∈ A := ⟨⟨hx,hy⟩,hu⟩; rw [he] at ha;exact ha)⟩
  obtain ⟨⟨x,y⟩,⟨⟨hx,hy⟩,hxy⟩,hm⟩ := hc.exists_isMinOn he hp.continuousOn
  exact ⟨_,h _ hx _ hy hxy,fun x hx y hy h => hm (a := (x,y)) ⟨⟨hx,hy⟩,h⟩⟩

lemma positive (m : Model X) (P : Pt → Pt → Prop)
    (hP : IsClosed {z : Pt × Pt | P z.1 z.2})
    (h : ∀ x ∈ X, ∀ y ∈ X, P x y → slack x y = 0 → False) :
    ∃ r : ℝ, 0 < r ∧ ∀ x ∈ X, ∀ y ∈ X, P x y → r ≤ slack x y :=
  bound2 m slack (by fun_prop) P hP
    (fun x hx y hy hp => lt_of_le_of_ne (m.compat x hx y hy) (fun e => h x hx y hy hp e.symm))

lemma levels (h : Split X) (hr : 0 < r) :
    ∃ u : ℝ, 0 < u ∧ u < r ∧ ∃ ε : ℝ, 0 < ε ∧
      ∀ x ∈ X, ∀ y ∈ X, r ≤ x.rad → Core y → y.rad ≤ u → ε ≤ slack x y := by
  obtain ⟨δ,hδ,hd⟩ := bound2 h.1 (fun _ y => y.rad) (by fun_prop)
    (fun x y => r ≤ x.rad ∧ Core y ∧ slack x y = 0)
    (by
      simp only [ofPred_and]
      refine (isClosed_le ?_ ?_).inter ((core_closed.preimage continuous_snd).inter
        (isClosed_eq ?_ ?_))
      all_goals fun_prop) (by
      rintro x hx y hy ⟨a,b,e⟩
      by_contra! h0
      have gx := h.1.good _ hx
      have gy := h.1.good _ hy
      have he := Pt.bound gx gy e
      rw [le_antisymm h0 y.rad0,mul_zero] at he
      rcases b with b|b
      · have hi := (Pt.prod_ge gx gy).1.trans he
        have hz : x.i = 0 := by nlinarith [gx.1]
        linarith [h.2.1 x hx hz]
      have hi := (Pt.prod_ge gx gy).2.1.trans he
      have hz : x.j = 0 := by nlinarith [gx.2.1]
      linarith [h.2.2 x hx hz])
  let u := min (δ/2) (r/2)
  obtain ⟨ε,hε,he⟩ := positive h.1 (fun x y => r ≤ x.rad ∧ Core y ∧ y.rad ≤ u)
    (by
      simp only [ofPred_and]
      refine (isClosed_le ?_ ?_).inter ((core_closed.preimage continuous_snd).inter
        (isClosed_le ?_ ?_))
      all_goals fun_prop)
    (by
      rintro x hx y hy ⟨a,b,c⟩ e
      have hh := hd _ hx _ hy ⟨a,b,e⟩
      have hu : u ≤ δ/2 := min_le_left _ _
      linarith)
  exact ⟨u,lt_min (by positivity) (by positivity),(min_le_right _ _).trans_lt (by linarith),
    ε,hε,fun x hx y hy a b c => he x hx y hy ⟨a,b,c⟩⟩

end Three.Dense
