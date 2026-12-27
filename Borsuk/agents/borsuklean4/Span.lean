import Conflict

namespace Three.Dense

variable {X : Set Pt} {b : Bool} {a : V} {n : ℕ} {f : ℕ → Pt} {d : ℕ → V} {δ : ℝ}

def Guard (X : Set Pt) (r u : ℝ) (k : ℕ) : Prop :=
  ∀ {b a n δ f d}, Chain X b a δ n f d → δ ≤ u →
    ∀ i j, i ≤ n → j ≤ n → i ≤ j+k → j ≤ i+k → (f i).rad ≤ u → (f j).rad < r

lemma guard (s : Split X) (k : ℕ) {r : ℝ} (hr : 0 < r) :
    ∃ u : ℝ, 0 < u ∧ u < r ∧ Guard X r u k := by
  induction k generalizing r with
  | zero =>
    refine ⟨r/2, by positivity, by linarith,?_⟩
    intro b a n δ f d c hδ i j hi hj h h' hu
    have e : j = i := by omega
    rw [e]; linarith
  | succ k ih =>
    obtain ⟨v,hv,hl,ε,hε,he⟩ := levels s hr
    obtain ⟨w,hw,hl',hg⟩ := ih hv
    refine ⟨min w ε,lt_min hw hε,(min_le_left _ _).trans_lt (hl'.trans hl),?_⟩
    intro b a n δ f d c hδ i j hi hj h h' hu
    have hw' := hδ.trans (min_le_left _ _)
    have hε' := hδ.trans (min_le_right _ _)
    have huu := hu.trans (min_le_left _ _)
    by_contra! hhigh
    have aux (l : ℕ) (hl : l ≤ n) (h₁ : i ≤ l+k) (h₂ : l ≤ i+k) :
        δ ≤ slack (f j) (f l) :=
      hε'.trans (he _ (c.at' j hj).mem _ (c.at' l hl).mem hhigh (c.at' l hl).core
        (hg c hw' i l hi hl h₁ h₂ huu).le)
    rcases lt_trichotomy j i with hji|rfl|hji
    · have h' := aux (j+1) (by omega) (by omega) (by omega)
      exact (c.link j (by omega)).2.1.not_ge h'
    · exact hhigh.not_gt (huu.trans_lt (hl'.trans hl))
    obtain ⟨j,rfl⟩ := Nat.exists_eq_succ_of_ne_zero (show j ≠ 0 by omega)
    have h' := aux j (by omega) (by omega) (by omega)
    rw [slack_comm] at h'
    exact (c.link j hj).2.1.not_ge h'

lemma Chain.drop (c : Chain X b a δ (n+1) f d) :
    Chain X b a δ n (fun i => f (i+1)) (fun i => d (i+1)) :=
  ⟨fun i hi => c.at' _ (by omega),fun i hi => c.link _ (by omega)⟩

lemma Chain.take (c : Chain X b a δ n f d) {k : ℕ} (hk : k ≤ n) : Chain X b a δ k f d :=
  ⟨fun i hi => c.at' i (hi.trans hk), fun i hi => c.link i (hi.trans_le hk)⟩

def Long (X : Set Pt) (b : Bool) (a : V) (δ ρ : ℝ) : Prop :=
  ∃ n f d, Chain X b a δ n f d ∧ I (f 0) ∧ 4 ≤ n ∧
  (∀ i, i ≤ 4 → (f i).rad < ρ) ∧ (∀ i, i ≤ n → n ≤ i+3 → ρ ≤ (f i).rad)

lemma extend_chain {ρ h u : ℝ} (_s : Split X) (c : Chain X b a δ n f d)
    (lo : (f 0).rad ≤ δ) (hi : h ≤ (f n).rad)
    (hg : Guard X ρ u 5) (hg' : Guard X h ρ 3)
    (hδ : δ ≤ u) (hu : u < ρ) (hr : ρ < h) : Long X b a δ ρ := by
  have hn : 5 < n := by
    by_contra! h'
    exact hi.not_gt ((hg c hδ 0 n (Nat.zero_le _) le_rfl (by omega) (by omega)
      (lo.trans hδ)).trans hr)
  have he (i : ℕ) (hi : i ≤ 5) : (f i).rad < ρ :=
    hg c hδ 0 i (Nat.zero_le _) (by omega) (by omega) (by omega) (lo.trans hδ)
  have hf (i : ℕ) (hil : i ≤ n) (hih : n ≤ i+3) : ρ ≤ (f i).rad := by
    by_contra! h'
    exact hi.not_gt (hg' c (hδ.trans hu.le) i n hil le_rfl (by omega) hih h'.le)
  rcases (c.link 0 (by omega)).1.1 with h|h
  · exact ⟨n,f,d,c,h.1,by omega,fun i h' => he i (by omega),hf⟩
  obtain ⟨n,rfl⟩ := Nat.exists_eq_succ_of_ne_zero (show n ≠ 0 by omega)
  exact ⟨n,_,_,c.drop,h.2,by omega,fun i h' => he (i+1) (by omega),
    fun i hi h' => hf (i+1) (by omega) (by omega)⟩

lemma Long.initial {ρ : ℝ} (h : Long X b a δ ρ) :
    ∃ n f d, Chain X b a δ n f d ∧ I (f 0) ∧ 3 ≤ n ∧
      (∀ i, i < n → (f i).rad < ρ) ∧ ρ ≤ (f n).rad := by
  classical
  obtain ⟨n,f,d,c,hi,_,lo,hu⟩ := h
  have he : ∃ i, ρ ≤ (f i).rad := ⟨n,hu n le_rfl (by omega)⟩
  have hl := Nat.find_min' he (hu n le_rfl (by omega))
  have hs : 3 ≤ Nat.find he := by
    by_contra! hh
    exact (lo (Nat.find he) (by omega)).not_ge (Nat.find_spec he)
  exact ⟨_,f,d,c.take hl,hi,hs,fun _ h' => not_le.mp (Nat.find_min he h'),Nat.find_spec he⟩

theorem no_both {a' : V} (s : Split X) (up : Blocked X true a) (down : Blocked X false a')
    (sep : 1/5 ≤ |a.det a'|) : False := by
  obtain ⟨h,hh,hu⟩ := up
  obtain ⟨h',hh',hd⟩ := down
  obtain ⟨ρ,hρ,hl,hg⟩ := guard s 3 (lt_min hh hh')
  obtain ⟨u,hup,hur,hg'⟩ := guard s 5 hρ
  obtain ⟨_,_,_,c,cl,ch⟩ := hu u hup
  obtain ⟨_,_,_,c',cl',ch'⟩ := hd u hup
  obtain ⟨_,_,_,p,i,n,l,t⟩ :=
    (extend_chain s c cl ((min_le_left h h').trans ch) hg' hg le_rfl hur hl).initial
  obtain ⟨_,_,_,p',j,m,l',t'⟩ :=
    extend_chain s c' cl' ((min_le_right h h').trans ch') hg' hg le_rfl hur hl
  exact conflict p p' s.1 i j sep n m l t l' t'

end Three.Dense
