import Slide

noncomputable section
namespace Three.Dense

def offset (a : V) : V := ⟨(a.x-a.y)/Real.sqrt 2,(a.x+a.y)/Real.sqrt 2⟩

lemma offset_sq {a : V} (ha : a.sq = 1) : (offset a).sq = 1 := by
  have he : (offset a).sq = 2*a.sq/(Real.sqrt 2)^2 := by
    unfold offset V.sq V.dot;ring
  rw [he,ha,Real.sq_sqrt (by norm_num)];norm_num

lemma separated {a : V} (ha : a.sq = 1) (z : Slide)
    (hu : z.B = ⟨true,offset a,offset_sq ha⟩) : 1/5 ≤ |z.base.det a| := by
  have eq : z.base.det a = -a.sq / (Real.sqrt 2 * len z.t) := by
    unfold Slide.base; rw [hu]
    simp only [Basis.glob, Basis.v, ↓reduceIte,V.det,V.sq,V.dot, V.left, offset, axis]
    ring
  have hl : len z.t ≤ 1 := by
    have hh := Real.sq_sqrt (vec z.t).sq_nonneg
    unfold len
    unfold V.sq V.dot vec at *
    nlinarith only [hh,mul_nonneg z.lo (sub_nonneg.mpr (z.lt.trans_le z.hi).le)]
  have hp := length_pos z.t
  have hs : 0 < Real.sqrt 2 := by positivity
  have hs' : Real.sqrt 2 ≤ 2 := by norm_num [Real.sqrt_le_iff]
  rw [eq,ha,neg_div,abs_neg,abs_of_pos (by positivity),le_div_iff₀ (by positivity)]
  linarith only [mul_le_mul hs' hl hp.le (by norm_num)]

theorem route {X : Set Pt} (s : Split X) :
    ∃ B : Basis, ∀ z : Slide, z.B = B → ¬ Blocked X z.B.up z.base := by
  by_cases h : ∃ a : V, a.sq = 1 ∧ Blocked X false a
  · obtain ⟨a,ha,hb⟩ := h
    refine ⟨⟨true,offset a,offset_sq ha⟩,?_⟩
    intro z he hu
    rw [he] at hu
    exact no_both s hu hb (separated ha z he)
  refine ⟨⟨false,east,sq_east⟩,?_⟩
  intro z he hd
  rw [he] at hd
  exact h ⟨_,z.base_sq,hd⟩

lemma Chain.append {X : Set Pt} {b : Bool} {a v : V} {δ : ℝ} {n : ℕ}
    {f : ℕ → Pt} {d : ℕ → V} {y : Pt}
    (c : Chain X b a δ n f d) (hy : Mark X a y v) (h : Close (f n) y)
    (e : slack (f n) y < δ) (hw : v = StepVec b (d n)) :
    ∃ g u, Chain X b a δ (n+1) g u ∧ g 0 = f 0 ∧ g (n+1) = y ∧ u (n+1) = v := by
  let g (i : ℕ) := if i ≤ n then f i else y
  let u (i : ℕ) := if i ≤ n then d i else v
  refine ⟨g,u,⟨?_,?_⟩,by simp [g],by simp [g],by simp [u]⟩
  · intro i hi
    by_cases h' : i ≤ n
    · simpa only [g,u,h',↓reduceIte] using c.at' i h'
    simpa only [g,u,h',↓reduceIte] using hy
  intro i hi
  rcases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ hi) with rfl|hil
  · simpa [g,u] using And.intro h (And.intro e hw)
  simpa only [g,u,ite_eq_left hil.le,ite_eq_left (show i+1 ≤ n from hil)] using c.link i hil

def Reach (X : Set Pt) (z : Slide) (δ : ℝ) (x : Pt) :=
  ∃ n f d, Chain X z.B.up z.base δ n f d ∧ (f 0).rad ≤ δ ∧ f n = x ∧ d n = z.ref x

variable {X : Set Pt} {z : Slide} {δ : ℝ} {x y : Pt}

lemma mark (hx : x ∈ X) (h : Core x) (l : Low x) (p : 0 < x.rad) (g : Flip z x) :
    Mark X z.base x (z.ref x) :=
  ⟨hx,h,l,p,g.close,fun he => z.ref_I he⟩

lemma seed (h : Mark X z.base x (z.ref x)) (e : x.rad ≤ δ) : Reach X z δ x :=
  ⟨0,fun _ => x,fun _ => z.ref x,⟨fun _ _ => h,fun _ hh => (Nat.not_lt_zero _ hh).elim⟩,
    e,rfl,rfl⟩

lemma Reach.more (h : Reach X z δ x) (hy : Mark X z.base y (z.ref y))
    (l : Close x y) (e : slack x y < δ) (hw : z.ref y = StepVec z.B.up (z.ref x)) :
    Reach X z δ y := by
  obtain ⟨n,f,d,c,lo,rfl,hd⟩ := h
  obtain ⟨g,u,c',he,hg,hu⟩ := c.append hy l e (hd.symm ▸ hw)
  exact ⟨_,_,_,c',(congrArg Pt.rad he).le.trans lo,hg,hu⟩

lemma unblocked (h : ¬ Blocked X z.B.up z.base) {u : ℝ} (hu : 0 < u) :
    ∃ δ, 0 < δ ∧ ∀ x, Reach X z δ x → x.rad < u := by
  by_contra! hh
  apply h
  refine ⟨u,hu,?_⟩
  intro δ hδ
  obtain ⟨x,⟨n,f,d,c,lo,rfl,_⟩,hi⟩ := hh δ hδ
  exact ⟨_,_,_,c,lo,hi⟩

end Three.Dense
