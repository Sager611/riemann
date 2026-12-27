import Gap

/-! A closed cone of admissible tangents suffices. No realisation by
sequences is required. -/
noncomputable section
namespace Three
open Set

def Thin (X : Set Pt) (f : Pt → ℝ) : Prop :=
  ∃ c : ℝ, 0 < c ∧ c ≤ 1 ∧ ∀ x ∈ X, c*x.rad ≤ f x

def Blind (X : Set Pt) (a : Pt → ℝ) : Prop :=
  ∀ x ∈ X, a x = 0 → x.rad = 0

def polarCone (X : Set Pt) := {u : V | u.sq = 1 ∧
  ∀ x ∈ X, x.i = 0 → 0 ≤ x.b.dot u}

def circle := {u : V | u.sq = 1}

@[fun_prop] lemma V.csq : Continuous V.sq := by unfold V.sq V.dot; fun_prop

lemma compact_circle : IsCompact circle := by
  let f : ℝ × ℝ → V := fun x => ⟨x.1,x.2⟩
  have hf : Continuous f := by unfold f; fun_prop
  refine ((isCompact_Icc.prod isCompact_Icc).image hf).of_isClosed_subset
    (isClosed_eq V.csq continuous_const)
    (s := f '' (Icc (-1) 1 ×ˢ Icc (-1) 1)) ?_
  intro u hu
  change u.x*u.x + u.y*u.y = 1 at hu
  refine ⟨(u.x,u.y),⟨⟨?_,?_⟩,⟨?_,?_⟩⟩,rfl⟩ <;> dsimp <;>
    nlinarith [sq_nonneg u.x,sq_nonneg u.y]

lemma compact_cone (X : Set Pt) : IsCompact (polarCone X) := by
  suffices IsClosed {u : V | ∀ x ∈ X, x.i = 0 → 0 ≤ x.b.dot u} from
    compact_circle.inter_right this
  simp only [ofPred_forall]
  unfold V.dot
  exact isClosed_iInter fun _ => isClosed_iInter fun _ => isClosed_iInter fun _ =>
    isClosed_le (by fun_prop) (by fun_prop)

def dir (x : Pt) : V := ⟨x.b.x / x.rad,x.b.y / x.rad⟩
lemma dir_sq {x : Pt} (h : 0 < x.rad) : (dir x).sq = 1 := by
  have he : (dir x).sq = x.b.sq / x.rad^2 := by unfold dir V.sq V.dot; ring
  rw [he, ← x.rad_sq, div_self (by positivity)]

lemma dir_dot (u : V) (x : Pt) : u.dot (dir x) = u.dot x.b / x.rad := by
  unfold dir V.dot; ring

lemma dir_det (u : V) (x : Pt) : u.det (dir x) = u.det x.b / x.rad := by
  unfold dir V.det; ring

variable {X : Set Pt}

lemma linear_thin (m : Model X) {S : Set V} (hs : IsCompact S)
    (hc : ∀ u ∈ S, u.sq = 1) (hn : ∀ u ∈ S, u ∉ polarCone X) :
    ∃ c : ℝ, 0 < c ∧ c ≤ 1 ∧ ∀ y ∈ X, dir y ∈ S → c*y.rad ≤ y.ti := by
  let I := {c : ℝ // 0 < c ∧ c ≤ 1}
  let _ : Nonempty I := ⟨⟨1,one_pos,le_rfl⟩⟩
  let U (c : I) := {u : V | ∃ x ∈ X, x.i = 0 ∧ 3*c.val + 2*x.b.dot u < 0}
  have ho (c : I) : IsOpen (U c) := by
    let Vx (x : Pt) := {u : V | 3*c.val + 2*x.b.dot u < 0}
    have he : U c = ⋃ x ∈ X, ⋃ (_ : x.i = 0), Vx x := by ext; simp [U,Vx,and_left_comm]
    rw [he]
    apply isOpen_iUnion; intro x
    apply isOpen_iUnion; intro _
    apply isOpen_iUnion; intro _
    unfold Vx V.dot
    exact isOpen_lt (by fun_prop) (by fun_prop)
  have cover : S ⊆ ⋃ c, U c := by
    intro u hu
    have hg : ¬ ∀ x ∈ X, x.i = 0 → 0 ≤ x.b.dot u :=
      fun h => hn _ hu ⟨hc u hu,h⟩
    push Not at hg
    obtain ⟨x,hx,h0,hq⟩ := hg
    let c : I := ⟨min 1 (-(x.b.dot u)/3), lt_min one_pos (by linarith), min_le_left _ _⟩
    refine mem_iUnion.mpr ⟨c,x,hx,h0,?_⟩
    have h' : c.val ≤ -(x.b.dot u)/3 := min_le_right _ _
    linarith
  have anti {a b : I} (h : a.val ≤ b.val) : U b ⊆ U a := by
    rintro u ⟨x,hx,h0,he⟩
    exact ⟨x,hx,h0,by linarith⟩
  have hd : Directed (· ⊆ ·) U := by
    intro a b
    rcases le_total a.val b.val with h|h
    · exact ⟨a,Subset.rfl,anti h⟩
    exact ⟨b,anti h,Subset.rfl⟩
  obtain ⟨c,hh⟩ := hs.elim_directed_cover U ho cover hd
  refine ⟨c.val,c.property.1,c.property.2,?_⟩
  intro y hy hu
  obtain ⟨x,hx,h0,he⟩ := hh hu
  have gy := m.good _ hy
  have gx := m.good _ hx
  rcases y.rad0.eq_or_lt with hz|hz
  · rw [← hz,mul_zero]
    exact add_nonneg gy.2.1 gy.2.2.1
  rw [dir_dot] at he
  have h := mul_neg_of_neg_of_pos he hz
  rw [add_mul,mul_assoc (2:ℝ), div_mul_cancel₀ _ hz.ne'] at h
  have hs' := m.compat _ hx _ hy
  unfold slack at hs'
  rw [h0] at hs'
  unfold Pt.ti
  linarith only [h, hs', mul_nonneg gx.2.2.2.1 gy.2.2.2.1,
    mul_le_of_le_one_left gy.2.1 (Pt.bounds gx).2.1,
    mul_le_of_le_one_left gy.2.2.1 (Pt.bounds gx).2.2.1]

end Three

noncomputable section
namespace Three
open Set

variable {X : Set Pt} {t u v : V}

lemma cone_empty (m : Model X) (h : ¬ Thin X Pt.ti) : (polarCone X).Nonempty := by
  by_contra he
  obtain ⟨c,hc,hc',hx⟩ := linear_thin m compact_circle (fun _ hu => hu)
    (fun _ _ h' => he ⟨_,h'⟩)
  apply h
  refine ⟨c,hc,hc',?_⟩
  intro x h'
  rcases x.rad0.eq_or_lt with hg|hg
  · rw [← hg,mul_zero]
    have g := m.good x h'
    exact add_nonneg g.2.1 g.2.2.1
  exact hx _ h' (dir_sq hg)

lemma semicircle (ht : 0 < t.sq) (hu : u.sq = 1) (hv : v.sq = 1)
    (ha : 0 ≤ t.dot u) (hb : 0 ≤ t.dot v) (hd : t.det u ≤ t.det v) : 0 ≤ u.det v := by
  rcases (add_nonneg ha hb).eq_or_lt with hz|hz
  · have h₁ : t.dot u = 0 := by linarith
    have h₂ : t.dot v = 0 := by linarith
    have he : t.sq * u.det v = t.dot u * t.det v - t.det u * t.dot v := by
      unfold V.sq V.dot V.det; ring
    apply nonneg_of_mul_nonneg_right _ ht
    rw [he,h₁,h₂]; simp
  have he : (t.dot u + t.dot v) * u.det v =
      (u.sq+u.dot v)*t.det v - (v.sq+u.dot v)*t.det u := by
    unfold V.sq V.dot V.det; ring
  have hpos : 0 ≤ 1 + u.dot v := by
    unfold V.sq V.dot at *
    linarith only [hu,hv,sq_nonneg (u.x+v.x),sq_nonneg (u.y+v.y)]
  apply nonneg_of_mul_nonneg_right _ hz
  rw [he,hu,hv,← mul_sub]
  exact mul_nonneg hpos (sub_nonneg.mpr hd)

def start (u : V) : V :=
  ⟨(-u.x-u.y)/Real.sqrt 2, (u.x-u.y)/Real.sqrt 2⟩

lemma start_sq (hu : u.sq = 1) : (start u).sq = 1 := by
  have he : (start u).sq = 2*u.sq/(Real.sqrt 2)^2 := by unfold start V.sq V.dot; ring
  rw [he,hu,Real.sq_sqrt (by norm_num)]; norm_num

lemma start_proj (u v : V) :
    (start u).dot v = (-u.dot v+u.det v)/Real.sqrt 2 ∧
    (start u).det v = (-u.dot v-u.det v)/Real.sqrt 2 := by
  unfold start V.dot V.det
  constructor <;> ring

lemma nosim (hu : u.sq = 1) (h₁ : u.dot v = 0) (h₂ : u.det v = 0) : v.sq = 0 := by
  have he : u.sq * v.sq = (u.dot v)^2 + (u.det v)^2 := by unfold V.sq V.dot V.det; ring
  rw [hu,h₁,h₂] at he; linarith

lemma start_gap (m : Model X) (hu : u ∈ polarCone X)
    (hmin : ∀ v ∈ polarCone X, 0 ≤ u.det v) : Gap X := by
  let S := {v : V | v ∈ circle ∧ (start u).dot v ≤ 0 ∧ 0 ≤ (start u).det v}
  have hs : IsCompact S := by
    suffices IsClosed {v : V | (start u).dot v ≤ 0 ∧ 0 ≤ (start u).det v} from
      compact_circle.inter_right this
    simp only [ofPred_and]
    unfold V.dot V.det
    exact (isClosed_le (by fun_prop) (by fun_prop)).inter (isClosed_le (by fun_prop) (by fun_prop))
  have hp : 0 < Real.sqrt 2 := by positivity
  have ha : ∀ v ∈ S, v ∉ polarCone X := by
    rintro v ⟨_,a,b⟩ hv
    rw [(start_proj u v).1,div_le_iff₀ hp] at a
    rw [(start_proj u v).2,le_div_iff₀ hp] at b
    have h := hmin v hv
    have he := nosim hu.1 (v := v) (by linarith) (by linarith)
    linarith [hv.1]
  obtain ⟨c,hc,hc',he⟩ := linear_thin m hs (fun _ hv => hv.1) ha
  refine ⟨start u,c,start_sq hu.1,hc,hc',?_,?_⟩
  · rintro y hy ⟨a,b⟩
    rcases y.rad0.eq_or_lt with hg|hg
    · rw [← hg,mul_zero]
      have g := m.good _ hy
      exact add_nonneg g.2.1 g.2.2.1
    apply he y hy
    refine ⟨dir_sq hg,?_,?_⟩
    · rw [dir_dot]
      exact div_nonpos_of_nonpos_of_nonneg a hg.le
    rw [dir_det]
    exact div_nonneg b hg.le
  rintro x hx h0 ⟨a,b⟩
  have h := hu.2 x hx h0
  rw [V.comm] at h
  rw [(start_proj u x.b).1,le_div_iff₀ hp] at a
  rw [(start_proj u x.b).2,le_div_iff₀ hp] at b
  have h' := nosim hu.1 (v := x.b) (by linarith) (by linarith)
  simp [Pt.rad,h']

theorem classify (m : Model X) (h : ¬ Paint X) : Blind X Pt.i ∨ Thin X Pt.ti := by
  by_contra! h'
  obtain ⟨hb,ht⟩ := h'
  unfold Blind at hb
  push Not at hb
  obtain ⟨x,hx,h0,hb⟩ := hb
  have hp : 0 < x.b.sq := by rw [← x.rad_sq]; exact sq_pos_of_ne_zero hb
  obtain ⟨u,hu,hmin⟩ := (compact_cone X).exists_isMinOn (f := x.b.det)
    (cone_empty m ht) (by unfold V.det; fun_prop)
  exact h ((start_gap m hu (fun v hv => semicircle hp hu.1 hv.1 (hu.2 x hx h0)
    (hv.2 x hx h0) (hmin hv))).paint m)

end Three
