import Local

/-! Case 2. Failure of a step produces low chains spanning arbitrarily many
scales; these cannot coexist for separated directions and opposite turns. -/
namespace Three.Dense

def I (x : Pt) := 9/10 ≤ x.i
def J (x : Pt) := 9/10 ≤ x.j

def StepVec (up : Bool) (a : V) : V :=
  if up then ⟨a.y,-a.x⟩ else a.left
def neg (a : V) : V := ⟨-a.x,-a.y⟩
def signed (a u : V) := u = a ∨ u = neg a
def follows (x : Pt) (v : V) : Prop :=
  v.sq = 1 ∧ |x.b.x - v.x*x.rad| ≤ x.rad/10000 ∧ |x.b.y - v.y*x.rad| ≤ x.rad/10000

structure Mark (X : Set Pt) (a : V) (x : Pt) (v : V) : Prop where
  mem : x ∈ X
  core : Core x
  low : Low x
  pos : 0 < x.rad
  near : follows x v
  ref : I x → signed a v

structure Chain (X : Set Pt) (b : Bool) (a : V) (δ : ℝ)
    (n : ℕ) (x : ℕ → Pt) (v : ℕ → V) : Prop where
  at' : ∀ i, i ≤ n → Mark X a (x i) (v i)
  link : ∀ i, i < n → Close (x i) (x (i+1)) ∧ slack (x i) (x (i+1)) < δ ∧
    v (i+1) = StepVec b (v i)

def Blocked (X : Set Pt) (b : Bool) (a : V) : Prop :=
  ∃ h : ℝ, 0 < h ∧ ∀ δ : ℝ, 0 < δ → ∃ n x v, Chain X b a δ n x v ∧
    (x 0).rad ≤ δ ∧ h ≤ (x n).rad

variable {x y : Pt} {X : Set Pt} {a u v : V} {n i j : ℕ} {b : Bool}
    {f : ℕ → Pt} {d : ℕ → V} {δ : ℝ}

lemma disjoint (h : x.good) (hi : I x) (hj : J x) : False := by
  unfold I at hi; unfold J at hj
  have he := Pt.sq_bound h
  nlinarith only [sq_nonneg x.k, he, mul_le_mul hi hi (by norm_num) (by linarith),
    mul_le_mul hj hj (by norm_num) (by linarith),
    (sq_le_sq₀ h.2.2.2.1 zero_le_one).2 h.2.2.2.2.1]

lemma Chain.alt (c : Chain X b a δ n f d) (m : Model X) (h0 : I (f 0)) (hi : i ≤ n) :
    (i%2 = 0 ∧ I (f i)) ∨ (i%2 = 1 ∧ J (f i)) := by
  induction i with
  | zero => exact .inl ⟨rfl,h0⟩
  | succ i ih =>
    have g := m.good _ (c.at' i (by omega)).mem
    rcases ih (by omega) with ⟨h,h'⟩|⟨h,h'⟩ <;>
      rcases (c.link i hi).1.1 with ⟨l,r⟩|⟨l,r⟩
    · exact .inr ⟨by omega,r⟩
    · exact (disjoint g h' l).elim
    · exact (disjoint g l h').elim
    exact .inl ⟨by omega,r⟩

lemma Side (c : Chain X b a δ n f d) (hi : i ≤ n) (hj : j ≤ n)
    (h : i+1 = j ∨ j+1 = i) : Close (f i) (f j) := by
  rcases h with rfl|rfl
  · exact (c.link _ hj).1
  exact (c.link _ hi).1.symm

lemma comp (g : x.good) (h : y.good) (hx : I x) (hy : J y) (l : Close x y) :
    x.j ≤ x.rad*y.rad/900 ∧ y.i ≤ y.rad*x.rad/900 := by
  have hi := (Pt.prod_ge g h).1.trans l.2.2
  have hj := (Pt.prod_ge g h).2.1.trans l.2.2
  unfold I at hx; unfold J at hy
  constructor
  · linarith only [hj,mul_le_mul_of_nonneg_left hy g.2.1]
  linarith only [hi,mul_le_mul_of_nonneg_right hx h.1]

noncomputable def Other (x : Pt) := if 9/10 ≤ x.i then x.j else x.i

lemma other (g : x.good) (h : y.good) (l : Close x y) :
    Other x ≤ x.rad*y.rad/900 := by
  unfold Other
  rcases l.1 with ⟨hi,hj⟩|⟨hj,hi⟩
  · rw [ite_eq_left hi]
    exact (comp g h hi hj l).1
  rw [ite_eq_right (show ¬ 9/10 ≤ x.i from (disjoint g · hj))]
  exact (comp h g hi hj l.symm).2

lemma relation (m : Model X) (mx : x ∈ X) (my : y ∈ X)
    (hi : I x) (hj : J y) (lx : Low x) (ly : Low y)
    (h : x.rad*y.rad/10 ≤ -x.b.dot y.b) :
    x.rad*y.rad ≤ 20 * (Other x + Other y) := by
  have g := m.good _ mx
  have k := m.good _ my
  have h0 := m.compat _ mx _ my
  unfold slack at h0
  unfold Other
  rw [ite_eq_left (show 9/10 ≤ x.i from hi),ite_eq_right (show ¬ 9/10 ≤ y.i from (disjoint k · hj))]
  unfold Low at lx ly
  linarith only [h,h0,mul_nonneg g.2.2.2.1 k.2.2.2.1,
    mul_le_of_le_one_left k.1 (Pt.bounds g).1,mul_le_of_le_one_right g.2.1 (Pt.bounds k).2.1,
    mul_le_mul lx ly k.2.2.1 (by linarith [x.rad0]),mul_nonneg x.rad0 y.rad0]

lemma vlim (h : u.sq = 1) : |u.x| ≤ 1 ∧ |u.y| ≤ 1 := by
  unfold V.sq V.dot at h
  constructor <;> rw [abs_le] <;> constructor <;> nlinarith [sq_nonneg u.x,sq_nonneg u.y]

lemma blim (x : Pt) : |x.b.x| ≤ x.rad ∧ |x.b.y| ≤ x.rad := by
  have he := x.rad_sq
  unfold V.sq V.dot at he
  constructor <;> rw [abs_le] <;> constructor <;>
    nlinarith [sq_nonneg x.b.x,sq_nonneg x.b.y,x.rad0]

lemma dot_err (hx : follows x u) (hy : follows y v) :
    |x.b.dot y.b - u.dot v*x.rad*y.rad| ≤ x.rad*y.rad/2000 := by
  have aux {a b s t : ℝ} (ha : |a-s*x.rad| ≤ x.rad/10000)
      (hb : |b-t*y.rad| ≤ y.rad/10000) (hs : |s| ≤ 1) (hb' : |b| ≤ y.rad) :
      |a*b-s*t*x.rad*y.rad| ≤ x.rad*y.rad/5000 := by
    have h₁ := mul_le_mul ha hb' (abs_nonneg _) (by linarith [x.rad0])
    have h₂ := mul_le_mul (mul_le_of_le_one_left x.rad0 hs) hb
      (abs_nonneg _) x.rad0
    rw [← abs_mul,abs_le] at h₁
    rw [← abs_of_nonneg x.rad0] at h₂
    rw [← abs_mul,← abs_mul,abs_of_nonneg x.rad0,abs_le] at h₂
    rw [abs_le];constructor <;> linarith
  have h₁ := aux hx.2.1 hy.2.1 (vlim hx.1).1 (blim y).1
  have h₂ := aux hx.2.2 hy.2.2 (vlim hx.1).2 (blim y).2
  unfold V.dot
  rw [abs_le] at h₁ h₂ ⊢
  constructor <;> linarith [mul_nonneg x.rad0 y.rad0]

end Three.Dense
