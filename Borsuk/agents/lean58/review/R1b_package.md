# Review package R1b (lean58 frame, after fixing R1's gaps), 2026-12-04T13:53:41.647Z
Changes since R1: ContactCellN and CapCylN now require AffineIndependent ℝ p (R1 gap 1: repeated contacts refuted them);
splits_finset_iff docstring now says "graph of pairs at distance ≥ 1 (= diameter graph when diam F = 1)" (R1 gap 2);
low-regime remark: only sufficiency is formalised; even-n sharpness is a remark (R1 gap 4).
## Lean statements (proofs omitted; all compile with Lean v4.35.0-rc2 + Mathlib, namespace Borsuk58, variable {n : ℕ})
### LNBasic.lean
/-- The ambient space ℝⁿ. -/
abbrev E (n : ℕ) := EuclideanSpace ℝ (Fin n)

/-- **Borsuk's conjecture in ℝⁿ**: every bounded K ⊂ ℝⁿ with diam K > 0 is covered by n + 1 sets whose traces on K
have diameter < diam K. -/
def BorsukN (n : ℕ) : Prop := ∀ K : Set (E n), Bornology.IsBounded K → 0 < Metric.diam K →
  ∃ A : Fin (n + 1) → Set (E n), K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < Metric.diam K

/-- K splits into n + 1 parts of diameter < 1. -/
def Splits (n : ℕ) (K : Set (E n)) : Prop :=
  ∃ A : Fin (n + 1) → Set (E n), K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1

/-- Normalised form: compact sets of diameter ≤ 1 split. -/
def NormN (n : ℕ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K ≤ 1 → Splits n K

/-- (c, R) is a smallest enclosing ball of K. -/
def IsMinBall {n : ℕ} (K : Set (E n)) (c : E n) (R : ℝ) : Prop :=
  K ⊆ Metric.closedBall c R ∧ ∀ c' R', K ⊆ Metric.closedBall c' R' → R ≤ R'

/-- **Reduction to compact sets of diameter 1.** -/
theorem borsukN_iff_unit : BorsukN n ↔ ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → Splits n K := ...

/-- **Centre in hull.** The centre of a smallest enclosing ball of a nonempty compact K lies in the convex hull of
the contacts K ∩ S(c, R). -/
theorem centerInHull (K : Set (E n)) (hK : IsCompact K) (hne : K.Nonempty) (c : E n) (R : ℝ)
    (hmin : IsMinBall K c R) : c ∈ convexHull ℝ (K ∩ Metric.sphere c R) := by ...

/-- **Contact normal form.** For a nonempty compact K with diam K ≤ 1 and smallest enclosing ball (c, R), c is a
positive combination of m ≤ n + 1 affinely independent contacts and 2R² ≤ 1 - 1/m. -/
theorem contact_normal_form (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (hne : K.Nonempty)
    (c : E n) (R : ℝ) (hmin : IsMinBall K c R) :
    ∃ m : ℕ, 0 < m ∧ m ≤ n + 1 ∧ 2 * R ^ 2 ≤ 1 - 1 / (m : ℝ) ∧ ∃ (p : Fin m → E n) (w : Fin m → ℝ),
      AffineIndependent ℝ p ∧ (∀ a, p a ∈ K) ∧ (∀ a, dist (p a) c = R) ∧ (∀ a, 0 < w a) ∧
      ∑ a, w a = 1 ∧ ∑ a, w a • p a = c := by ...

/-- **Jung's theorem in ℝⁿ.** A compact set of diameter ≤ 1 has smallest-enclosing-ball radius² ≤ n/(2(n+1)). -/
theorem jung (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (hne : K.Nonempty) (c : E n) (R : ℝ)
    (hmin : IsMinBall K c R) : R ^ 2 ≤ n / (2 * (n + 1)) := by ...

/-- **Jung's equality case.** If R² ≥ n/(2(n+1)), then K contains n + 1 contacts pairwise at distance 1 (a unit
regular simplex inscribed in the sphere S(c, R)). -/
theorem jung_eq (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (hne : K.Nonempty)
    (c : E n) (R : ℝ) (hmin : IsMinBall K c R) (hR : (n : ℝ) / (2 * (n + 1)) ≤ R ^ 2) :
    ∃ v : Fin (n + 1) → E n, (∀ i, v i ∈ K) ∧ (∀ i, dist (v i) c = R) ∧
      ∀ i j, i ≠ j → dist (v i) (v j) = 1 := by ...

### LNRows.lean
/-- K admits an m-contact representation of the centre c of the ball B(c, R): m affinely independent points of K
on the sphere S(c, R) with positive barycentric weights for c. -/
def ContactRep (K : Set (E n)) (c : E n) (R : ℝ) (m : ℕ) : Prop :=
  ∃ (p : Fin m → E n) (w : Fin m → ℝ), AffineIndependent ℝ p ∧ (∀ a, p a ∈ K) ∧ (∀ a, dist (p a) c = R) ∧
    (∀ a, 0 < w a) ∧ ∑ a, w a = 1 ∧ ∑ a, w a • p a = c

/-- Top of row m: (m - 1)/(2m), the largest R² with an m-contact representation (Jung bound). -/
noncomputable def rowTop (m : ℕ) : ℝ := ((m : ℝ) - 1) / (2 * m)

/-- **Rule** (what a certified partition rule proves): every compact K of diameter 1 whose smallest enclosing ball
B(c, R) has R² ∈ S and an m-contact representation splits. -/
def RuleOn (n m : ℕ) (S : Set ℝ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → ∀ c R,
  IsMinBall K c R → R ^ 2 ∈ S → ContactRep K c R m → Splits n K

/-- **Row m on the band S** (an open obligation): as RuleOn, for K whose minimal contact number is m. -/
def RowOn (n m : ℕ) (S : Set ℝ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → ∀ c R,
  IsMinBall K c R → R ^ 2 ∈ S → ContactRep K c R m → (∀ m', m' < m → ¬ ContactRep K c R m') → Splits n K

/-- **Low regime**: every set in a ball of radius² < r₀ splits. -/
def LowRegime (n : ℕ) (r₀ : ℝ) : Prop :=
  ∀ (K : Set (E n)) (c : E n) (ρ : ℝ), K ⊆ Metric.closedBall c ρ → ρ ^ 2 < r₀ → Splits n K

/-- **Theorem B** (as a statement): compact sets of diameter 1 containing a unit regular simplex split. -/
def RegSplit (n : ℕ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 →
  (∃ v : Fin (n + 1) → E n, (∀ i, v i ∈ K) ∧ ∀ i j, i ≠ j → dist (v i) (v j) = 1) → Splits n K

/-- **The rows of dimension n above r₀**: m = 3..n+1, each on [r₀, (m-1)/(2m)]. -/
def Rows (n : ℕ) (r₀ : ℝ) : Prop := ∀ m, 3 ≤ m → m ≤ n + 1 → RowOn n m (Set.Icc r₀ (rowTop m))

/-- **The rows with Theorem B**: the top row m = n + 1 on [r₀, n/(2(n+1))) (Jung point removed). -/
def RowsB (n : ℕ) (r₀ : ℝ) : Prop :=
  (∀ m, 3 ≤ m → m ≤ n → RowOn n m (Set.Icc r₀ (rowTop m))) ∧ RowOn n (n + 1) (Set.Ico r₀ (rowTop (n + 1)))

/-- **Borsuk(n) ⟺ rows**, given a low regime below r₀ > 1/4. -/
theorem borsukN_iff_rows_of_low (r₀ : ℝ) (h14 : 1/4 < r₀) (hlow : LowRegime n r₀) :
    BorsukN n ↔ Rows n r₀ := by ...

/-- **Borsuk(n) ⟺ rows, top row without the Jung point**, given a low regime and Theorem B. -/
theorem borsukN_iff_rowsB_of_low (r₀ : ℝ) (h14 : 1/4 < r₀) (hlow : LowRegime n r₀) (hB : RegSplit n) :
    BorsukN n ↔ RowsB n r₀ := by ...

/-- An (n+1)-colouring of the finite set F with margin η. -/
def MarginCol (n : ℕ) (F : Finset (E n)) (η : ℝ) : Prop :=
  ∃ col : E n → Fin (n + 1), ∀ x ∈ F, ∀ y ∈ F, col x = col y → dist x y ≤ 1 - η

/-- **Finite row with uniform margin η.** -/
def RowFinOn (n m : ℕ) (S : Set ℝ) (η : ℝ) : Prop := ∀ (F : Finset (E n)) (c : E n) (R : ℝ),
  Metric.diam (↑F : Set (E n)) ≤ 1 → IsMinBall (↑F : Set (E n)) c R → R ^ 2 ∈ S →
  ContactRep (↑F : Set (E n)) c R m → (∀ m', m' < m → ¬ ContactRep (↑F : Set (E n)) c R m') → MarginCol n F η

/-- **Each row follows from its finite statement with a uniform margin** (compactness principle, sufficient
direction). -/
theorem rowOn_of_fin (m : ℕ) (S : Set ℝ) (η : ℝ) (hη : 0 < η) (h : RowFinOn n m S η) : RowOn n m S := by ...

/-- The same for rules. -/
def RuleFinOn (n m : ℕ) (S : Set ℝ) (η : ℝ) : Prop := ∀ (F : Finset (E n)) (c : E n) (R : ℝ),
  Metric.diam (↑F : Set (E n)) ≤ 1 → IsMinBall (↑F : Set (E n)) c R → R ^ 2 ∈ S →
  ContactRep (↑F : Set (E n)) c R m → MarginCol n F η

theorem ruleOn_of_fin (m : ℕ) (S : Set ℝ) (η : ℝ) (hη : 0 < η) (h : RuleFinOn n m S η) : RuleOn n m S := by ...

/-- **A finite set splits iff it has an (n+1)-colouring whose monochromatic pairs are at distance < 1**, i.e. iff the
graph of pairs at distance ≥ 1 is (n+1)-colourable (for diam F = 1 this is the diameter graph). -/
theorem splits_finset_iff (F : Finset (E n)) :
    Splits n ↑F ↔ ∃ col : E n → Fin (n + 1), ∀ x ∈ F, ∀ y ∈ F, col x = col y → dist x y < 1 := by ...

/-- **Disproof form.** A finite set of diameter 1 all of whose (n+1)-colourings have a monochromatic pair at distance
≥ 1 refutes Borsuk(n). -/
theorem not_borsukN_of_finset (F : Finset (E n)) (hd : Metric.diam (↑F : Set (E n)) = 1)
    (h : ∀ col : E n → Fin (n + 1), ∃ x ∈ F, ∃ y ∈ F, col x = col y ∧ 1 ≤ dist x y) : ¬ BorsukN n := by ...

/-- **Disproof form for the generated certificates** (Borsuk/code/lean_cert.py --mathlib, K = n + 1 parts). -/
theorem not_borsukN_of_no_partition (S : Set (E n)) (hb : Bornology.IsBounded S) (hpos : 0 < Metric.diam S)
    (h : ¬ ∃ A : Fin (n + 1) → Set (E n), (S ⊆ ⋃ k, A k) ∧ ∀ k, Metric.diam (A k ∩ S) < Metric.diam S) :
    ¬ BorsukN n := ...

/-- Nearest-contact cell of p i inside the ball B(o, √r) and the unit balls around all contacts. -/
def contactCell (p : Fin (n + 1) → E n) (o : E n) (r : ℝ) (i : Fin (n + 1)) : Set (E n) :=
  {x | dist x o ^ 2 ≤ r ∧ ∀ j, dist x (p i) ≤ dist x (p j) ∧ dist x (p j) ≤ 1}

/-- **Contact cells of dimension n at threshold r₀** (the n-dimensional P7Cell): for n + 1 affinely independent
points at pairwise distance ≤ 1 on a sphere S(o, √r), r ≥ r₀, whose centre o has positive barycentric weights, every
contact cell has diameter < 1. (Affine independence excludes degenerate repeated-contact configurations, which refute
the statement without it for r₀ ≤ (n-1)/(2n): reviewer R1, 2026-12-04.) -/
def ContactCellN (n : ℕ) (r₀ : ℝ) : Prop := ∀ (p : Fin (n + 1) → E n) (w : Fin (n + 1) → ℝ) (o : E n) (r : ℝ),
  AffineIndependent ℝ p → (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ∀ i, Metric.diam (contactCell p o r i) < 1

/-- **Rule from contact cells**: the top row m = n + 1 on r ≥ r₀. -/
theorem rule_of_contactCell (r₀ : ℝ) (hP : ContactCellN n r₀) : RuleOn n (n + 1) (Set.Ici r₀) := by ...

/-- Deep cap of an n-contact configuration (centre o, squared radius r, unit normal ν, depth C). -/
def capBody (p : Fin n → E n) (o ν : E n) (r C : ℝ) : Set (E n) :=
  {x | dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧ ⟪x - o, ν⟫_ℝ ≤ C}

/-- Contact cylinder of p i: the Voronoi cell of p i among the contacts, between the heights C and 1/2. -/
def cylBody (p : Fin n → E n) (o ν : E n) (r C : ℝ) (i : Fin n) : Set (E n) :=
  {x | dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧ C ≤ ⟪x - o, ν⟫_ℝ ∧ ⟪x - o, ν⟫_ℝ ≤ 1/2 ∧
    ∀ j, 0 ≤ ⟪x - o, p i - p j⟫_ℝ}

/-- **Deep cap + n contact cylinders at threshold r₀, depth C** (the n-dimensional T4Cell; n affinely independent
contacts, see ContactCellN for why affine independence is required). -/
def CapCylN (n : ℕ) (r₀ C : ℝ) : Prop := ∀ (p : Fin n → E n) (w : Fin n → ℝ) (o ν : E n) (r : ℝ),
  AffineIndependent ℝ p → (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ‖ν‖ = 1 → (∀ a, ⟪p a - o, ν⟫_ℝ = 0) →
  Metric.diam (capBody p o ν r C) < 1 ∧ ∀ i, Metric.diam (cylBody p o ν r C i) < 1

/-- **Rule from the deep cap + n contact cylinders**: the row m = n on r ≥ r₀. -/
theorem rule_of_capCyl (r₀ C : ℝ) (hT : CapCylN n r₀ C) : RuleOn n n (Set.Ici r₀) := by ...

### LNCone.lean (namespace Borsuk58.Cone)
/-- A regular-simplex frame: n + 1 unit vectors with pairwise inner product -1/n. -/
def IsFrame (u : Fin (n + 1) → E n) : Prop := ∀ i j, ⟪u i, u j⟫_ℝ = if i = j then 1 else -1 / (n : ℝ)

/-- Cone with apex c around u_i. -/
def cone (u : Fin (n + 1) → E n) (c : E n) (i : Fin (n + 1)) : Set (E n) :=
  {x | ∀ j, ⟪x - c, u j⟫_ℝ ≤ ⟪x - c, u i⟫_ℝ}

/-- **Low regime in ℝⁿ.** Every K in a ball of radius² < (n+2)/(4(n+1)) splits into the n + 1 central simplex
cones; each part has squared diameter ≤ 4(n+1)/(n+2) · ρ² < 1. -/
theorem low_regime (hn : 0 < n) : LowRegime n ((n + 2) / (4 * (n + 1))) := by ...

### LNMain.lean
/-- **Borsuk(n) ⟺ rows** (n ≥ 1), low regime discharged. -/
theorem borsukN_iff_rows {n : ℕ} (hn : 0 < n) : BorsukN n ↔ Rows n (((n : ℝ) + 2) / (4 * ((n : ℝ) + 1))) := ...

/-- **Borsuk(n) ⟺ rows with the Jung point removed**, given Theorem B in dimension n. -/
theorem borsukN_iff_rowsB {n : ℕ} (hn : 0 < n) (hB : RegSplit n) :
    BorsukN n ↔ RowsB n (((n : ℝ) + 2) / (4 * ((n : ℝ) + 1))) := ...

/-- **n = 5.** Borsuk(5) ⟺ rows m = 3, 4, 5, 6 on [7/24, 1/3], [7/24, 3/8], [7/24, 2/5], [7/24, 5/12]. -/
theorem borsuk5_iff_rows : BorsukN 5 ↔
    RowOn 5 3 (Set.Icc (7/24) (1/3)) ∧ RowOn 5 4 (Set.Icc (7/24) (3/8)) ∧ RowOn 5 5 (Set.Icc (7/24) (2/5)) ∧
    RowOn 5 6 (Set.Icc (7/24) (5/12)) := by ...

/-- **n = 6.** Borsuk(6) ⟺ rows m = 3..7 on [2/7, (m-1)/(2m)]. -/
theorem borsuk6_iff_rows : BorsukN 6 ↔
    RowOn 6 3 (Set.Icc (2/7) (1/3)) ∧ RowOn 6 4 (Set.Icc (2/7) (3/8)) ∧ RowOn 6 5 (Set.Icc (2/7) (2/5)) ∧
    RowOn 6 6 (Set.Icc (2/7) (5/12)) ∧ RowOn 6 7 (Set.Icc (2/7) (3/7)) := by ...

/-- **n = 7.** Borsuk(7) ⟺ rows m = 3..8 on [9/32, (m-1)/(2m)]. -/
theorem borsuk7_iff_rows : BorsukN 7 ↔
    RowOn 7 3 (Set.Icc (9/32) (1/3)) ∧ RowOn 7 4 (Set.Icc (9/32) (3/8)) ∧ RowOn 7 5 (Set.Icc (9/32) (2/5)) ∧
    RowOn 7 6 (Set.Icc (9/32) (5/12)) ∧ RowOn 7 7 (Set.Icc (9/32) (3/7)) ∧ RowOn 7 8 (Set.Icc (9/32) (7/16)) := by ...

/-- **n = 8.** Borsuk(8) ⟺ rows m = 3..9 on [5/18, (m-1)/(2m)]. -/
theorem borsuk8_iff_rows : BorsukN 8 ↔
    RowOn 8 3 (Set.Icc (5/18) (1/3)) ∧ RowOn 8 4 (Set.Icc (5/18) (3/8)) ∧ RowOn 8 5 (Set.Icc (5/18) (2/5)) ∧
    RowOn 8 6 (Set.Icc (5/18) (5/12)) ∧ RowOn 8 7 (Set.Icc (5/18) (3/7)) ∧ RowOn 8 8 (Set.Icc (5/18) (7/16)) ∧
    RowOn 8 9 (Set.Icc (5/18) (4/9)) := by ...

## #print axioms (from compile logs)
# #print axioms of every main lean58 theorem (Lean v4.35.0-rc2, Mathlib 065356127b); from Borsuk/.scratch/lean58/build/*.log
LNBasic.lean (errors: 0)
  Borsuk58.borsukN_iff_unit: [propext, Classical.choice, Quot.sound]
  Borsuk58.exists_minBall: [propext, Classical.choice, Quot.sound]
  Borsuk58.centerInHull: [propext, Classical.choice, Quot.sound]
  Borsuk58.contact_normal_form: [propext, Classical.choice, Quot.sound]
  Borsuk58.jung: [propext, Classical.choice, Quot.sound]
  Borsuk58.jung_eq: [propext, Classical.choice, Quot.sound]
LNRows.lean (errors: 0)
  Borsuk58.borsukN_iff_rows_of_low: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsukN_iff_rowsB_of_low: [propext, Classical.choice, Quot.sound]
  Borsuk58.rowOn_of_fin: [propext, Classical.choice, Quot.sound]
  Borsuk58.ruleOn_of_fin: [propext, Classical.choice, Quot.sound]
  Borsuk58.splits_finset_iff: [propext, Classical.choice, Quot.sound]
  Borsuk58.not_borsukN_of_finset: [propext, Classical.choice, Quot.sound]
  Borsuk58.rule_of_contactCell: [propext, Classical.choice, Quot.sound]
  Borsuk58.rule_of_capCyl: [propext, Classical.choice, Quot.sound]
LNCone.lean (errors: 0)
  Borsuk58.Cone.exists_frame: [propext, Classical.choice, Quot.sound]
  Borsuk58.Cone.cone_ineq: [propext, Classical.choice, Quot.sound]
  Borsuk58.Cone.low_regime: [propext, Classical.choice, Quot.sound]
LNMain.lean (errors: 0)
  Borsuk58.borsukN_iff_rows: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsukN_iff_rowsB: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsuk5_iff_rows: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsuk6_iff_rows: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsuk7_iff_rows: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsuk8_iff_rows: [propext, Classical.choice, Quot.sound]
LNThmA.lean (errors: 0)
  Borsuk58.ThmA.step0: [propext, Classical.choice, Quot.sound]
  Borsuk58.ThmA.exists_dec: [propext, Classical.choice, Quot.sound]
  Borsuk58.ThmA.two_point: [propext, Classical.choice, Quot.sound]
  Borsuk58.ThmA.thmA: [propext, Classical.choice, Quot.sound]
LNPhiChk.lean (errors: 0)
  Borsuk58.ThmA.phi_bound: [propext, Classical.choice, Quot.sound]
LNPhiCert.lean (errors: 0)
  Borsuk58.ThmA.phi5: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb5._native.native_decide.ax_1_1]
  Borsuk58.ThmA.phi6: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb6._native.native_decide.ax_1_1]
  Borsuk58.ThmA.phi7: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb7._native.native_decide.ax_1_1]
LNThmB.lean (errors: 0)
  Borsuk58.Reg.regSplit_of_phi: [propext, Classical.choice, Quot.sound]
  Borsuk58.Reg.reg5: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb5._native.native_decide.ax_1_1]
  Borsuk58.Reg.reg6: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb6._native.native_decide.ax_1_1]
  Borsuk58.Reg.reg7: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb7._native.native_decide.ax_1_1]
  Borsuk58.borsuk5_iff_rowsB: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb5._native.native_decide.ax_1_1]
  Borsuk58.borsuk6_iff_rowsB: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb6._native.native_decide.ax_1_1]
  Borsuk58.borsuk7_iff_rowsB: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb7._native.native_decide.ax_1_1]

