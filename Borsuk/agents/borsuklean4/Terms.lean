import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.LinearAlgebra.AffineSpace.Independent
import Mathlib.Topology.MetricSpace.Bounded
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

/-! Three contacts in dimension four. Statements in the units of Route6 and of REDUCTION. -/

noncomputable section
namespace Three

-- Route6 definitions, kept in a separate namespace for independent replay.
abbrev E := EuclideanSpace ℝ (Fin 4)

def Splits (K : Set E) : Prop := ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1

def IsMinBall (K : Set E) (c : E) (R : ℝ) : Prop :=
  K ⊆ Metric.closedBall c R ∧ ∀ c' R', K ⊆ Metric.closedBall c' R' → R ≤ R'

def ContactRep (K : Set E) (c : E) (R : ℝ) (m : ℕ) : Prop :=
  ∃ (p : Fin m → E) (w : Fin m → ℝ), AffineIndependent ℝ p ∧ (∀ a, p a ∈ K) ∧ (∀ a, dist (p a) c = R) ∧
    (∀ a, 0 < w a) ∧ ∑ a, w a = 1 ∧ ∑ a, w a • p a = c

def AtThird (K : Set E) : Prop :=
  IsCompact K ∧ Metric.diam K = 1 ∧ ∃ c R, IsMinBall K c R ∧ R ^ 2 = 1/3 ∧ ContactRep K c R 3

def UniformEndpoint : Prop :=
  ∃ T : ℝ, T < 1 ∧ ∀ K, AtThird K →
    ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) ≤ T

def Endpoint : Prop :=
  ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
    R ^ 2 = 1/3 → ContactRep K c R 3 → Splits K

theorem UniformEndpoint.endpoint (h : UniformEndpoint) : Endpoint := by
  obtain ⟨T, ht, h⟩ := h
  intro K hK hd c R hm hr hc
  obtain ⟨A, hA, hs⟩ := h K ⟨hK, hd, c, R, hm, hr, hc⟩
  exact ⟨A, hA, fun i => lt_of_le_of_lt (hs i) ht⟩

/-- Transverse vectors. The components of v along d and d rotated by +90° are
    d.dot v and d.det v respectively, for unit d. -/
structure V where
  x : ℝ
  y : ℝ

def V.dot (u v : V) := u.x * v.x + u.y * v.y
def V.det (u v : V) := u.x * v.y - u.y * v.x
def V.sq (v : V) := v.dot v
def east : V := ⟨1, 0⟩

/-- The order i,j,k is arbitrary. b is transverse, d is depth. -/
structure Pt where
  i : ℝ
  j : ℝ
  k : ℝ
  d : ℝ
  b : V

def slack (x y : Pt) : ℝ :=
  3 * (x.i * y.i + x.j * y.j + x.k * y.k) + 2 * x.b.dot y.b - x.d * y.d

def Pt.good (x : Pt) : Prop :=
  0 ≤ x.i ∧ 0 ≤ x.j ∧ 0 ≤ x.k ∧ 0 ≤ x.d ∧ x.d ≤ 1 ∧
  x.i + x.j + x.k = 1 + x.d ∧ slack x x = 3

def Pt.reg (x : Pt) : Prop := x.i < 1 ∧ x.j < 1 ∧ x.k < 1

def Path (s : V) (w x y : Pt) : Prop :=
  w.reg ∧ x.reg ∧ y.reg ∧ x.i = 0 ∧ y.k = 0 ∧ slack w x = 0 ∧ slack x y = 0 ∧
  0 ≤ s.dot w.b ∧ s.det w.b ≤ 0 ∧ 0 ≤ s.dot x.b ∧ 0 ≤ s.det x.b ∧
  s.dot y.b ≤ 0 ∧ 0 ≤ s.det y.b

def C : Prop :=
  ∀ X : Set Pt, X.Finite → (∀ x ∈ X, x.good) → (∀ x ∈ X, ∀ y ∈ X, 0 ≤ slack x y) →
    ∃ s : V, s.sq = 1 ∧ ¬ ∃ w ∈ X, ∃ x ∈ X, ∃ y ∈ X, Path s w x y

/-- Cartesian coordinates of the point in §4 and its relative mass M. -/
structure Test where
  P : V
  M : ℝ

def V.lam (d P : V) := d.dot P - d.x
def V.nu (d P : V) := d.det P + d.y
def Ms (r : ℝ) := 2 * r / (3 * r - 1)

def S (d : V) (μ : ℝ) (t : Test) : Prop :=
  0 ≤ d.dot t.P ∧ 0 ≤ d.det t.P ∧ t.P.y ≤ 0 ∧
  ((1 ≤ t.M ∧ t.M ≤ 3 / (2 * μ) ∧ t.P.x ≤ t.M ∧ 0 ≤ d.nu t.P) ∨
   (1 / μ ≤ t.M ∧ t.M ≤ 1 ∧ t.P.x ≤ 1 ∧ 1 ≤ t.P.sq ∧ Ms t.P.sq ≤ t.M ∧
    Ms t.P.sq * (-d.y) ≤ d.det t.P))

def Kfac (t c : Test) := max 1 (t.M / c.M)

def Test.N (t : Test) := t.P.sq / (3 - 2 * t.M) - 1

/-- The M = 3/2 branches precede all uses of the quotient for that argument. -/
def alpha (t c : Test) : ℝ :=
  if 3 - 2 * t.M = 0 then 1
  else if t.N ≤ 0 ∨ 3 - 2 * c.M = 0 then 0
  else if c.N ≤ t.N then 1 else t.N / c.N

def A (d e : V) (t c : Test) : Prop :=
  0 ≤ t.P.det c.P ∧ e.dot t.P ≤ Kfac t c * e.dot c.P ∧
  (1 ≤ t.M → e.dot c.P < e.dot t.P → alpha t c * d.nu c.P ≤ d.nu t.P)

def B (d : V) (t c : Test) : Prop :=
  t.P.det c.P ≤ 0 ∧ d.dot t.P ≤ Kfac t c * d.dot c.P

def F (e : V) (t : Test) : Prop := e.dot t.P ≤ 3 / 2 * e.x

/-- d i = (cos βᵢ, −sin βᵢ); the determinant comparison is in the open lower half. -/
structure Row (n : ℕ) where
  d : Fin (n+1) → V
  L : Fin (n+1) → ℝ
  unit : ∀ i, (d i).sq = 1
  lower : ∀ i, (d i).y < 0
  ordered : ∀ i j, i < j → 0 < (d j).det (d i)
  past : (d (Fin.last n)).x < 0

def Row.OSI {n : ℕ} (r : Row n) (μ : ℝ) : Prop :=
  r.L (Fin.last n) ≤ -(r.d (Fin.last n)).x ∧
  ∀ i t, S (r.d i) μ t →
    (∀ j, j < i → F (r.d j) t ∨
      ∃ c, S (r.d j) μ c ∧ (r.d j).lam c.P ≤ r.L j ∧
        (A (r.d i) (r.d j) t c ∨ B (r.d i) t c)) →
    (r.d i).lam t.P < r.L i

def OSI : Prop := ∀ μ : ℝ, 1 ≤ μ → μ ≤ 3/2 → ∃ n, ∃ r : Row n, r.OSI μ

end Three
