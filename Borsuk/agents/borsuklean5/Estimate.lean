import Distance
import BoxHull
import Mathlib.Analysis.Convex.Function

/-! Convexity reduces the two diameter tests to independent integer
checks on every vertex pair. -/
noncomputable section
namespace Five
open Set

abbrev Coord := Fin 5 → ℝ
def coords (x : P) : Coord :=
  ![(3*x 0+2*x 1+x 2)/4,(-x 0+2*x 1+x 2)/4,(-x 0-2*x 1+x 2)/4,
    (-x 0-2*x 1-3*x 2)/4,x 3]

def rev (top : Bool) (x : Coord) : Coord :=
  if top then ![x 0,x 3,x 2,x 1,x 4] else ![x 3,x 2,x 1,x 0,x 4]

def sqDist (x y : Coord) := ∑ i, (x i - y i)^2
def ds (top : Bool) (x y : P) := sqDist (coords x) (rev top (coords y))

lemma coords_lin (a b : ℝ) (x y : P) (i : Fin 5) :
    coords (a • x + b • y) i = a * coords x i + b * coords y i := by
  fin_cases i <;> simp [coords] <;> ring

lemma rev_lin (top : Bool) (a b : ℝ) (x y : P) (i : Fin 5) :
    rev top (coords (a • x + b • y)) i = a * rev top (coords x) i + b * rev top (coords y) i := by
  cases top <;> fin_cases i <;> simp [rev,coords_lin]

@[fun_prop] lemma coords_cont (i : Fin 5) : Continuous (fun x => coords x i) := by
  fin_cases i <;> simp [coords] <;> fun_prop

@[fun_prop] lemma rev_cont (top : Bool) (i : Fin 5) : Continuous (fun x => rev top (coords x) i) := by
  cases top <;> fin_cases i <;> simp [rev] <;> fun_prop

lemma sq_mix {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (he : a+b = 1) (u v : ℝ) :
    (a*u+b*v)^2 ≤ a*u^2 + b*v^2 := by
  have he' : (a*u+b*v)^2 + (a*b)*(u-v)^2 = (a+b)*(a*u^2+b*v^2) := by ring
  rw [he,one_mul] at he'
  linarith only [he',mul_nonneg (mul_nonneg ha hb) (sq_nonneg (u-v))]

lemma convex_test {f : P → Coord}
    (h : ∀ a b x y i, a+b = 1 → f (a • x + b • y) i = a*f x i + b*f y i) (d : ℝ) :
    Convex ℝ {x | ∑ i, (f x i)^2 ≤ d} := by
  intro x hx y hy a b ha hb he
  change ∑ i, (f _ i)^2 ≤ d
  calc
    _ ≤ ∑ i, (a*(f x i)^2 + b*(f y i)^2) := by
      apply Finset.sum_le_sum
      intro i _
      rw [h _ _ _ _ _ he]
      exact sq_mix ha hb he _ _
    _ ≤ d := by
      rw [Finset.sum_add_distrib,← Finset.mul_sum,← Finset.mul_sum]
      exact (add_le_add (mul_le_mul_of_nonneg_left hx ha)
        (mul_le_mul_of_nonneg_left hy hb)).trans (by rw [← add_mul,he,one_mul])

lemma left_test (top : Bool) (y : P) (d : ℝ) :
    Convex ℝ {x | ds top x y ≤ d} := by
  apply convex_test (f := fun x i => coords x i - rev top (coords y) i)
  intro a b x z i h
  rw [coords_lin]
  linarith only [congrArg (fun w : ℝ => w*rev top (coords y) i) h]

lemma right_test (top : Bool) (x : P) (d : ℝ) :
    Convex ℝ {y | ds top x y ≤ d} := by
  apply convex_test (f := fun y i => coords x i - rev top (coords y) i)
  intro a b y z i h
  rw [rev_lin]
  linarith only [congrArg (fun w : ℝ => w*coords x i) h]

def goal : ℝ := (99999/100000)^2

lemma as_real (p : H) (i : Fin 5) : coords p.pt i =
    (![p.bary.x,p.bary.y,p.bary.z,p.bary.d,p.bary.t] i : ℤ) / ((4:ℝ)*p.d) := by
  fin_cases i <;> simp [coords,H.pt,H.bary] <;> ring

lemma rev_real (top : Bool) (p : H) (i : Fin 5) : rev top (coords p.pt) i =
    let a := p.bary.rev top
    (![a.x,a.y,a.z,a.d,a.t] i : ℤ) / ((4:ℝ)*p.d) := by
  cases top <;> fin_cases i <;> simp [rev,H.rev,as_real]

def H.vals (p : H) : Fin 5 → ℤ := ![p.x,p.y,p.z,p.d,p.t]

lemma real_sq (p : H) : ∑ i, (p.vals i : ℝ)^2 = (p.sq:ℝ) := by
  rw [Fin.sum_univ_succ,Fin.sum_univ_four]
  simp [H.vals,H.sq,H.dot]
  ring

lemma test_spec {top : Bool} {p q : H} (hp : 0 < p.d) (hq : 0 < q.d)
    (ht : within top p q = true) : ds top p.pt q.pt ≤ goal := by
  let a := (H.scale q.d p.bary).sub (H.scale p.d (q.bary.rev top))
  have ep : (0:ℝ) < p.d := by exact_mod_cast hp
  have eq : (0:ℝ) < q.d := by exact_mod_cast hq
  have h (i : Fin 5) : coords p.pt i - rev top (coords q.pt) i =
      (a.vals i : ℝ)/(4*p.d*q.d) := by
    rw [as_real,rev_real]
    fin_cases i <;> simp [a,H.vals,H.sub,H.scale] <;> field_simp
  unfold ds sqDist
  simp only [h, div_pow,← Finset.sum_div,real_sq]
  have hw : a.sq * 10000000000 ≤ (4 * 99999 * p.d * q.d)^2 := of_decide_eq_true ht
  have he : (a.sq:ℝ) * 10000000000 ≤ (4 * 99999 * (p.d:ℝ) * q.d)^2 := by exact_mod_cast hw
  rw [div_le_iff₀ (by positivity)]
  unfold goal;linarith only [he]

lemma cell_spec {top : Bool} {c : Cell} {x y : P} (ht : test c top = true)
    (hx : x ∈ poly (H.box c.floor)) (hy : y ∈ poly (H.box c.floor))
    (sx : x ∈ poly (c.planes top)) (sy : y ∈ poly (c.planes top)) : ds top x y ≤ goal := by
  have hl : c.floor ≤ 10 := by unfold Cell.floor;split <;> decide
  refine lift_test c.floor hl _ ?_ (left_test top y goal) ?_ hx sx
  · unfold ds sqDist
    exact isClosed_le (by fun_prop) continuous_const
  intro p hp dp
  refine lift_test c.floor hl _ ?_ (right_test top p.pt goal) ?_ hy sy
  · unfold ds sqDist
    exact isClosed_le (by fun_prop) continuous_const
  intro q hq dq
  have hh := List.all_eq_true.mp ht p hp
  exact test_spec dp dq (List.all_eq_true.mp (Bool.and_eq_true_iff.mp hh).2 q hq)

end Five
