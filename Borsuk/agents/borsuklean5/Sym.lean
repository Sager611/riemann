import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.Linarith

/-! Symmetric average of six noncommuting steps. A key is the sorted list
of draws. The merge rule only coalesces equal keys; correctness does not
depend on validating any order or collision-free hash. -/
namespace Five.Moment

abbrev I := Fin 7
abbrev Key := List I

def ins (i : I) : Key → Key
  | [] => [i]
  | j::l => if i ≤ j then i::j::l else j::ins i l

abbrev Table (M : Type) := List (Key × M)

variable {M : Type} [Add M]

def merge : Table M → Table M → Table M
  | [], l => l
  | h::l, [] => h::l
  | (a,x)::l,(b,y)::k =>
    if a = b then (a,x+y)::merge l k
    else if a < b then (a,x)::merge l ((b,y)::k)
    else (b,y)::merge ((a,x)::l) k
termination_by l k => l.length + k.length

def advance (f : I → M → M) (l : Table M) (i : I) :=
  l.map fun p => (ins i p.1,f i p.2)

def next (f : I → M → M) (l : Table M) : Table M :=
  (List.finRange 7).foldl (fun t i => merge t (advance f l i)) []

def table (f : I → M → M) (init : M) : ℕ → Table M
  | 0 => [([],init)]
  | n+1 => next f (table f init n)

noncomputable section

def weight (w : I → ℝ) (k : Key) := (k.map w).prod

def total (w : I → ℝ) (g : M → ℝ) (l : Table M) :=
  (l.map (fun p => weight w p.1 * g p.2)).sum

variable (w : I → ℝ) (g : M → ℝ)

lemma ins_weight (i : I) (k : Key) : weight w (ins i k) = w i * weight w k := by
  induction k with
  | nil => simp [ins,weight]
  | cons j l ih =>
    rw [ins]
    split
    · simp [weight]
    simp only [weight,List.map_cons,List.prod_cons] at *
    rw [ih,mul_left_comm]

omit [Add M] in
lemma cons_total (a : Key) (x : M) (l : Table M) :
    total w g ((a,x)::l) = weight w a * g x + total w g l := by simp [total]

lemma merge_total (hg : ∀ a b, g (a+b) = g a + g b) (l k : Table M) :
    total w g (merge l k) = total w g l + total w g k := by
  induction l,k using merge.induct with
  | case1 l => simp [merge,total]
  | case2 h l => simp [merge,total]
  | case3 x l a y k ih =>
    rw [merge,ite_eq_left rfl,cons_total,cons_total,cons_total,hg,ih];ring
  | case4 a x l b y k he hlt ih =>
    rw [merge,ite_eq_right he,ite_eq_left hlt,cons_total,ih];simp only [cons_total];ring
  | case5 a x l b y k he hlt ih =>
    rw [merge,ite_eq_right he,ite_eq_right hlt,cons_total,ih];simp only [cons_total];ring

omit [Add M] in
lemma advance_total (f : I → M → M) (l : Table M) (i : I) :
    total w g (advance f l i) = w i * total w (g ∘ f i) l := by
  induction l with
  | nil => simp [total,advance]
  | cons p l ih =>
    rcases p with ⟨k,x⟩
    rw [show advance f ((k,x)::l) i = (ins i k,f i x)::advance f l i from rfl,
      cons_total,cons_total,ins_weight,ih]
    simp only [Function.comp_apply]; ring

lemma next_total (hg : ∀ a b, g (a+b) = g a + g b) (f : I → M → M) (l : Table M) :
    total w g (next f l) = ∑ i, w i * total w (g ∘ f i) l := by
  have aux (is : List I) (t : Table M) :
      total w g (is.foldl (fun r i => merge r (advance f l i)) t) =
      total w g t + (is.map fun i => w i * total w (g ∘ f i) l).sum := by
    induction is generalizing t with
    | nil => simp
    | cons i is ih =>
      rw [List.foldl_cons,ih,merge_total _ _ hg, advance_total,List.map_cons,List.sum_cons,add_assoc]
  rw [next,aux]
  simp [total,Fin.sum_univ_succ,List.finRange_succ]

omit [Add M] in
lemma upper (hw : ∀ i, 0 ≤ w i) {l : Table M} (h : ∀ p ∈ l, g p.2 ≤ 0) :
    total w g l ≤ 0 := by
  induction l with
  | nil => simp [total]
  | cons p l ih =>
    rcases p with ⟨a,x⟩
    rw [cons_total]
    have hp : 0 ≤ weight w a := by
      unfold weight
      exact List.prod_nonneg (by intro a ha;obtain ⟨i,_,rfl⟩ := List.mem_map.mp ha;exact hw i)
    exact add_nonpos (mul_nonpos_of_nonneg_of_nonpos hp (h _ (List.mem_cons_self ..)))
      (ih fun p hp => h _ (List.mem_cons_of_mem _ hp))

end
end Five.Moment
