import Std.Tactic.BVDecide.LRAT.Checker
open Std.Sat Std.Tactic.BVDecide

/-! Generic part: the K-colouring CNF of a graph (vertices 0..N-1, edge list) and its semantics.
Atom of vertex i and colour c (c < K): i*K + c (0-based atoms; DIMACS variable = atom + 1, as in the LRAT checker's convertClause).  Clause order: one "at least one colour" clause per vertex,
then for each edge (in list order) K "not both colour c" clauses (c = 0..K-1).  This order is the DIMACS order of
Borsuk/code/lean_cert.py, so LRAT clause ids agree. -/
namespace BorsukCol

def var (K i c : Nat) : Nat := i * K + c

def atLeastOne (K i : Nat) : CNF.Clause Nat :=
  CNF.Clause.ofLiterals ((List.range K).map fun c => (var K i c, true))

def conflict (K i j c : Nat) : CNF.Clause Nat :=
  CNF.Clause.ofLiterals [(var K i c, false), (var K j c, false)]

def clauses (N K : Nat) (edges : List (Nat × Nat)) : List (CNF.Clause Nat) :=
  (List.range N).map (atLeastOne K) ++ edges.flatMap (fun e => (List.range K).map (conflict K e.1 e.2))

def cnf (N K : Nat) (edges : List (Nat × Nat)) : CNF Nat := ⟨(clauses N K edges).toArray⟩

def assign (K : Nat) (f : Nat → Nat) (v : Nat) : Bool := f (v / K) == v % K

theorem assign_var (K i c : Nat) (f : Nat → Nat) (hc : c < K) :
    assign K f (var K i c) = (f i == c) := by
  have hK : 0 < K := by omega
  have h2 : (i * K + c) / K = i := by
    rw [Nat.add_comm, Nat.add_mul_div_right c i hK, Nat.div_eq_of_lt hc, Nat.zero_add]
  have h3 : (i * K + c) % K = c := by
    rw [Nat.add_comm, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt hc]
  simp only [assign, var, h2, h3]

theorem eval_cnf (N K : Nat) (edges : List (Nat × Nat)) (f : Nat → Nat)
    (hf : ∀ i, i < N → f i < K) (he : ∀ e ∈ edges, f e.1 ≠ f e.2) :
    (cnf N K edges).eval (assign K f) = true := by
  simp only [CNF.eval, cnf, List.all_toArray, List.all_eq_true]
  intro cl hcl
  simp only [clauses, List.mem_append, List.mem_map, List.mem_range, List.mem_flatMap] at hcl
  rcases hcl with ⟨i, hi, rfl⟩ | ⟨e, he', c, hc, rfl⟩
  · simp only [atLeastOne, CNF.Clause.eval, CNF.Clause.literals_ofLiterals, List.any_map, List.any_eq_true,
      List.mem_range]
    exact ⟨f i, hf i hi, by simp [assign_var K i (f i) f (hf i hi)]⟩
  · simp only [conflict, CNF.Clause.eval, CNF.Clause.literals_ofLiterals, List.any_cons, List.any_nil,
      assign_var K _ c f hc]
    have hne := he e he'
    by_cases h1 : f e.1 = c
    · have h2 : f e.2 ≠ c := fun h => hne (h1.trans h.symm)
      simp [h2]
    · simp [h1]

theorem no_colouring (N K : Nat) (edges : List (Nat × Nat)) (h : (cnf N K edges).Unsat) :
    ∀ f : Nat → Nat, (∀ i, i < N → f i < K) → ∃ e ∈ edges, f e.1 = f e.2 := by
  intro f hf
  apply Classical.byContradiction
  intro hc
  have he : ∀ e ∈ edges, f e.1 ≠ f e.2 := fun e he heq => hc ⟨e, he, heq⟩
  have h1 := h (assign K f)
  rw [eval_cnf N K edges f hf he] at h1
  exact Bool.noConfusion h1

end BorsukCol
