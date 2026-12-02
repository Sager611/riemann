# Brief lean4 — test the settlement route in Lean: Lemma REG (n = 4) and the n = 4 dependency map

## Context
- **Settlement rule.** A dimension counts as settled only when Lean-checked. The only Lean pipeline so far handles disproofs: integer point sets → LRAT → a Mathlib statement (code/lean_cert.py; Borsuk/lean/BorsukCol.lean, ToySimplex5Euclid.lean; rounds/R069.md).
- **Proof route for n = 4,** by squared circumradius r (contact lemma: Arman–Bondarenko–Prymak–Radchenko arXiv:2610.39078, Lemma 2; Chalmers arXiv:2611.17375, eq. (1)):
  - r < 3/10: five central simplex cones;
  - r ≥ 0.384: contact cells (P7; agent p7cert is certifying it);
  - the crux band [0.3, 0.384]: open (agents crux and cex4);
  - spherical subcases: agent sph.
  See Borsuk/TREE.md, NOGO.md, rounds/R068–R070.
- **Lemma REG** (agent p7cert; proved; reviewer NO GAPS; Borsuk/agents/p7cert/regular_cell.md, regular_check.py).
  - Statement: let v₁..v₅ be pairwise at distance 1 (a unit regular simplex), and let x, y satisfy |x − v_j| ≤ 1 for all j and lie in the same nearest-vertex cell (|x − v₁| ≤ |x − v_j| for all j; the same for y). Then |x − y| ≤ √(41/50) < 1.
  - Corollary: every bounded K ⊂ ℝ⁴ with diam K = 1 that contains a unit regular simplex splits into 5 parts of diameter < 1. Assign each point to its nearest vertex, breaking ties by index. Only the balls B(v_j, 1) are needed, not the circumball.

## Goal (in order)
1. **A Lean proof, no sorry,** with Mathlib and E = EuclideanSpace ℝ (Fin 4), of the corollary:
   `∀ K : Set E, Bornology.IsBounded K → Metric.diam K = 1 → (∃ v : Fin 5 → E, (∀ i, v i ∈ K) ∧ ∀ i j, i ≠ j → dist (v i) (v j) = 1) → ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1`.
   - **Hint:** stay coordinate-free. All constraints are polynomial in ⟨x − v₁, v_j − v₁⟩, |x − v₁|² and the fixed Gram matrix of v_j − v₁ (1 on the diagonal, 1/2 off it).
   - Prove the key inequality with a Positivstellensatz/SOS certificate computed in Python and checked in Lean (nlinarith with explicit products as hints, or linear_combination).
   - Mind the Metric.diam conventions: unbounded sets and the empty set.
2. **The settlement obligations for n = 4, in Lean form.** A file stating Borsuk(4) (the Mathlib form as above, for bounded K with diam K > 0), decomposed into named hypotheses: scaling and closure reductions, the contact lemma, and the regime lemmas. For each, record its status: proved in Lean, proved on paper, certified computation, or open.
   Also write Borsuk/agents/lean4/DEPMAP.md: exact statement, hypotheses, uncovered cases, and the Lean obligation for every step.
3. **If time remains:** Lean-check the central-cone lemma for r < 3/10 (cone ∩ ball has diameter √(10r/3)).

## Rules
Follow the Lean rules in COMMON.md: write .lean files via python or bash; compile with `bash .scratch/lean4/leanrun.sh -- lake env lean FILE`; import only the Mathlib modules you need; never run lake build, update or clean.

## Deliverables
Compiled Lean files in Borsuk/agents/lean4/ with their `#print axioms` output (standard axioms only; native_decide only where unavoidable), plus DEPMAP.md.
