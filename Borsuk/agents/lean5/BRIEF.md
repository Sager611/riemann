# Brief lean5 — Lean: the mathematical reduction of P7 (the half that is not the checker)

## Context
- **Theorem P7** (agent p7cert; certified by two independent implementations, audited with no gaps; rounds/R071–R073). Every compact K ⊂ ℝ⁴ with diam K = 1 and smallest-enclosing-ball radius² r ≥ r₀ splits into 5 parts by its nearest-contact cells. Certified for r₀ = 1957/5000 and down to 0.38305.
- **The Lean obligation O5 = P7Cell r₀** (Borsuk/agents/lean4/Borsuk4Obligations.lean, namespace Settle4; DEPMAP.md). For p : Fin 5 → E (E = EuclideanSpace ℝ (Fin 4)) with ‖p a − o‖² = r ≥ r₀, dist (p a) (p b) ≤ 1, o = Σ w_a p_a, w > 0, Σ w = 1: every set {x | ∀ j, dist x (p i) ≤ dist x (p j) ∧ dist x (p j) ≤ 1} has diameter < 1.
- **The certificate** (agents/p7cert/LEAN_CERT.md): exact statements S1–S11, including the vertex reduction and the per-patch corner inequality, plus plain-text data files.
- **Agent lean4** writes the reflection checker over exact rationals/dyadics and its soundness theorem: check passes ⇒ every per-patch inequality of the certificate holds (Borsuk/agents/lean4/p7lean/).

## Your goal
The other half, in Lean 4 + Mathlib, no sorry: **(every per-patch inequality holds) ⇒ P7Cell r₀**. That is, formalize the mathematical reduction: Lemmas E, R, D, L, the vertex property, a-coordinates and the Gram identities, covering of the configuration space and of the directions, as stated in LEAN_CERT.md S1–S11 and P7_note.md.
- **Interface.** The interface statement (the exact form of "every per-patch inequality holds" that lean4's soundness theorem produces) is owned by lean4 in Borsuk/agents/lean4/p7lean/INTERFACE.md. Read it first, propose changes there in a short section, and stick to it.
- **Order.** Start with the parts independent of the data format (Lemmas E, R, D, L, the a-coordinate identities, as in BorsukREG.lean). Then the vertex property. Then glue to the interface.
- **Files:** your own, in Borsuk/agents/lean5/. Do not edit lean4's files; write proposals to INTERFACE.md only in a section headed "lean5 proposal".
- **Lean rules:** COMMON.md (write .lean files via python/bash; compile with `bash .scratch/lean4/leanrun.sh -- lake env lean FILE`; never lake build/update/clean). Record `#print axioms` output (standard axioms only). Get a reviewer verdict on statement fidelity.
