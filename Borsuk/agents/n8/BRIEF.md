# Brief n8 — n = 8 disproof lane (capped speculative)

## Known
- **Counterexample in ℝ⁹:** Borsuk fails for d ≥ 9 (OpenAI preprint #156, github.com/openai/math). ℝP³ = {xxᵀ : |x| = 1} ⊂ trace-one Sym₄ ≅ ℝ⁹ needs ≥ 11 parts, by a topological argument (odd maps and labelled triangulations, "equality argument"). A text copy may be at /tmp/oai156.txt; otherwise fetch it.
- **Dead in ℝ⁸ by proof:**
  - ℂP² ⊂ trace-one Herm₃ ≅ ℝ⁸ splits into 9 parts (certified, R045);
  - every superset or union containing ℂP² (Lemma R, notes/p21_cp2_ballhull.md: its ball hull has constant width);
  - projector sets of Jordan algebras of dimension ≤ 8; SU(3) flag orbits; joins.
- **Numerically easy:** projections of ℝP³ to ℝ⁸.
- **Finite searches, all negative:** E8 orbits, lattices, {0, ±1}⁸, orbit unions, self-dual cones.

## Insight to exploit
An OpenAI-type obstruction needs a diametral relation of codimension 1: each point's diametral partners form a hypersurface, as orthogonality does in ℝP³, realised as the maximal distance. In ℝ⁸ the natural quadratic (Veronese) embeddings do not fit: k(k+1)/2 − 1 = 9 for k = 4.

## Goal
Decide whether some continuum or finite set in ℝ⁸ with a codimension-1 diametral relation needs 10 parts. Otherwise prove barriers for the natural classes.

## Candidate classes
1. **Hyperplane sections of ℝP³ in Sym₄⁰.** These are the points of ℝP³ on a quadric xᵀBx = 0 (Clifford torus, S²-type quadrics). Compute their Borsuk numbers; expected small, so prove or refute.
2. **Orbits of compact groups in 8-dimensional real representations** (SU(3) adjoint, Spin(7), SU(2) spin-3/2 ≅ ℂ⁴, SO(4)×SO(2) on ℝ⁴⊗ℝ², …) whose matrix coefficient ⟨v, gv⟩ is minimised on a codimension-1 set.
3. **Deformations of ℂP²** (its 9-partition had only 0.002 rad slack) that keep a rich diametral relation.
4. **Read OpenAI #156:** list exactly which topological inputs give ≥ 11 parts, and whether any 8-dimensional object can carry them.

## Tools
Borsuk/code/proj_epsmax.py, proj_rp3m.py, cp2_robust.py, cp2_equiv.py (ε_max robust colourings); the Lemma R proof as a model for barrier lemmas.

## Deliverables
Barrier lemmas with proofs, or a candidate with an exact-certificate route (Borsuk/code/lean_cert.py handles integer points).
