# Brief edm6 — n = 6: a counterexample by Euclidean realisation of an 8-critical graph in ℝ⁶

## Context
Read:
- LEDGER § Shared and § n = 6; NOGO.md (ceilings and the n = 6 lines);
- agents/crit8/theorem_C.md, agents/crit8b/, agents/crit8c/ (the n = 8 pipeline: screens, nominees, realisation numerics, exact exclusions; Theorem C, P13, H3a);
- agents/graph/notes/ (Theorems Q and Γ, SOS certificates I_paley17.md, J_sos_certificates.md, K_paley_mechanism.md);
- agents/geo5/ (realisability tests for constraint systems, n = 4).

A counterexample in ℝ⁶ is a finite set whose diameter graph has χ ≥ 8. It suffices to map an 8-chromatic graph G into a diameter graph: points p_v ∈ ℝ⁶ with |p_u − p_v| = 1 on edges and ≤ 1 for all pairs (coincident non-adjacent vertices allowed).
- **Necessary conditions:**
  - ω ≤ 6 (Theorem B);
  - α ≥ 3 (Theorem A_α);
  - χ > 7 with no index-type, spectral or vector-chromatic certificate (Lemmas T and V): the colouring bound must be combinatorial, like C7[K4] for n = 8.
- **Already excluded:** Paley(37), Paley(41), six circulants with α ≤ 3, SG(10,2), SG(12,3) and Catlin blow-ups C_{2k+1}[K_3] (Theorem C).

## Goal (one decision; review 2026-12-04_1212, START 1)
Find an 8-critical graph that passes the screens and has a rank-≤ 6 Euclidean realisation, or exclude the natural families exactly.
1. **Screen candidates** (8-critical or 8-chromatic cores): K₇-free, α ≥ 3, with spectral, ϑ and index bounds ≤ 7. Name the source of each family (blow-ups, Hajós sums, vertex-critical graph lists, circulants with α ≥ 4, …).
2. **Realisation numerics:** penalty minimisation over Gram/EDM matrices of rank ≤ 6.
3. **For any penalty → 0:** exact coordinates (rationals or a stated number field), exact distances, and a DRAT certificate of non-7-colourability.
- **Decision:**
  - an exact realisation settles n = 6 (disproof; a Lean check of the certificate follows);
  - an exact exclusion of a whole family (SOS or Positivstellensatz) is an n = 6 barrier;
  - failures that are only numerical park the family with a reopen trigger.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes; label what fails (rule, relaxation, candidate, family).
- Get fresh reviewer verdicts; use exact or interval certificates.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes, computations only).
- Window: until 2026-12-06 10:00 UTC.
