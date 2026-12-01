# Brief graph — n = 5, 6, 7 disproof via graph-first constructions and gadgets

## Known (all negative)
- Finite structured searches for n = 5–7: Weyl orbits; all 178 unions of two signed-permutation orbits per n; lattices ℤⁿ, Dₙ; non-obtuse subsets of {0, ±1}⁶ and {0, ±1}⁷ (orthogonality χ ≤ n + 1); strongly self-dual sets; self-dual cone completions (exact). All have at most n + 1 colours.
- Graph-first screening (R069, code/gf_realize.py, penalty minimisation):
  - every tested Schrijver graph SG(m, k) is a diameter subgraph exactly in dimension χ − 1, which is tight, and fails one dimension lower (penalty ≥ 0.79);
  - KG(8,2) realises only in ℝ⁷.
- Topological graphs therefore give tight sets.

## Goal
A finite X ⊂ ℝⁿ (n ∈ {5, 6, 7}) whose diameter graph has χ ≥ n + 2, with exact coordinates, which would be a counterexample. Otherwise, barriers explaining why whole construction classes fail.

## Routes
1. **Non-topological high-chromatic graphs.** Generalised Kneser/Johnson graphs J(m, k, t); Hamming-distance graphs; strongly regular graphs and two-distance sets (e.g. the Schläfli 27-set in ℝ⁶); orthogonality graphs of ±1 vectors; Mycielski/Hajós/Ore constructions from realisable pieces. Screen by realisability in ℝⁿ: gf_realize.py; extend it with subgraph search (which induced subgraphs with χ ≥ n + 2 realise?). For survivors: exact algebraic coordinates, then SAT colouring.
2. **Colour-forcing gadgets (node D11).** In an (n+1)-colouring every K_{n+1} (unit regular simplex) uses all colours. Glue rigid simplices, sharing at most n − 1 vertices (two simplices sharing n vertices have apexes too far apart), so colours are forced, and look for a contradiction inside a diameter-1 set. Check each gadget's geometry with realisability tests.
3. **Start with n = 5**, the smallest open disproof case after n = 4.

## Deliverables
Candidates with exact coordinates and the Lean pipeline (code/lean_cert.py, integer points), or a barrier list with evidence status.
