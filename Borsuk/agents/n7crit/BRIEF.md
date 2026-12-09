# n7crit — n = 7 disproof: 9-critical graphs with a rank-7 realisation

Wave 1, 9 Dec 2026. Orca agent (pi, openai/gpt-6.2-sol, thinking max). Rules: Borsuk/agents/COMMON.md (attached; obey it). Write only in Borsuk/agents/n7crit/. Paths below are relative to Borsuk/ unless they start with Borsuk/.

**Obligation.** An explicit finite X ⊂ ℝ⁷ (exact coordinates, diameter 1) whose diameter graph is not 8-colourable (DRAT).
**Barriers.** Theorem B (K₈ gadgets), Theorem U (vertices of 7-cliques induce an 8-colourable subgraph), Lemmas T, V+ (index, ϑ, Hoffman ≤ 8), A_α, Theorem Q, Theorem C; Q4 Weyl orbits and unions: computational exclusions for n = 7; ℤ⁷ s ≤ 7 dead; D7: Schrijver graphs realise exactly in dimension χ − 1 (numerical, R069).
**Task.** Structure, not enumeration: graph families with χ ≥ 9 and α ≥ 3 escaping every barrier; cheap exact necessary conditions for a rank-7 realisation (stress/rigidity counts, spherical neighbourhood constraints, ϑ ≤ 8); exact realisation tests on survivors. Agent q11stress does n = 6 (read Borsuk/agents/q11stress/ only, never edit; don't duplicate its families). Before each search, explain why the family should contain a realisable member.
**Start.** NOGO.md (Q4, Q6, Q7; Theorems B, C, Q, U), agents/edm6/theorem_U.md, agents/gadget/STATUS.md, TREE.md row D7, rounds/R069.md.
**Deliver.** Exact realisation ⇒ disproof of n = 7 (Lean via Borsuk/code/lean_cert.py); else a proved exclusion theorem for a named family.
