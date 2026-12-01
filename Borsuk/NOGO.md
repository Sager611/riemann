# Borsuk: barriers

Rule (Adrian, 29 Nov 2026): no approach is dead without a proof. A node is dead only when a proof or an exact certificate kills exactly the stated claim; every "beyond reach", "stalls" or "judged dead" verdict is an open lead, and such seeming dead ends are revisited first. One line per item: id — claim — evidence (round).

## Proven (exactly the stated claim)
- D4a — finite sets on S³_r with r > D/√2 have χ(G) ≤ 4 (Kupavskii arXiv:1306.3910 Thm 1) — R001.
- D8 — every complete join A ∨ B in an ℝ⁴ diameter graph has χ ≤ 5 (lemma L1: A, B on orthogonal concentric spheres, R_A² + R_B² = D²) — R001.
- D3 — two-distance sets in ℝ⁴ have ≤ 10 points (g(4) = 10, Szöllősi–Östergård arXiv:1804.06040) and every 6-critical ℝ⁴ diameter graph has ≥ 11 vertices (L4: Gallai + L1–L3) — R001, R002.
- D7 (part) — the 11-vertex Mycielskian M(K₅) is not an ℝ⁴ diameter graph — R006.
- D1 (part) — orbit subsets with diametral angle < 90° (Kupavskii Thm 2) or = 90° (Lemma N, Borsuk/notes/p19_orthogonality.md) are not counterexamples; every threshold of every single orbit (regular and uniform 4-polytopes of the A4, B4, F4, H4 families, root systems) has a 5-colourable diameter graph (the last four, at 120°: whole-orbit colourings, Borsuk/certs/d1_120) — R005, R041, R043, R047, R048.
- Q4 (part) — single Weyl orbits: every threshold in ℝ⁵ (94), ℝ⁶ (40), ℝ⁷ (16) and 26 of 29 in ℝ⁸ (open: E8 second shell at 120°, 104.48°, 90°) has no subset needing n + 2 parts — R055, R061.
- Q5 (part) — every X ⊂ ℝ⁸ containing a copy of ℂP² with diam X = diam ℂP² lies in the ball hull (spectra in a Reuleaux triangle, constant width) and splits into 9 parts — Lemma R, notes/p21_cp2_ballhull.md, R045, R067.
- Q4 unions (n = 5, 6) — no subset of any of the 178 two-orbit unions q·O(v1) ∪ p·O(v2) of code/un_jobs.txt in ℝ⁵ (2,625 thresholds) or ℝ⁶ (3,047) needs n + 2 parts (exact integers; certs/q4_unions/un_n56.jsonl.gz, code/un_complete.py) — R066, R067.
- D1 unions — no subset of any of the 8,726 two-orbit unions of d1_union.py is a counterexample (float tolerance 10⁻⁷) — R050, R053, R055, R058.
- D16 (part) — subsets of the octagonal windows (R, R*) = (4.0, 1.5), (3.0, 2.0), (2.5, 2.5), (3.5, 2.0), (3.0, 2.5), (4.0, 2.0), (3.5, 2.5) — R065, R066.
- D15 (part) — subsets of the icosian quasicrystal windows (R, R*) = (1.7, 1.3), (2.0, 1.2), (2.4, 1.1) (= (2.6, 1.0)), (2.0, 1.6), (2.8, 1.0), (2.5, 1.3), (2.3, 1.5) — R062–R066.
- D2 (part) — ℤ⁴, D4 (s ≤ 70), A4 (s ≤ 60), A4* (scaled ×5, s ≤ 300): no subset of squared diameter s is a counterexample; in ℝ⁵–ℝ⁸ (target χ ≥ n + 2): ℤ⁵ (s ≤ 17), D5 (s ≤ 16), ℤ⁶ (s ≤ 11), D6 (s ≤ 10), ℤ⁷ (s ≤ 7), E8 (s = 8) — R005, R049, R052, R053, R058–R066.
- Outer bodies — β₅(H(1,0,0,0)) ≥ 0.9849 and β₅(H(0.8,0,0,0)) ≥ 0.9899 (exact points, DRAT): a 5-part proof cannot use the outer body H(u) alone with more than 1–2 % margin — R006, R040.
- Merging lemma as stated (6 convex pieces → 5) — 23–27-point diameter-1 sets have unit pairs across all 15 piece pairs — R028.
- D4b (radius = D/√2) — finite sets on a sphere of radius D/√2 in ℝ⁴ split into 4 parts (Lemma N′, Borsuk/notes/p20_nonobtuse.md); radius > D/√2: Kupavskii Thm 2 — R041, R046.
- Spherical sets in ℝ⁴ with diametral angle ∉ (90°, 131.81°) — 5 parts (Proposition S, Borsuk/notes/p20_nonobtuse.md) — R051.
- ℝ⁴ ⊕ ℝ⁴ joins (n = 8) — two non-obtuse 90°-sets in orthogonal ℝ⁴'s have χ ≤ 4 + 4 = 8 < 10 (Lemma N′); joins of ℝ^a pieces with a ≤ 4 never beat a + b — R046.
- Projector sets of Euclidean Jordan algebras (n ≤ 8) — primitive idempotents with Frobenius metric are the OpenAI-type sets; in trace-one dimension ≤ 8 the simple algebras give only round spheres (spin factors; n + 1 parts, LS-tight), ℝP² ⊂ ℝ⁵ (6 icosahedral cells of angular diameter 70.5° < 90°) and ℂP² ⊂ ℝ⁸ (R045); direct sums give complete joins, which stay tight. The first non-tight one is ℝP³ ⊂ ℝ⁹ (OpenAI) — R045, R050.
- Generic SU(3) flag orbits (n = 8) — antipodal diametral pairs only; free ℤ₂-space of dimension 6 ⇒ 8-part cover — R046.
- Q1, Q2 (n = 8) — the ℂP² projector set {uu*} ⊂ trace-one Herm₃ ≅ ℝ⁸ splits into 9 parts of diameter < √2 (certificate Borsuk/certs/cp2_9part, interval cell radii + exact pair check), so neither ℂP² nor any subset of it is a counterexample; χ(O(ℂ³)) ≤ 9 — R045.

## Open: unproven verdicts (reopened 29 Nov 2026, revisit first)
- P5 — Tolmachev's outer bodies H(u) to 5 parts: called "beyond reach" (4–5-contact normal forms, 6–10 parameters), never shown impossible — R003, R006.
- P3 — same method as P5 — R006.
- P1 — universal covers: the known ones fail; no systematic search for a new cover — R006.
- P2 — constant-width classes: no reduction to the proved classes found, none ruled out — R004, R006.
- P4 — topology: only the tried invariants (ℤ₂-index, genus, LS) are capped at 5 (L5) — R001, R004, R006.
- D4b — spheres with r < D/√2 (diametral angle > 90°): fixed partitions fail; the D1 lens search covers orbit subsets — R006, R043.
- D5 — algebraic constructions at d = 4: only known families checked — R006.
- D6 — OpenAI-type continua in ℝ⁴: projector sets do not fit d = 4; other continua (orbits, Grassmannian or flag sections, unions) untested — R001.
- D7 — 6-critical graphs on ≥ 12 vertices: not enumerated — R006.
- D9 — multistart optimisation of β₅/diam peaks at 0.913 (local search only) — R004.
- D1 — unions of orbits and other point sets; continuum colourings of S³ avoiding one angle (R048) — R005, R043, R048.
- D2 — larger s (A4 from s = 26; lattice subsets become as general as finite sets as s grows) — R005, R049.
- Fans and trees — sampled fan values are 3–4 % optimistic; root best fan on H(0.3,1,1,1) is the central simplex fan (1.029 = √(10ρ/3)); rigorous support and pin trees did not converge from it (empirical) — R040–R042.
- Q6 (n = 5–8) — non-obtuse finite sets with χ ≥ n + 2 (90° class): D5, E6 roots exhaustively negative; larger pools running — R046.
- n = 8, other continua — supersets, deformations and unions of ℂP² (its 9-partition has angle slack only 0.002 rad at N = 9,000), other SU(3)/SO(n) orbits, projections of ℝP³ ⊂ ℝ⁹ to ℝ⁸: untested — R045.
