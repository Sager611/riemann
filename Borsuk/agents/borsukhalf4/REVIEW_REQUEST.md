# Review request: three contacts at r = 1/3

Exact statements, in the order in which they are used. Units scaled by √3. Previous result used: Lemma 1 (projection lemma) of [borsukphases4/REDUCTION.md](../borsukphases4/REDUCTION.md), accepted in its review.

| # | Statement | Proof | Kind |
|---|---|---|---|
| 1 | Finite X, i ≠ k: if some phase has no path w–x–y, X has a proper five-colouring of its unit pairs | REDUCTION §1 | paper, core in Lean (`rule`) |
| 2 | Coordinates (P, m, R) on Tᵢ; constraints as linear bounds in P | REDUCTION §2 | paper, Lean (`coord_gt_depth`, `quadric`, `polar_form`) |
| 3 | A path covers the arc [η, ω] of phases; relations (T1)–(T3), (F), (A), (B) behind the base point of least R | REDUCTION §3–4 | paper, parts in Lean (`turn_forward`, `quotient_bound`, `add_quotient`, `scale_quotient`) |
| 4 | (OSI) for every μ_b ∈ [1, 3/2], 47 directions, closed parameter ranges | table.txt with certify.c and, independently, verify2.rs | **certified** |
| 5 | (OSI) implies: every finite admissible X has a phase without a path, for all i ≠ k | REDUCTION §5 | paper |
| 6 | Every compact admissible X splits into five parts of smaller diameter | CLOSED §1–3 | paper; case 3 uses #4, cases 1 and 2 use no computation; Lemma 2 of case 2 in Lean (`no_coexistence`) |
| 7 | One T < 1 for all admissible sets, and a band r ∈ [1/3 − η, 1/3] | CLOSED, corollary | paper, no explicit η or T |

## Where an error would hurt most
1. REDUCTION, Lemma 8: which of (A), (B) applies (persistence of the chosen paths), and the last clause of (A).
2. certify.c / verify2.rs test the statement (OSI) as written in REDUCTION §5, including the bounded region at its end.
3. CLOSED §3, the order of limits: functionals of finer cuts act on points of coarser cuts, so terms qR vanish even when R → ∞.
4. CLOSED §2, table of states: one colour implies angle ≤ 90°; conflicts of a step are up-links only.
5. CLOSED §2, Lemma 2: residue classes of n + m, and that (I) or (II) uses the neighbours in the right chain.
6. CLOSED §2: colour j occurs near pⱼ, on points with |b| ≤ β₂ near two edges, and on high critical points; these never meet.

## Replay
Run in this directory.
```
clang -O2 -ffp-contract=off -o certify certify.c -lm && ./certify check table.txt                (1 s)
rustc -O -C overflow-checks=on -o verify2 verify2.rs && ./verify2 table.txt                      (40 s)
python -O check.py                                                                              (2 min, numpy)
lake env lean HalfCircle.lean      (from the repository root with the full path; log in lean.log)
```
| Program | Method | Result |
|---|---|---|
| certify.c | branch and bound in (λ, ν, M), every operation widened outwards, every relation relaxed by 2⁻¹² | 12 rows certified, least end gap 0.0128 |
| verify2.rs | exact integers, squares in the plane for both points, no slack | 12 rows verified |

## Controls that must fail, and do
- table.txt with one entry lowered by 5/1024 (row 4, direction 30): both programs reject it at that direction.
- verify2 with argument 1 (clause on α dropped), 2 (factor 3/2 in (F) replaced by 2), 3 ((T2), (T3) dropped): rejected.
- check.py: the rule without colour 4 for Tᵢ ∩ A₁ fails at every phase on two explicit sets of 96 points; two chains turning the same way can coexist.

## Not claimed
No explicit η or T. Nothing for r well below 1/3, for other contact types, or for dimensions 5–8. Compactness arguments, the limits of case 3 and (OSI) are not formalised in Lean.
