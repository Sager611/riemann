DONE
2026-12-02 18:29 UTC — gadget (D11 hedge, n = 5–8): simplex-free colour-forcing gadgets, dimension-budgeted.

## Answer
K_{d+1}-free colour-forcing gadgets exist in every d = 5..8 (certified), but the forced relation is 3-uniform
("these three points are not all the same colour"). The natural pair relations are blocked (proved: equality gadgets
from tight graphs, two-sphere virtual edges over simplices and by C-saturating points; numerical only: other two-sphere
covers of cones). Every composition we found is dead by proof or implies a small-cap spherical Borsuk failure
(β(n, r) ≥ n + 1, r > 1/√2, 5 ≤ n ≤ 8; heuristically comparable to the n = 4 problem). No counterexample; the hedge
closes as "parked with exact reductions".

## Claims (status; reviewer verdicts are recorded in each file)
1. **Gadgets Γ_d, d = 5, 6, 7, 8 — certified** (gadget.md). Γ₈: 14 points in ℝ⁸, exact over ℚ(√5), diameter 1, 71 unit
   pairs, ω = 8, Gram rank 8: E = unit K₆, C = regular pentagram on a latitude circle of E's S² link, w₁, w₂, w₃ adjacent
   to all of C and to the blocks of a partition of E. Every 9-colouring makes {w₁,w₂,w₃} non-monochromatic (kissat UNSAT,
   drat-trim s VERIFIED); each pair can be equal (SAT witnesses); human proof: lists c(E ∖ E_i) with empty intersection.
   Same for d = 5 (11 pts), 6 (12), 7 (13); all checks asserted in gadget_cert.py / gadget_cert_d.py.
2. **Theorem G — proved** (thmG.md, 3 review rounds). Placements whose edges have per-vertex deficiency Σ(1 − |ab|²) < 1
   (or all lengths² > d/(d+1)) keep ind B₀ ≤ d. Hence equality gadgets have topologically loose completions; K_{d+2},
   Kneser/Schrijver graphs (m − 2k = d) minus any matching are not diameter subgraphs in ℝ^d (distinct ends): tight
   completions need Gram rank > d; tight skeletons need virtual deficiency ≥ 1 at a vertex; vertex splits of tight graphs
   have δ ≥ 1 − √(d/(d+1)).
3. **TSC-Δ, TSC-Σ, NVE₃ — proved** (tsc.md, 2 review rounds). Two unit spheres covering a unit d-simplex:
   |w₁w₂|² = 1 + (d+1)α₁α₂ ≥ 1. Two C-saturating points covering E (any m, cocircular odd cycle C):
   |uv|² = 1 + 2μμ′H(2mH − 1) ≥ 1. In ℝ³ no pair of distinct points at distance < diam is ever forced equal or different.
4. **TSC-cone, other covers — numerical** (74 patterns, d = 5–8): no two-sphere virtual edge shorter than 1 found.
5. **Composition — proved** (compose.md, 2 review rounds + final): Join lemma J and Proposition J′ (a join counterexample
   needs a lower-dimensional Borsuk counterexample or β(b, r) ≥ b + 1 with r > 1/√2); Lemma U (every K₈ of a composite
   containing Γ₈'s base contains E, via Kupavskii–Polyanskii); KP-hug + Corollary B (binary-link Fano schemes with
   cone covers impossible); pigeonhole over Γ_d-type triples dead by counting (|S| ≤ 3m/2 < 2m + 1);
   C-saturated enlargements of Γ₅, Γ₆ impossible (Kupavskii); of Γ₇, Γ₈ ⟹ β(5, r_Σ) ≥ 6, β(6, r_Σ) ≥ 7, r_Σ² = (5+√5)/10.
6. Predictions: "short two-sphere virtual edge realisable" (16:51) not borne out; "no |w₁w₂| < 1 for d = 5–7" held.
7. Novelty scout (5 arXiv searches): robust index bound, TSC identity, NVE₃, diameter-graph gadgets not found;
   small-cap spherical Borsuk beyond S³ not found (only high-dimensional counterexamples, arXiv:1010.0383).
8. Compact bridge: all results concern finite configurations (gadgets, finite compositions/placements); no Borsuk proof
   is claimed, so no bridge obligation arises.

## Files (Borsuk/agents/gadget/)
gadget.md, gadget_K.py + gadget_K.json + gadget_cert.py (Γ₈), gadget_d.py + gadget_d{5,6,7,8}.json + gadget_cert_d.py
(family; cert/ CNF/DRAT regenerated, gitignored), ansatz.py, ansatz_exact.py (ℚ(√5) arithmetic), thmG.md, thmG_check.py,
tsc.md, compose.md, cover_min.py (TSC-cone numerics), cover3.py, fano1.py, pent_search.py, pent_gram.py (exploration).

## Suggested TREE lines
- D11 | colour-forcing gadgets (K_{n+1}-free) | certified gadgets Γ_d (d = 5..8, forced non-monochromatic triple,
  agents/gadget/gadget.md); pair gadgets blocked: equality gadgets need loose completions (Theorem G), two-sphere virtual
  edges never short (TSC-Δ, TSC-Σ proved; other cone covers numerical), none in ℝ³ (NVE₃); compositions dead
  (Corollary B, Lemma U, counting, Γ₅/Γ₆) or ⟹ small-cap spherical Borsuk β(n, r) ≥ n + 1 (n = 5, 6); parked |
  1×5 | agent gadget
- SB (new, n = 5–8) | small-cap spherical Borsuk: finite Y ⊂ S^{n−1}(r), r > 1/√2, diam ≤ 1 ⇒ χ ≤ n (proved n ≤ 4,
  Kupavskii); a failure at the radii of compose.md gives Borsuk counterexamples in ℝ⁵–ℝ⁸ (cones over K_j, joins with
  odd cycles) | open | 2×5

## Suggested NOGO lines (Proved)
- Equality gadgets from topologically tight completions — impossible in ℝ^d: Theorem G (index ceiling survives edges of
  per-vertex deficiency < 1); K_{d+2}, KG(m,k), SG(m,k) (m − 2k = d) minus any matching are not diameter subgraphs —
  agents/gadget/thmG.md.
- Two-sphere virtual edges over a unit simplex or by C-saturating points over a cone have length ≥ 1 (exact identities);
  in ℝ³ no pair relation is ever forced (NVE₃) — agents/gadget/tsc.md.
- Fano-type binary-link schemes with cone covers, pigeonhole over Γ_d-type triples, and C-saturated enlargements of
  Γ₅, Γ₆ — impossible (Corollary B via KP; counting; Kupavskii) — agents/gadget/compose.md.
## Suggested NOGO lines (Parked)
- Γ₇/Γ₈-type compositions — reopen trigger: a 6-chromatic finite set of diameter 1 on S⁴(r) or a 7-chromatic one on
  S⁵(r), r² = (5+√5)/10 (more generally β(n, r) ≥ n + 1 at a radius of compose.md), or a K_d-free (d+1)-chromatic
  diameter set in ℝ^d (escapes Lemma U / Corollary B).
- TSC-cone for non-saturating covers — numerical only; reopen trigger: a proof of ⟨f₁,f₂⟩ ≤ 2mτ₁τ₂ (tsc.md).
