# n7snap — n = 7 row 4 via SNAP⁺: falsify the conditional route first

Wave 1, 9 Dec 2026. Orca agent (pi, openai/gpt-6.2-sol, thinking max). Rules: Borsuk/agents/COMMON.md (attached; obey it). Write only in Borsuk/agents/n7snap/. Paths below are relative to Borsuk/ unless they start with Borsuk/.

**Obligation.** Row 4 of borsuk7_iff_rowsB_sharp on [0.3170, 3/8] in ℝ⁷. agents/snap7/SNAP7.md §12: implied by (A) nearest-facet retention λ ≥ 0.92 across the band (proved only at the top) and (B) a row-3 margin < 0.92 in ℝ⁷.
**First (falsify (B); decides the route).** Find an exact admissible set at the three-contact endpoint r = 1/3 in ℝ⁷ on which every 8-colouring has a monochromatic pair ≥ 0.92 (R104 method: exact coordinates, admissibility checker, graph at the threshold, kissat + drat-trim; templates agents/rows58/far_check5.py, band_check5.py). State before searching why your candidates should force large margins (contact stars Σ₀ of P5 in rows58/N5END_proofs.md, symmetric orbit configurations). Row 3 below 1/3 matters too: (B) is needed on the band where (A) is used.
**If (B) survives a stated search.** Prove (A) across the band; then attack (B) constructively (read Borsuk/agents/uni3/STATUS.md if it exists; read only).
**Start.** agents/snap7/SNAP7.md, agents/low5/SNAP.md, agents/rows58/{N5END,N5END_proofs}.md, rounds/R104.md. **Deliver.** Certified (B)-failure ⇒ the SNAP⁺ route for n = 7 row 4 is dead (NOGO line with scope); (A) proved ⇒ REVIEW_REQUEST.md.
