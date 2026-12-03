# Brief capture2 — n = 4: two-family capture for the union bound beyond r ≈ 0.3101 (short run, ends 22:00 UTC)

## Context
Read Borsuk/agents/chords4/STATUS.md and LAYER.md (Theorem L, Proposition VF, capture_types, vf_types); agents/cap2/TL.md; agents/ub/M1.md (Lemma C, 15-event cover); Borsuk/NOGO.md (union-bound entries).
- **Theorem L (proved):** every compact diameter-1 set with r ≤ 0.3042 splits by a rotated central simplex fan (E₁ < 1), contact-free, with a δ² law.
- **Proposition VF (proved):** for r ≥ r_vf = (4 − √6)/5 ≈ 0.3101, closed cells contain unbalanced vertex–facet unit chords. The balanced capture step used by every union bound so far fails beyond r_vf.
  - Numerically, 28–33 % of bad cells on Open4 adversaries at r ≥ 1/3 are bad only through vertex–facet chords.
  - A hub is captured ≈ 170(r − r_vf)² on the facet side and ≈ 2400(r − r_vf)³ on the vertex side.

## Goal (one decision): does the union-bound route survive beyond r_vf?
- **Either** prove a two-family capture lemma: a cover of bad events for balanced plus vertex–facet chords, with layer/tube bounds for the new family. It must yield a rigorous E₁ < 1 on some range beyond 0.3101, contact-free.
- **Or** give a precise barrier: an admissible family whose E₁ under the two-family accounting provably exceeds 1 below 1/3, or a proof that vertex–facet capture admits no layer bound.

## Method
- Prediction and measured stop trigger first. Fresh reviewer verdicts and interval certificates.
- You have until 2026-12-03 22:00 UTC (the agents' window): aim for one decisive result and write it up by 21:45 UTC.
