WORKING
2026-12-04 15:26 UTC (date -u)

## Claim under work
SNAP(7) and the chain of contact rows in ℝ⁷ (brief START 1): degenerate parts, margins the chain needs, certified T* tests.

## Results (details and proofs: SNAP7.md)
- PROVED (reviewers: §1 NO GAPS; §2–§5 gaps fixed): Lemma SNAP(n) (any face, dimension-free, image exactly in row |F|);
  Theorem SNAP(7): d(Δ) < δ₀(𝒯), d² < r − ρ ⇒ t(K) ≤ 𝒯(s₇ + d)/(s₇ − d²) < 1, δ₀(𝒯) = (√(𝒯² + 5.512(1 − 𝒯)) − 𝒯)/2
  (0.1334/0.0677/0.0409/0.0137 at 𝒯 = 0.90/0.95/0.97/0.99); weight form λ_j < δ₀/(0.6615 + δ₀); row 3 has no degenerate part (d > 0.178).
- CERTIFIED floors T*(k, top(k)), ℝ⁷, 8 colours (exact sets, kissat DRAT + drat-trim, cert8.py check re-run): rows 3–7:
  0.870001, 0.887512, 0.897502, 0.877500, 0.875000 (+ K₉: √(2/3)).
- CERTIFIED barrier (scope: low5's SNAP homothety, uniform window test): complete reduction of row 4 fails on r ∈ [0.282609, 3/8],
  of row 5 at its top (X₄ < 0.868115 < 0.870001; X_{5→4} < 0.887299 < 0.887512; X_{5→3} < 0.816476 < √(2/3)).
- NEW, CERTIFIED (rig_top.py, exact dual certificates): SNAP⁺ = best homothety. At the tops of rows 4/5/6/7 a homothety onto the next row
  retains 0.925/0.935/0.944/0.951 (SNAP: 0.854/0.887/0.908/0.923) — above every certified floor ⇒ the chain is NOT barred by any
  certified set; SNAP's barrier is an artefact of its centre. Numerical λ⁺ ≈ 0.926–0.95 (regular), screening upper bounds ≥ 0.927 (row 4).
- ℝ⁴ transfer (reopen trigger): low5's "complete reduction unreachable" (needs ≤ 0.887 vs T* ≥ 0.9028) is the same artefact; best
  homothety at regular row-4 configurations retains ≈ 0.926 > 0.9028.
- Reviewer verdicts: SNAP(n) §1 NO GAPS; §3 and §4–§5 GAPS fixed (strictness, wording); cert8 pipeline GAPS fixed (validation in check,
  full-set admissibility, contact simplex check, explicit rejects); §6 SNAP⁺ GAPS fixed (span hypothesis, outward rounding);
  §7–§8 labels GAPS fixed.

## Predictions and stop triggers
- P1 met (SNAP(7) proved). P2 met (T*(3) ≥ 0.8536 certified: 0.870001). P3 (T*(5) ≥ 0.908248): numerical 0.9080, moot after SNAP⁺.
- P4 (new): best homothety over ALL row-4 configurations (r ∈ [0.29, 3/8]) stays ≥ 0.92 numerically (0.7). Decision: whether a uniform
  SNAP⁺ theorem (Open4 ⇐ Open3 margin < 0.92, in ℝ⁴ and ℝ⁷) is worth funding. Stop: 300 random configurations with feasible-homothety
  lower bounds, or 6 h.

## Files
SNAP7.md; snap7num.py, xtop.py, snap7cert.py, k9.py; cegar8.py, cert8.py, certs/; snapplus3.py, rig_top.py, plus_rand.py; jobs_*.sh; aws/.

## Next
Feasible-homothety lower bounds λ⁺ on random row-4/row-5 configurations (non-symmetric centre); then final reviewer pass and DONE summary.
