WORKING
UTC: 2026-12-09 11:47
Wave 2: unrestricted row-3 cap <23/25 on [317/1125,1/3] remains open; no exact obstruction at 23/25. Wave 1 (A) proved, R1 ALL NO GAPS incl. replay; not Lean.

- [x] @n7snap Attempt extension beyond transverse diameter 5/7. `REVIEW_REQUEST2.md` §§1–3: two-cap/sector and octant rules cover thick profiles, also for skew contacts. The star kills projection-only base + two shared repairs (need ≥5 repairs on W), disjoint sector palettes, and 7-label S₇-equivariant rules even if nonlinear.
- [x] @n7snap Skew interval transfer (§4): endpoint cap T transfers to T(1+65ε/2), ε=1/3−r≤1/200. Conditional, only a near-endpoint window.
- [x] @n7snap Exact unrestricted lower (§6): odd-map exclusive caps force star diameter ≥cos(arccos(−1/6)/4)≈0.9071. At r≥279841/931875 even skew stars require the same seven-colour spherical subproblem at 23/25. Exact rank-six Boolean centres (`boolean063.json`, `boolean_caps.py --check`) show pairwise cap constraints alone do not refute 23/25.
- [ ] @n7snap Prove the general cap or construct an unrestricted obstruction. Next discriminating condition: multiway cap intersections must have a common allowable label; pairwise consistency alone is too weak. Do not expand the SAT shells without geometric evidence.

Falsification pilots (predictions: projected ℝP³ lobe or mixed-latitude source caps may force extra labels; one capped profile/shell pair only): `projector.py` 201/789 points, 2,506/37,194 edges; `latitudes.py` 1,345 points, 54,180 edges. All 8-SAT with checked models; no unrestricted lower result from samples. Ruff/replay passed.

REQUEST: fresh review of `REVIEW_REQUEST2.md`, especially §§1–4, §6 cap quantifiers and skew-star radius. No Lean claim. TREE: (A) remains discharged; update B only with the new lower and restricted rules. NOGO: fixed planar base + two repairs and S₇-equivariant star rules only, not (B).
